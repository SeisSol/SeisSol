// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "MaterialParameterDB.h"

#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/QueryGenerator.h"
#include "Core/Numerical/Quadrature.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/acoustic/Datastructures.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

using namespace seissol::model;

namespace seissol::initializer {

namespace {

template <typename SurrogateMaterialT>
bool canEvaluateFor(const std::set<std::string>& parameters) {
  return std::all_of(
      SurrogateMaterialT::ParameterMap.begin(),
      SurrogateMaterialT::ParameterMap.end(),
      [&](const auto& ptr) { return parameters.find(ptr.first) != parameters.end(); });
}

template <typename MaterialT, typename SurrogateMaterialT, typename... SurrogatesT>
bool surrogateEvaluate(data::DataReader& model,
                       const QueryGenerator& queryGen,
                       std::vector<MaterialT>* materials,
                       const std::set<std::string>& parameters) {
  if constexpr (std::is_constructible_v<MaterialT, SurrogateMaterialT>) {
    if (canEvaluateFor<SurrogateMaterialT>(parameters)) {
      MaterialParameterDB<SurrogateMaterialT> edb;
      std::vector<SurrogateMaterialT> preMaterials;
      edb.setMaterialVector(&preMaterials);
      edb.evaluate(model, queryGen);

      // the surrogate database sizes its own vector; callers that pre-size the target expect one
      // material per query, so a mismatch here means query and evaluation disagree
      assert(materials->empty() || materials->size() == preMaterials.size());
      materials->resize(preMaterials.size());
      for (std::size_t i = 0; i < materials->size(); i++) {
        materials->at(i) = MaterialT(preMaterials[i]);
      }

      return true;
    }
  }
  if constexpr (sizeof...(SurrogatesT) > 0) {
    return surrogateEvaluate<MaterialT, SurrogatesT...>(model, queryGen, materials, parameters);
  } else {
    return false;
  }
}

} // namespace

data::DataTable ElementBarycenterGenerator::generate() const {
  data::DataTable table(cellToVertex_.size);
  bindPointSet(
      table,
      [this](std::size_t first, std::size_t count, double* xyz) {
        for (std::size_t i = 0; i < count; ++i) {
          const auto vertices = cellToVertex_.modelCoordinates(first + i);
          const Eigen::Vector3d barycenter =
              (vertices[0] + vertices[1] + vertices[2] + vertices[3]) * 0.25;
          for (std::size_t d = 0; d < Cell::Dim; ++d) {
            xyz[i * Cell::Dim + d] = barycenter(d);
          }
        }
      },
      [this](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = cellToVertex_.elementGroups(first + i);
        }
      });
  return table;
}

ElementAverageGenerator::ElementAverageGenerator(CellToVertexArray cellToVertex,
                                                 std::size_t convergenceOrder)
    : cellToVertex_(std::move(cellToVertex)) {
  const auto [quadraturePoints, quadratureWeights] =
      seissol::quadrature::simplexRule<3>(convergenceOrder);

  quadratureWeights_.assign(std::begin(quadratureWeights), std::end(quadratureWeights));
  quadraturePoints_.resize(quadratureWeights_.size());
  for (std::size_t i = 0; i < quadraturePoints_.size(); ++i) {
    std::copy(std::begin(quadraturePoints[i]),
              std::end(quadraturePoints[i]),
              std::begin(quadraturePoints_[i]));
  }
}

data::DataTable ElementAverageGenerator::generate() const {
  return generate(0, cellToVertex_.size);
}

data::DataTable ElementAverageGenerator::generate(std::size_t firstCell,
                                                  std::size_t cellCount) const {
  const auto numQuadpoints = quadraturePoints_.size();
  const auto offset = firstCell * numQuadpoints;

  // the quadrature points of the cells
  data::DataTable table(cellCount * numQuadpoints);
  bindPointSet(
      table,
      [this, offset](std::size_t first, std::size_t count, double* xyz) {
        cellPointCoordinates(cellToVertex_, quadraturePoints_, offset + first, count, xyz);
      },
      [this, offset, numQuadpoints](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = cellToVertex_.elementGroups((offset + first + i) / numQuadpoints);
        }
      });
  return table;
}

namespace {

/// A material that averages its parameters over a cell from samples at the quadrature points of
/// the cell (see e.g. ElasticMaterial::averaged).
template <typename T>
concept AveragedMaterial = requires(const std::vector<double>& weights,
                                    const std::function<const T&(std::size_t)>& sample) {
  { T::averaged(weights, sample) } -> std::same_as<T>;
};

/// The samples that exist at once where the material is averaged over the cells: enough for all
/// threads, and few enough for a rank with many cells of a high order.
constexpr std::size_t SamplesAtOnce = std::size_t{1} << 22;

} // namespace

template <typename T>
std::vector<std::string> missingMaterialParameters(const std::set<std::string>& supplied) {
  // as MaterialParameterDB::evaluateModel takes the model: for the parameters of T, or else for
  // those of an elastic or acoustic material that T can be made of
  if (canEvaluateFor<T>(supplied)) {
    return {};
  }
  if constexpr (std::is_constructible_v<T, ElasticMaterial>) {
    if (canEvaluateFor<ElasticMaterial>(supplied)) {
      return {};
    }
  }
  if constexpr (std::is_constructible_v<T, AcousticMaterial>) {
    if (canEvaluateFor<AcousticMaterial>(supplied)) {
      return {};
    }
  }
  std::vector<std::string> missing;
  for (const auto& [name, pointer] : T::ParameterMap) {
    if (!supplied.contains(name)) {
      missing.push_back(name);
    }
  }
  std::ranges::sort(missing);
  return missing;
}

template <class T>
std::optional<std::string> differingParameter(const T& first, const T& second) {
  for (const auto& [name, member] : T::ParameterMap) {
    const double one = first.*member;
    const double other = second.*member;
    // relative to the values alone, since a parameter can be as small as a permeability in m^2
    if (std::abs(one - other) > 1.0e-12 * std::max(std::abs(one), std::abs(other))) {
      return name;
    }
  }
  return std::nullopt;
}

template <class T>
void MaterialParameterDB<T>::evaluate(data::DataReader& model, const QueryGenerator& queryGen) {
  const auto supplied = data::suppliedParameters(model);

  // the following code does:
  // * try to evaluate the model just normally
  // * if not (e.g. poroelastic or anisotropic with just elastic parameters), parse elastic or
  // acoustic first, then convert to the target material

  // the materials at the points of a table
  const auto evaluateModel = [&](data::DataTable table, std::vector<T>& samples) {
    samples.resize(table.numPoints());
    for (const auto& [name, pointer] : T::ParameterMap) {
      table.bindMemberView(name, data::Direction::Out, samples.data(), pointer);
    }
    // a parameter the material file may leave out keeps its default where it does
    if constexpr (requires { T::OptionalParameterMap; }) {
      for (const auto& [name, pointer] : T::OptionalParameterMap) {
        if (supplied.contains(name)) {
          table.bindMemberView(name, data::Direction::Out, samples.data(), pointer);
        }
      }
    }

    data::evaluate(model, table, "volume material:" + T::Text);
  };

  if (canEvaluateFor<T>(supplied)) {
    // Only use homogenization when ElementAverageGenerator has been supplied
    if (const auto* gen = dynamic_cast<const ElementAverageGenerator*>(&queryGen)) {
      const auto& quadratureWeights = gen->getQuadratureWeights();
      const std::size_t numElems = gen->cellCount();

      // allocate output array
      materials_->resize(numElems);

      // Compute homogenized material parameters for every element in a specialization for the
      // particular material; for some elements at a time, since a cell has many samples
      const auto elemsAtOnce = std::max<std::size_t>(SamplesAtOnce / quadratureWeights.size(), 1);
      std::vector<T> samples;
      for (std::size_t firstElem = 0; firstElem < numElems; firstElem += elemsAtOnce) {
        const auto count = std::min(elemsAtOnce, numElems - firstElem);
        evaluateModel(gen->generate(firstElem, count), samples);

#pragma omp parallel for schedule(static)
        for (std::size_t i = 0; i < count; ++i) {
          const auto first = i * quadratureWeights.size();
          auto& material = materials_->at(firstElem + i);
          if constexpr (AveragedMaterial<T>) {
            material =
                T::averaged(quadratureWeights, [&samples, first](std::size_t point) -> const T& {
                  return samples[first + point];
                });
          } else {
            // (see getBestQueryGenerator)
            material = samples[first];
          }
        }
      }
    } else {
      // Usual behavior without homogenization
      materials_->clear();
      evaluateModel(queryGen.generate(), *materials_);
    }
  } else {
    // hard-code tests for elastic or acoustic material here (only if a conversion constructor
    // exists)
    if (!surrogateEvaluate<T, ElasticMaterial, AcousticMaterial>(
            model, queryGen, materials_, supplied)) {

      // no surrogate worked
      // fail gracefully by just trying to evaluate the original model and fail there
      std::vector<T> samples;
      evaluateModel(queryGen.generate(), samples);
    }
  }
}

template <typename MaterialT>
std::shared_ptr<QueryGenerator> getBestQueryGenerator(bool useCellHomogenizedMaterial,
                                                      const CellToVertexArray& cellToVertex,
                                                      std::size_t convergenceOrder) {
  std::shared_ptr<QueryGenerator> queryGen;
  if (!useCellHomogenizedMaterial) {
    queryGen = std::make_shared<ElementBarycenterGenerator>(cellToVertex);
  } else {
    if (!AveragedMaterial<MaterialT>) {
      logWarning() << "Material Averaging is not implemented for " << MaterialT::Text
                   << " materials. Falling back to "
                      "material properties sampled from the element barycenters instead.";
      queryGen = std::make_shared<ElementBarycenterGenerator>(cellToVertex);
    } else {
      queryGen = std::make_shared<ElementAverageGenerator>(cellToVertex, convergenceOrder);
    }
  }
  return queryGen;
}

// the argument is a type, which the check takes for an expression in template arguments
// NOLINTBEGIN(bugprone-macro-parentheses)
#define SEISSOL_MATERIAL_INSTANTIATE(Cfg)                                                          \
  template std::shared_ptr<QueryGenerator> getBestQueryGenerator<seissol::model::MaterialOf<Cfg>>( \
      bool, const CellToVertexArray&, std::size_t);                                                \
  template class MaterialParameterDB<seissol::model::MaterialOf<Cfg>>;                             \
  template std::vector<std::string> missingMaterialParameters<seissol::model::MaterialOf<Cfg>>(    \
      const std::set<std::string>&);                                                               \
  template std::optional<std::string> differingParameter<seissol::model::MaterialOf<Cfg>>(         \
      const seissol::model::MaterialOf<Cfg>&, const seissol::model::MaterialOf<Cfg>&);
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_MATERIAL(SEISSOL_MATERIAL_INSTANTIATE)
#undef SEISSOL_MATERIAL_INSTANTIATE
template class MaterialParameterDB<seissol::model::Plasticity>;
template std::vector<std::string>
    missingMaterialParameters<seissol::model::Plasticity>(const std::set<std::string>&);

} // namespace seissol::initializer

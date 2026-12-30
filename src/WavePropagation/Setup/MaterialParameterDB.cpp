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
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <memory>
#include <set>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <vector>

using namespace seissol::model;

namespace seissol::initializer {

namespace {

/// A material that attenuates by relaxation mechanisms, which a model can give directly.
template <typename T>
concept RelaxingMaterial = requires { T::mechanisms; };

template <typename T>
std::set<std::string> namesOf(const std::unordered_map<std::string, double T::*>& parameters) {
  std::set<std::string> names;
  for (const auto& [name, pointer] : parameters) {
    names.insert(name);
  }
  return names;
}

/// All parameters that a model can supply for a T.
template <typename T>
std::set<std::string> possibleParameters() {
  auto possible = namesOf<T>(T::ParameterMap);
  if constexpr (requires { T::OptionalParameterMap; }) {
    possible.merge(namesOf<T>(T::OptionalParameterMap));
  }
  if constexpr (RelaxingMaterial<T>) {
    const auto ofMechanisms = decltype(T::mechanisms)::names();
    possible.insert(ofMechanisms.begin(), ofMechanisms.end());
  }
  return possible;
}

/// The parameters that a model which supplies `supplied` needs for a T. If it gives relaxation
/// mechanisms, these take the place of the quality factors.
template <typename T>
std::set<std::string> requiredParameters(const std::set<std::string>& supplied) {
  auto required = namesOf<T>(T::ParameterMap);
  if constexpr (RelaxingMaterial<T>) {
    auto ofMechanisms = decltype(T::mechanisms)::required(supplied);
    if (!ofMechanisms.empty()) {
      required.erase("Qp");
      required.erase("Qs");
      required.merge(ofMechanisms);
    }
  }
  return required;
}

template <typename T>
bool canEvaluateFor(const std::set<std::string>& supplied) {
  return std::ranges::includes(supplied, requiredParameters<T>(supplied));
}

/// Whether a model that supplies `parameters` gives a material of the type SurrogateMaterialT that
/// a MaterialT can be made of. If it supplies something that only a MaterialT has, it is meant for
/// one, and has forgotten the rest.
template <typename MaterialT, typename SurrogateMaterialT>
bool canEvaluateBySurrogate(const std::set<std::string>& parameters) {
  if constexpr (std::is_constructible_v<MaterialT, SurrogateMaterialT>) {
    return canEvaluateFor<SurrogateMaterialT>(parameters) &&
           std::ranges::none_of(possibleParameters<MaterialT>(), [&](const auto& name) {
             return parameters.contains(name) && !SurrogateMaterialT::ParameterMap.contains(name);
           });
  } else {
    return false;
  }
}

template <typename MaterialT, typename SurrogateMaterialT, typename... SurrogatesT>
bool surrogateEvaluate(data::DataReader& model,
                       const QueryGenerator& queryGen,
                       std::vector<MaterialT>* materials,
                       const std::set<std::string>& parameters) {
  if constexpr (std::is_constructible_v<MaterialT, SurrogateMaterialT>) {
    if (canEvaluateBySurrogate<MaterialT, SurrogateMaterialT>(parameters)) {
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
  const auto numQuadpoints = quadraturePoints_.size();

  // the quadrature points of every element
  data::DataTable table(cellToVertex_.size * numQuadpoints);
  bindPointSet(
      table,
      [this](std::size_t first, std::size_t count, double* xyz) {
        cellPointCoordinates(cellToVertex_, quadraturePoints_, first, count, xyz);
      },
      [this, numQuadpoints](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = cellToVertex_.elementGroups((first + i) / numQuadpoints);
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

} // namespace

template <typename T>
std::vector<std::string> missingMaterialParameters(const std::set<std::string>& supplied) {
  // as MaterialParameterDB::evaluateModel takes the model: for the parameters of T, or else for
  // those of an elastic or acoustic material that T can be made of
  if (canEvaluateFor<T>(supplied) || canEvaluateBySurrogate<T, ElasticMaterial>(supplied) ||
      canEvaluateBySurrogate<T, AcousticMaterial>(supplied)) {
    return {};
  }
  std::vector<std::string> missing;
  std::ranges::set_difference(
      requiredParameters<T>(supplied), supplied, std::back_inserter(missing));
  return missing;
}

template <class T>
std::vector<std::string> suppliedOptionalParameters(const std::set<std::string>& supplied) {
  std::vector<std::string> names;
  const auto required = requiredParameters<T>(supplied);
  for (const auto& name : possibleParameters<T>()) {
    if (supplied.contains(name) && !required.contains(name)) {
      names.push_back(name);
    }
  }
  return names;
}

template <class T>
bool hasTooManyMechanisms(const std::set<std::string>& supplied) {
  if constexpr (RelaxingMaterial<T>) {
    return decltype(T::mechanisms)::exceededBy(supplied);
  } else {
    return false;
  }
}

template <class T>
void MaterialParameterDB<T>::evaluate(data::DataReader& model, const QueryGenerator& queryGen) {
  const auto supplied = data::suppliedParameters(model);
  if (hasTooManyMechanisms<T>(supplied)) {
    logError() << "The material file has more relaxation mechanisms than the material"
               << T::Text.c_str() << "of this build.";
  }

  // the following code does:
  // * try to evaluate the model just normally
  // * if not (e.g. poroelastic or anisotropic with just elastic parameters), parse elastic or
  // acoustic first, then convert to the target material

  const auto evaluateModel = [&] {
    auto table = queryGen.generate();
    const std::size_t numPoints = table.numPoints();

    std::vector<T> materialsFromQuery(numPoints);
    // a parameter that the material file may leave out keeps its default where it does
    const auto required = requiredParameters<T>(supplied);
    const auto isRead = [&](const std::string& name) {
      return required.contains(name) || supplied.contains(name);
    };
    const auto bind = [&](const std::unordered_map<std::string, double T::*>& parameters) {
      for (const auto& [name, pointer] : parameters) {
        if (isRead(name)) {
          table.bindMemberView(name, data::Direction::Out, materialsFromQuery.data(), pointer);
        }
      }
    };
    bind(T::ParameterMap);
    if constexpr (requires { T::OptionalParameterMap; }) {
      bind(T::OptionalParameterMap);
    }
    if constexpr (RelaxingMaterial<T>) {
      static_assert(sizeof(T) % sizeof(double) == 0);
      T none{}; // for a rank without any point
      auto& first = materialsFromQuery.empty() ? none : materialsFromQuery.front();
      const auto names = decltype(T::mechanisms)::names();
      for (std::size_t i = 0; i < names.size(); ++i) {
        if (isRead(names[i])) {
          table.bindView(names[i],
                         data::Direction::Out,
                         &first.mechanisms.values[i],
                         sizeof(T) / sizeof(double));
        }
      }
    }

    data::evaluate(model, table, "volume material:" + T::Text);

    return materialsFromQuery;
  };

  if (canEvaluateFor<T>(supplied)) {
    const auto materialsFromQuery = evaluateModel();
    const std::size_t numPoints = materialsFromQuery.size();

    // Only use homogenization when ElementAverageGenerator has been supplied
    if (const auto* gen = dynamic_cast<const ElementAverageGenerator*>(&queryGen)) {
      const auto& quadratureWeights = gen->getQuadratureWeights();
      const std::size_t numElems = numPoints / quadratureWeights.size();

      // allocate output array
      materials_->resize(numElems);

      // Compute homogenized material parameters for every element in a specialization for the
      // particular material

#pragma omp parallel for schedule(static)
      for (std::size_t elementIdx = 0; elementIdx < numElems; ++elementIdx) {
        const auto first = elementIdx * quadratureWeights.size();
        if constexpr (AveragedMaterial<T>) {
          materials_->at(elementIdx) = T::averaged(
              quadratureWeights, [&materialsFromQuery, first](std::size_t point) -> const T& {
                return materialsFromQuery[first + point];
              });
        } else {
          // (see getBestQueryGenerator)
          materials_->at(elementIdx) = materialsFromQuery[first];
        }
      }
    } else {
      // allocate output array
      materials_->resize(numPoints);

      // Usual behavior without homogenization
      for (std::size_t i = 0; i < numPoints; ++i) {
        materials_->at(i) = T(materialsFromQuery[i]);
      }
    }
  } else {
    // hard-code tests for elastic or acoustic material here (only if a conversion constructor
    // exists)
    if (!surrogateEvaluate<T, ElasticMaterial, AcousticMaterial>(
            model, queryGen, materials_, supplied)) {

      // no surrogate worked
      // fail gracefully by just trying to evaluate the original model and fail there
      (void)evaluateModel();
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
  template std::vector<std::string> suppliedOptionalParameters<seissol::model::MaterialOf<Cfg>>(   \
      const std::set<std::string>&);                                                               \
  template bool hasTooManyMechanisms<seissol::model::MaterialOf<Cfg>>(const std::set<std::string>&);
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_MATERIAL(SEISSOL_MATERIAL_INSTANTIATE)
#undef SEISSOL_MATERIAL_INSTANTIATE
template class MaterialParameterDB<seissol::model::Plasticity>;
template std::vector<std::string>
    missingMaterialParameters<seissol::model::Plasticity>(const std::set<std::string>&);

} // namespace seissol::initializer

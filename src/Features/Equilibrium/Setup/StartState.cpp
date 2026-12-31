// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "StartState.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/QueryGenerator.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/MPI.h"
#include "Features/Equilibrium/PorePressure.h"
#include "Features/Equilibrium/Setup/StressModel.h"
#include "Features/Equilibrium/Solver/Storage.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mpi.h>
#include <type_traits>
#include <vector>

GENERATE_HAS_MEMBER(Qane)

namespace seissol::equilibrium {

namespace {

/// The stresses of a solid, which come first among its unknowns, as in StressNames.
constexpr std::size_t StressComponents = StressNames.size();

/// The points in a cell at which its unknowns are sampled for the projection onto its basis.
template <typename Cfg>
class ProjectionPoints {
  public:
  static constexpr std::size_t PerDirection = Cfg::ConvergenceOrder + 1;
  static constexpr std::size_t Count = PerDirection * PerDirection * PerDirection;

  ProjectionPoints() {
    const auto points = quadrature::simplexRule<Cell::Dim>(PerDirection).first;
    for (std::size_t i = 0; i < Count; ++i) {
      points_[i] = Eigen::Vector3d(points[i][0], points[i][1], points[i][2]);
    }
  }

  /// The point `i` in reference coordinates.
  [[nodiscard]] const Eigen::Vector3d& operator[](std::size_t i) const { return points_[i]; }

  private:
  std::array<Eigen::Vector3d, Count> points_;
};

/// Projects the unknowns `valueAt(point, quantity)` at the points of a cell onto its basis, for all
/// the simulations that the cell holds: the coefficients go to `target`, those of its memory
/// variables nowhere.
template <typename Cfg, typename ValueT>
void project(const ValueT& valueAt, Real<Cfg>* target) {
  using real = Real<Cfg>;
  constexpr auto Variant = configIdOf<Cfg>();
  alignas(Alignment) real pointData[tensor::iniCond<Cfg>::size()]{};
  auto points = init::iniCond<Cfg>::view::create(pointData);
  for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
    auto ofSimulation = multisim::simtensor<Cfg>(points, s);
    for (std::size_t quantity = 0; quantity < model::MaterialOf<Cfg>::VelocityOffset; ++quantity) {
      for (std::size_t i = 0; i < ProjectionPoints<Cfg>::Count; ++i) {
        ofSimulation(i, quantity) = static_cast<real>(valueAt(i, quantity));
      }
    }
  }
  runtime::kernel::projectIniCond krnl;
  krnl.iniCond = runtime::init::iniCond::view(Variant, pointData);
  krnl.Q = runtime::init::Q::view(Variant, target);
  if constexpr (kernels::HasSize<tensor::Qane<Cfg>>::Value) {
    alignas(Alignment) real memoryVariables[tensor::Qane<Cfg>::size()]{};
    // (looked up rather than named: a configuration without anelastic unknowns has no Qane)
    const auto* layout = runtime::tensorTable(Variant).find("Qane", {});
    set_Qane(krnl, yateto::viewOf(layout, memoryVariables));
    krnl.execute(Variant);
  } else {
    krnl.execute(Variant);
  }
}

/// The highest point of the cells of `cells` that are a fluid. Collective.
double topOfFluids(const LTS::Storage& cells, const geometry::MeshReader& mesh) {
  const auto& elements = mesh.getElements();
  const auto& vertices = mesh.getVertices();
  double top = -std::numeric_limits<double>::infinity();
  for (const auto& layer : cells.leaves(Ghost)) {
    const auto* materials = layer.var<LTS::Material>();
    const auto* information = layer.var<LTS::SecondaryInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      if (materials[cell].local->getMuBar() > 0) {
        continue;
      }
      for (const auto vertex : elements[information[cell].meshId].vertices) {
        top = std::max(top, vertices[vertex].coords[2]);
      }
    }
  }
  return Mpi::mpi.allreduce(top, MPI_MAX);
}

/// What the start state of the cells comes from.
struct Source {
  const geometry::MeshReader& mesh;
  data::DataReader& model;
  bool withPressure;
  double gravitationalAcceleration;
  double topOfFluids;
};

/// Sets the start state of the cells `cells` of `layer`, which are of rock, and stores the pressure
/// in their pores.
template <typename Cfg>
void startRock(const std::vector<std::size_t>& cells,
               const Source& source,
               LTS::Layer& layer,
               PorePressure& pressure) {
  // so many cells at a time, which limits the memory for their points
  constexpr std::size_t ChunkCells = 4096;
  using Points = ProjectionPoints<Cfg>;
  using real = Real<Cfg>;

  const Points points;
  const auto& elements = source.mesh.getElements();
  const auto* information = layer.var<LTS::SecondaryInformation>();
  const auto* materials = layer.var<LTS::Material>();
  auto* dofs = layer.var<LTS::Dofs>(Cfg());
  std::vector<PointStress> stresses;

  for (std::size_t begin = 0; begin < cells.size(); begin += ChunkCells) {
    const auto count = std::min(ChunkCells, cells.size() - begin);
    const auto elementOf = [&](std::size_t i) -> const Element& {
      return elements[information[cells[begin + i]].meshId];
    };
    stresses.assign(count * Points::Count, PointStress{});
    data::DataTable table(stresses.size());
    initializer::bindPointSet(
        table,
        [&](std::size_t first, std::size_t pointCount, double* xyz) {
          for (std::size_t i = 0; i < pointCount;) {
            const auto cell = (first + i) / Points::Count;
            const geometry::AffineTransform transform(source.mesh.modelVertices(elementOf(cell)));
            for (; i < pointCount && (first + i) / Points::Count == cell; ++i) {
              const auto point = transform.refToSpace(points[(first + i) % Points::Count]);
              std::copy_n(point.data(), Cell::Dim, &xyz[i * Cell::Dim]);
            }
          }
        },
        [&](std::size_t first, std::size_t pointCount, std::int32_t* groups) {
          for (std::size_t i = 0; i < pointCount; ++i) {
            groups[i] = elementOf((first + i) / Points::Count).group;
          }
        });
    bindStress(table, stresses, source.withPressure);
    data::evaluate(source.model, table, "the stress of the rock before the run");

#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < count; ++i) {
      const auto cell = cells[begin + i];
      const auto meshId = information[cell].meshId;
      const auto* stress = &stresses[i * Points::Count];
      const geometry::AffineTransform asked(source.mesh.modelVertices(elementOf(i)));
      const auto placed = geometry::AffineTransform::fromMeshCell(meshId, source.mesh);
      const double weight = materials[cell].local->getDensity() * source.gravitationalAcceleration;
      project<Cfg>(
          [&](std::size_t point, std::size_t quantity) {
            const auto& given = stress[point];
            if (quantity >= Cell::Dim) {
              return given.given[quantity];
            }
            const double between =
                asked.refToSpace(points[point])(2) - placed.refToSpace(points[point])(2);
            return given.given[quantity] - given.pressure - weight * between;
          },
          dofs[cell]);
      if (source.withPressure) {
        alignas(Alignment) real projected[tensor::Q<Cfg>::size()]{};
        project<Cfg>(
            [&](std::size_t point, std::size_t quantity) {
              return quantity == 0 ? stress[point].pressure : 0.0;
            },
            projected);
        auto view = init::Q<Cfg>::view::create(projected);
        auto ofFirst = multisim::simtensor<Cfg>(view, 0);
        for (std::size_t function = 0;
             function < basis_function::basisFunctionsForOrder(Cfg::ConvergenceOrder);
             ++function) {
          pressure.coefficients[meshId * pressure.functions + function] =
              static_cast<double>(ofFirst(function, 0));
        }
      }
    }
  }
}

/// Sets the start state of the cells `cells` of `layer`, which are a fluid.
template <typename Cfg>
void startFluid(const std::vector<std::size_t>& cells, const Source& source, LTS::Layer& layer) {
  const ProjectionPoints<Cfg> points;
  const auto* information = layer.var<LTS::SecondaryInformation>();
  const auto* materials = layer.var<LTS::Material>();
  auto* dofs = layer.var<LTS::Dofs>(Cfg());
#pragma omp parallel for schedule(static)
  for (std::size_t i = 0; i < cells.size(); ++i) {
    const auto cell = cells[i];
    const auto placed =
        geometry::AffineTransform::fromMeshCell(information[cell].meshId, source.mesh);
    const double weight = materials[cell].local->getDensity() * source.gravitationalAcceleration;
    project<Cfg>(
        [&](std::size_t point, std::size_t quantity) {
          return quantity < Cell::Dim
                     ? weight * (placed.refToSpace(points[point])(2) - source.topOfFluids)
                     : 0.0;
        },
        dofs[cell]);
  }
}

/// Adds the flux of the state `state` through the face `face` of a cell to `rate`; `matrix` is the
/// flux solver of the face.
template <typename Cfg>
void addFlux(const GlobalData<Cfg>& globalData,
             std::size_t face,
             const Real<Cfg>* state,
             const Real<Cfg>* matrix,
             Real<Cfg>* rate) {
  if constexpr (!std::is_void_v<kernel::localFluxExt<Cfg>>) {
    // the solver of the attenuating media puts the flux into the memory variables behind the one
    // into the unknowns; they have no part in the pre-run, which is without attenuation
    alignas(Alignment) Real<Cfg> extended[tensor::Qext<Cfg>::size()]{};
    static_assert(tensor::Qext<Cfg>::size() >= tensor::Q<Cfg>::size());
    kernel::localFluxExt<Cfg> krnl;
    krnl.bindGlobals(globalData);
    krnl.Qext = extended;
    krnl.I = state;
    krnl.AplusT = matrix;
    krnl._prefetch.I = state;
    krnl._prefetch.Q = rate;
    krnl.execute(face);
    for (std::size_t i = 0; i < tensor::Q<Cfg>::size(); ++i) {
      rate[i] += extended[i];
    }
  } else {
    kernel::localFlux<Cfg> krnl;
    krnl.bindGlobals(globalData);
    krnl.Q = rate;
    krnl.I = state;
    krnl.AplusT = matrix;
    krnl._prefetch.I = state;
    krnl._prefetch.Q = rate;
    krnl.execute(face);
  }
}

/// Sets the rates of the cells of `layer`.
template <typename Cfg>
void initRatesOfLayer(LTS::Layer& layer,
                      const GlobalData<Cfg>& globalData,
                      const PorePressure& pressure,
                      double gravitationalAcceleration) {
  if constexpr (!std::is_void_v<kernel::equilibriumWeightIntegral<Cfg>>) {
    using real = Real<Cfg>;
    static_assert(tensor::I<Cfg>::size() == tensor::Q<Cfg>::size());
    static_assert(tensor::AplusT<Cfg>::size() == tensor::AminusT<Cfg>::size());
    const auto functions = basis_function::basisFunctionsForOrder(Cfg::ConvergenceOrder);

    const auto* information = layer.var<LTS::SecondaryInformation>();
    const auto* cellInformation = layer.var<LTS::CellInformation>();
    const auto* materials = layer.var<LTS::Material>();
    const auto* neighboringIntegration = layer.var<LTS::NeighboringIntegration>(Cfg());
    const auto* dofs = layer.var<LTS::Dofs>(Cfg());
    auto* rates = layer.var<LTSEquilibrium::Rate>(Cfg());
#pragma omp parallel for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      real* rate = rates[cell];
      std::fill_n(rate, tensor::Q<Cfg>::size(), static_cast<real>(0));

      kernel::equilibriumWeightIntegral<Cfg> weight;
      weight.bindGlobals(globalData);
      weight.I = rate;
      weight.equilibriumWeight = -gravitationalAcceleration;
      weight.execute();

      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        const auto type = cellInformation[cell].faceTypes[face];
        const auto* matrix = neighboringIntegration[cell].nAmNm1[face];
        if (type == FaceType::Roller || type == FaceType::Fixed) {
          addFlux<Cfg>(globalData, face, dofs[cell], matrix, rate);
        } else if (type == FaceType::FreeSurface && pressure.given() &&
                   materials[cell].local->getMuBar() > 0) {
          alignas(Alignment) real held[tensor::I<Cfg>::size()]{};
          auto view = init::I<Cfg>::view::create(held);
          const auto* coefficients = pressure.of(information[cell].meshId);
          for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
            auto ofSimulation = multisim::simtensor<Cfg>(view, s);
            for (std::size_t d = 0; d < Cell::Dim; ++d) {
              for (std::size_t function = 0; function < functions; ++function) {
                ofSimulation(function, d) = static_cast<real>(-coefficients[function]);
              }
            }
          }
          addFlux<Cfg>(globalData, face, held, matrix, rate);
        }
      }
    }
  }
}

} // namespace

PorePressure initStartState(LTS::Storage& cells,
                            const geometry::MeshReader& mesh,
                            data::DataReader& model,
                            double gravitationalAcceleration) {
  PorePressure pressure;
  const Source source{.mesh = mesh,
                      .model = model,
                      .withPressure = data::suppliedParameters(model).contains(PressureName),
                      .gravitationalAcceleration = gravitationalAcceleration,
                      .topOfFluids = topOfFluids(cells, mesh)};
  if (source.withPressure) {
    for (const auto config : cells.configs()) {
      pressure.functions =
          std::max(pressure.functions, dispatchConfig(config, [](auto cfg) -> std::size_t {
                     return basis_function::basisFunctionsForOrder(decltype(cfg)::ConvergenceOrder);
                   }));
    }
    pressure.coefficients.resize(mesh.getElements().size() * pressure.functions);
  }
  for (auto& layer : cells.leaves(Ghost)) {
    const auto* materials = layer.var<LTS::Material>();
    std::vector<std::size_t> rock;
    std::vector<std::size_t> fluid;
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      (materials[cell].local->getMuBar() > 0 ? rock : fluid).push_back(cell);
    }
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (model::MaterialOf<Cfg>::VelocityOffset == StressComponents) {
        startRock<Cfg>(rock, source, layer, pressure);
      }
      startFluid<Cfg>(fluid, source, layer);
    });
  }
  return pressure;
}

void initRates(LTS::Storage& cells,
               GlobalDataStore& globalData,
               const PorePressure& pressure,
               double gravitationalAcceleration) {
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      initRatesOfLayer<Cfg>(
          layer, *globalData.get<Cfg>().onHost, pressure, gravitationalAcceleration);
    });
  }
}

} // namespace seissol::equilibrium

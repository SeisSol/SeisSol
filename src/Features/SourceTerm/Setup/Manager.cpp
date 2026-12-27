// SPDX-FileCopyrightText: 2015 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)
// SPDX-FileContributor: Sebastian Rettenberger

#include "Manager.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Geometry/PointMapper.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/TimeManager.h"
#include "FSRMReader.h"
#include "Features/SourceTerm/Physics/PointSource.h"
#include "Features/SourceTerm/Solver/PointSourceCluster.h"
#include "Features/SourceTerm/Solver/PointSourceStage.h"
#include "Features/SourceTerm/SourceParameters.h"
#include "Features/SourceTerm/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Setup/MaterialAtPoint.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <vector>

#ifdef USE_NETCDF
#include "Features/SourceTerm/Setup/NRF.h"
#include "NRFReader.h"

#include <mpi.h>
#endif

#ifdef ACL_DEVICE
#include "Core/Common/Real.h"
#include "Features/SourceTerm/Solver/PointSourceClusterOnDevice.h"
#else
#include "Features/SourceTerm/Solver/PointSourceClusterOnHost.h"
#endif

namespace seissol::sourceterm {

namespace {

/**
 * Applies the inverse of the weight J of a curved cell of the configuration `Cfg` to `modes`: read
 * at the points the operator is formed at, divided by J there, and projected back (see
 * initializer::CurvedCell).
 */
template <typename Cfg>
void applyInverseJacobianWeight(const seissol::geometry::CellTransform& transform,
                                Real<Cfg>* modes) {
  using real = Real<Cfg>;
  // the views only read, but take their data mutable
  // NOLINTBEGIN(cppcoreguidelines-pro-type-const-cast)
  const auto evaluate =
      init::materialEval<Cfg>::view::create(const_cast<real*>(init::materialEval<Cfg>::Values));
  const auto project = init::materialProject<Cfg>::view::create(
      const_cast<real*>(init::materialProject<Cfg>::Values));
  // NOLINTEND(cppcoreguidelines-pro-type-const-cast)
  auto view = init::mInvJInvPhisAtSources<Cfg>::view::create(modes);
  constexpr std::size_t Points = tensor::materialEval<Cfg>::Shape[0];
  constexpr std::size_t Basis = tensor::materialEval<Cfg>::Shape[1];
  static_assert(!Curvilinear<Cfg> || Points == OperatorPointCount<Cfg>,
                "the operator is formed at the material samples");
  std::array<double, Points> atPoints{};
  for (std::size_t point = 0; point < Points; ++point) {
    for (std::size_t mode = 0; mode < Basis; ++mode) {
      if (evaluate.isInRange(point, mode) && view.isInRange(mode)) {
        atPoints[point] += evaluate(point, mode) * view(mode);
      }
    }
    atPoints[point] /= seissol::initializer::CurvedCell<Cfg>::jacobianDeterminant(transform, point);
  }
  for (std::size_t mode = 0; mode < Basis; ++mode) {
    if (!view.isInRange(mode)) {
      continue;
    }
    double value = 0;
    for (std::size_t point = 0; point < Points; ++point) {
      if (project.isInRange(mode, point)) {
        value += project(mode, point) * atPoints[point];
      }
    }
    view(mode) = static_cast<real>(value);
  }
}

/**
 * Computes mInvJInvPhisAtSources[i] = |J|^-1 * M_ii^-1 * phi_i(xi, eta, zeta),
 * where xi, eta, zeta is the point `xiEtaZeta` in the reference tetrahedron, which `transform` maps
 * to the source.
 *
 * A cell that may be curved tests with the basis and weighs with J (see initializer::CurvedCell),
 * so it takes phi(xi, eta, zeta) through the inverse of its weight instead: M^-1 M_{1/J} M^-1 phi,
 * with M_{1/J} the mass matrix weighted with 1 / J at the points the operator is formed at.
 */
template <typename Cfg>
void computeMInvJInvPhisAtSources(
    const Eigen::Vector3d& xiEtaZeta,
    const seissol::geometry::CellTransform& transform,
    seissol::memory::AlignedArray<Real<Cfg>, tensor::mInvJInvPhisAtSources<Cfg>::size()>&
        mInvJInvPhisAtSources,
    std::size_t meshId,
    const seissol::geometry::MeshReader& mesh) {
  const auto& elements = mesh.getElements();
  const auto& vertices = mesh.getVertices();

  const auto basisFunctionsAtSource = basis_function::SampledBasisFunctions<Real<Cfg>>(
      Cfg::ConvergenceOrder, xiEtaZeta(0), xiEtaZeta(1), xiEtaZeta(2));

  // A point source is a delta in space, and in reference coordinates a delta divided by the
  // Jacobian determinant at the point; for a straight-sided cell that is six times its volume. A
  // cell that may be curved takes the delta through its weight instead, below.
  double jInv = 1.0;
  if constexpr (!Curvilinear<Cfg>) {
    jInv = mesh.geometryOrder() > 1
               ? 1.0 / std::abs(transform.refToSpaceJacobian(xiEtaZeta).determinant())
               : 1.0 / (6.0 * MeshTools::volume(elements[meshId], vertices));
  }

  constexpr auto Variant = configIdOf<Cfg>();
  runtime::kernel::computeMInvJInvPhisAtSources krnl;
  krnl.basisFunctionsAtSource =
      runtime::init::basisFunctionsAtSource::view(Variant, basisFunctionsAtSource.data().data());
  krnl.mInvJInvPhisAtSources =
      runtime::init::mInvJInvPhisAtSources::view(Variant, mInvJInvPhisAtSources.data());
  krnl.JInv = jInv;
  krnl.execute(Variant);

  if constexpr (Curvilinear<Cfg>) {
    applyInverseJacobianWeight<Cfg>(transform, mInvJInvPhisAtSources.data());
  }
}

/**
 * The material that a source at the point `xiEtaZeta` of the cell at `position` acts on: the one
 * there, where the material varies inside the cell. A force accelerates the density at its place;
 * with another one, as the mean of the cell, the body would not get the momentum of the force.
 */
template <typename Cfg>
model::MaterialOf<Cfg> materialAtSource(LTS::Storage& ltsStorage,
                                        const seissol::initializer::StoragePosition& position,
                                        const Eigen::Vector3d& xiEtaZeta) {
  const auto& ofCell = ltsStorage.lookup<LTS::MaterialData>(Cfg(), position);
  if constexpr (NodalMaterial<Cfg>) {
    return seissol::initializer::materialAtPoint<Cfg>(
        ofCell, ltsStorage.lookup<LTS::NodalMaterialData>(Cfg(), position), xiEtaZeta);
  } else {
    return ofCell;
  }
}

struct SourceFile {
  std::vector<std::size_t> originalIndex;
  std::vector<std::size_t> meshIds;

  // the sources whose forces act on poroelastic cells: these are not divided by a density there
  std::size_t unscaledForces{0};
};

#if defined(USE_NETCDF) && !defined(NETCDF_PASSIVE)
template <typename Cfg>
void transformNRFSourceToInternalSource(const Subfault& subfault,
                                        const Offsets& offsets,
                                        const Offsets& nextOffsets,
                                        const std::array<std::vector<double>, 3>& sliprates,
                                        const seissol::model::Material* material,
                                        PointSources<Cfg>& pointSources,
                                        std::size_t index,
                                        std::size_t tensorIndex) {
  using real = Real<Cfg>;
  std::array<real, 9> faultBasis{};
  faultBasis[0] = subfault.tan1(0);
  faultBasis[1] = subfault.tan1(1);
  faultBasis[2] = subfault.tan1(2);
  faultBasis[3] = subfault.tan2(0);
  faultBasis[4] = subfault.tan2(1);
  faultBasis[5] = subfault.tan2(2);
  faultBasis[6] = subfault.normal(0);
  faultBasis[7] = subfault.normal(1);
  faultBasis[8] = subfault.normal(2);

  std::array<double, 81> stiffnessTensor{};
  switch (material->getMaterialType()) {
  case seissol::model::MaterialType::Anisotropic:
    [[fallthrough]];
  case seissol::model::MaterialType::Poroelastic: {
    if (subfault.mu != 0) {
      logError() << "There are specific fault parameters for the fault. This is only compatible "
                    "with isotropic (visco)elastic materials.";
    }
    material->getFullStiffnessTensor(stiffnessTensor);
    break;
  }
  case seissol::model::MaterialType::Viscoelastic:
    [[fallthrough]];
  case seissol::model::MaterialType::Elastic: {
    seissol::model::ElasticMaterial em =
        *dynamic_cast<const seissol::model::ElasticMaterial*>(material);
    em.mu = (subfault.mu == 0.0) ? em.mu : subfault.mu;
    em.getFullStiffnessTensor(stiffnessTensor);
    break;
  }
  default:
    logError() << "NRF sources are only compatible with isotropic (visco)elastic, anisotropic, and "
                  "poroelastic materials.";
    break;
  }

  std::array<real, 81> stiffnessTensorReal{};
  std::copy(stiffnessTensor.begin(), stiffnessTensor.end(), stiffnessTensorReal.begin());

  constexpr auto Variant = configIdOf<Cfg>();
  runtime::kernel::transformNRF transformKernel;
  transformKernel.mArea = -subfault.area;
  transformKernel.mNormal = runtime::init::mNormal::view(Variant, faultBasis.data() + 6);
  transformKernel.stiffnessTensor =
      runtime::init::stiffnessTensor::view(Variant, stiffnessTensorReal.data());
  transformKernel.rotateNRF = runtime::init::rotateNRF::view(Variant, faultBasis.data());
  transformKernel.tensorNRF = runtime::init::tensorNRF::view(
      Variant, pointSources.tensor.data() + tensorIndex * tensor::update<Cfg>::Size);

  transformKernel.execute(Variant);

  pointSources.onsetTime[index] = subfault.tinit;
  pointSources.samplingInterval[index] = subfault.timestep;
  for (std::size_t sr = 0; sr < Offsets().size(); ++sr) {
    std::copy(sliprates[sr].begin() + offsets[sr],
              sliprates[sr].begin() + nextOffsets[sr],
              pointSources.sample.data() + pointSources.sampleOffsets[tensorIndex + sr]);
    pointSources.sampleOffsets[tensorIndex + sr + 1] =
        pointSources.sampleOffsets[tensorIndex + sr] + nextOffsets[sr] - offsets[sr];
  }
}

struct NrfFile : public SourceFile {
  NRF nrf;
  void read(const std::string& file) { readNRF(file.c_str(), nrf); }

  [[nodiscard]] const std::vector<Eigen::Vector3d>& points() const { return nrf.centres; }

  [[nodiscard]] std::size_t dataSources(std::size_t /*sourceIndex*/) const { return 3; }

  [[nodiscard]] std::size_t sampleCount(std::size_t sourceIndex) const {
    const std::size_t nrfIndex = originalIndex[sourceIndex];
    std::size_t sampleSize = 0;
    for (std::size_t i = 0; i < Offsets().size(); ++i) {
      sampleSize += nrf.sroffsets[nrfIndex + 1][i] - nrf.sroffsets[nrfIndex][i];
    }
    return sampleSize;
  }

  template <typename Cfg>
  void transform(PointSources<Cfg>& sources,
                 std::size_t sourceIndex,
                 std::size_t index,
                 const seissol::model::Material& material) {
    const std::size_t nrfIndex = originalIndex[sourceIndex];
    transformNRFSourceToInternalSource(nrf.subfaults[nrfIndex],
                                       nrf.sroffsets[nrfIndex],
                                       nrf.sroffsets[nrfIndex + 1],
                                       nrf.sliprates,
                                       &material,
                                       sources,
                                       index,
                                       sources.sampleRange[index]);
  }
};
#endif // defined(USE_NETCDF) && !defined(NETCDF_PASSIVE)

struct FsrmFile : public SourceFile {
  FSRMSource fsrm;
  void read(const std::string& file) { fsrm.read(file); }

  [[nodiscard]] const std::vector<Eigen::Vector3d>& points() const { return fsrm.centers; }

  [[nodiscard]] std::size_t dataSources(std::size_t /*sourceIndex*/) const { return 1; }

  [[nodiscard]] std::size_t sampleCount(std::size_t /*sourceIndex*/) const {
    return fsrm.numberOfSamples;
  }

  // whether the sources of the file act with forces on the solid or on the fluid
  [[nodiscard]] bool hasForces() const {
    const auto acts = [](double force) { return force != 0; };
    return std::ranges::any_of(fsrm.solidVelocityComponent, acts) ||
           std::ranges::any_of(fsrm.fluidVelocityComponent, acts);
  }

  template <typename Cfg>
  void transform(PointSources<Cfg>& sources,
                 std::size_t sourceIndex,
                 std::size_t index,
                 const seissol::model::Material& material) {
    const std::size_t fsrmIndex = originalIndex[sourceIndex];

    auto* tensor = sources.tensor.data() + sources.sampleRange[index] * tensor::update<Cfg>::Size;
    transformMomentTensor<Cfg>(fsrm.momentTensor,
                               fsrm.solidVelocityComponent,
                               fsrm.pressureComponent,
                               fsrm.fluidVelocityComponent,
                               fsrm.strikes[fsrmIndex],
                               fsrm.dips[fsrmIndex],
                               fsrm.rakes[fsrmIndex],
                               tensor);

    for (std::size_t i = 0; i < tensor::update<Cfg>::Size; ++i) {
      tensor[i] *= fsrm.areas[fsrmIndex];
    }
    if (model::MaterialOf<Cfg>::Type != model::MaterialType::Poroelastic) {
      for (std::size_t i = 0; i < Cell::Dim; ++i) {
        tensor[model::MaterialOf<Cfg>::VelocityOffset + i] /= material.rho;
      }
    } else if (hasForces()) {
      ++unscaledForces;
    }

    sources.onsetTime[index] = fsrm.onsets[fsrmIndex];
    sources.samplingInterval[index] = fsrm.timestep;
    std::copy(std::begin(fsrm.timeHistories[fsrmIndex]),
              std::end(fsrm.timeHistories[fsrmIndex]),
              sources.sample.data() + sources.sampleOffsets[index]);
    sources.sampleOffsets[index + 1] =
        sources.sampleOffsets[index] + fsrm.timeHistories[fsrmIndex].size();
  }
};

auto mapClusterToMesh(ClusterMapping& clusterMapping,
                      const std::size_t* meshIds,
                      const std::size_t* copies,
                      LTS::Storage& ltsStorage,
                      const LTS::Backmap& backmap,
                      seissol::initializer::AllocationPlace place) {
  std::size_t clusterSource = 0;
  std::size_t mapping = 0;
  while (clusterSource < clusterMapping.sources.size()) {
    const std::size_t meshId = meshIds[clusterMapping.sources[clusterSource]];
    const std::size_t copy = copies[clusterMapping.sources[clusterSource]];
    std::size_t next = clusterSource + 1;
    while (next < clusterMapping.sources.size() &&
           meshIds[clusterMapping.sources[next]] == meshId &&
           copies[clusterMapping.sources[next]] == copy) {
      ++next;
    }

    for (std::size_t dup = 0; dup < LTS::Backmap::MaxDuplicates; ++dup) {
      const auto position = backmap.getDup(meshId, copy, dup);
      if (position.has_value()) {
        // the DOFs in the configuration of the cell
        const auto config = ltsStorage.layer(position.value().color).getIdentifier().config;
        clusterMapping.cellToSources[mapping].dofs = dispatchConfig(config, [&](auto cfg) -> void* {
          return ltsStorage.lookup<LTS::Dofs>(cfg, position.value(), place);
        });
        clusterMapping.cellToSources[mapping].pointSourcesOffset = clusterSource;
        clusterMapping.cellToSources[mapping].numberOfPointSources = next - clusterSource;
        ++mapping;
      }
    }

    clusterSource = next;
  }
  assert(mapping == clusterMapping.cellToSources.size());
}

auto mapPointSourcesToClusters(const std::size_t* meshIds,
                               const std::size_t* copies,
                               std::size_t numberOfSources,
                               LTS::Storage& ltsStorage,
                               const LTS::Backmap& backmap,
                               seissol::memory::Memkind memkind) -> std::vector<ClusterMapping> {
  auto clusterToPointSources = std::vector<std::vector<std::size_t>>(ltsStorage.numChildren());
  // the cells of the sources, by their mesh ids and copies
  auto clusterToCells =
      std::vector<std::vector<std::pair<std::size_t, std::size_t>>>(ltsStorage.numChildren());

  for (std::size_t source = 0; source < numberOfSources; ++source) {
    const auto meshId = meshIds[source];
    // all copies of a cell lie in the same layer
    const auto position = backmap.get(meshId, 0);
    const auto id = position.color;
    clusterToPointSources[id].push_back(source);
    clusterToCells[id].emplace_back(meshId, copies[source]);
  }

  std::vector<ClusterMapping> clusterMappings(ltsStorage.numChildren(), ClusterMapping(memkind));
  for (std::size_t cluster = 0; cluster < ltsStorage.numChildren(); ++cluster) {
    // Determine number of mappings by counting unique cells
    std::sort(clusterToCells[cluster].begin(), clusterToCells[cluster].end());
    const auto last = std::unique(clusterToCells[cluster].begin(), clusterToCells[cluster].end());
    std::size_t numberOfMappings = 0;
    for (auto it = clusterToCells[cluster].begin(); it != last; ++it) {
      const auto [meshId, copy] = *it;

      for (std::size_t dup = 0; dup < LTS::Backmap::MaxDuplicates; ++dup) {
        const auto position = backmap.getDup(meshId, copy, dup);
        if (position.has_value()) {
          ++numberOfMappings;
        }
      }
    }

    clusterMappings[cluster].sources.resize(clusterToPointSources[cluster].size());
    clusterMappings[cluster].cellToSources.resize(numberOfMappings);

    for (std::size_t source = 0; source < clusterToPointSources[cluster].size(); ++source) {
      clusterMappings[cluster].sources[source] = clusterToPointSources[cluster][source];
    }
    std::sort(clusterMappings[cluster].sources.begin(),
              clusterMappings[cluster].sources.end(),
              [&](std::size_t i, std::size_t j) {
                return std::make_pair(meshIds[i], copies[i]) <
                       std::make_pair(meshIds[j], copies[j]);
              });

    mapClusterToMesh(clusterMappings[cluster],
                     meshIds,
                     copies,
                     ltsStorage,
                     backmap,
                     seissol::initializer::AllocationPlace::Host);
  }

  return clusterMappings;
}

template <typename Cfg>
auto makePointSourceCluster(const ClusterMapping& mapping,
                            const PointSources<Cfg>& sources,
                            SEISSOL_GPU_PARAM const std::size_t* meshIds,
                            SEISSOL_GPU_PARAM const std::size_t* copies,
                            SEISSOL_GPU_PARAM LTS::Storage& ltsStorage,
                            SEISSOL_GPU_PARAM LTS::Backmap& backmap)
    -> std::unique_ptr<seissol::kernels::PointSourceCluster> {
#ifdef ACL_DEVICE
  using Impl = seissol::kernels::PointSourceClusterOnDevice<Cfg>;
  if (!useUSM()) {
    constexpr auto GpuMemkind = seissol::memory::Memkind::DeviceGlobalMemory;
    auto deviceMapping = mapping;
    mapClusterToMesh(deviceMapping,
                     meshIds,
                     copies,
                     ltsStorage,
                     backmap,
                     seissol::initializer::AllocationPlace::Device);
    return std::make_unique<Impl>(std::make_shared<ClusterMapping>(deviceMapping, GpuMemkind),
                                  std::make_shared<PointSources<Cfg>>(sources, GpuMemkind));
  }
#else
  using Impl = seissol::kernels::PointSourceClusterOnHost<Cfg>;
#endif
  return std::make_unique<Impl>(std::make_shared<ClusterMapping>(mapping),
                                std::make_shared<PointSources<Cfg>>(sources));
}

template <typename SourceFileT>
auto loadSourceFile(const char* fileName,
                    const seissol::geometry::MeshReader& mesh,
                    LTS::Storage& ltsStorage,
                    LTS::Backmap& backmap,
                    const SimulationSettings& settings,
                    seissol::memory::Memkind memkind)
    -> std::vector<std::unique_ptr<seissol::kernels::PointSourceCluster>> {

  logInfo() << "Reading point source file" << fileName << "...";

  SourceFileT file;
  file.read(fileName);

  logInfo() << "Finding mesh IDs for point sources...";

  const auto points = file.points();

  auto meshIds = std::vector<std::size_t>(points.size());

  const auto contained = initializer::findUniqueMeshIds(
      points.data(), mesh, points.size(), meshIds.data(), initializer::SourceTolerance);

  auto originalIndex = std::vector<std::size_t>(points.size());
  std::size_t numSources = 0;
  for (std::size_t source = 0; source < points.size(); ++source) {
    originalIndex[numSources] = source;
    meshIds[numSources] = meshIds[source];
    numSources += contained[source] ? 1 : 0;
  }

  file.originalIndex = originalIndex;
  file.meshIds = meshIds;

  // Checking that all sources are within the domain
  const std::size_t globalnumSources = seissol::Mpi::mpi.reduce(numSources, MPI_SUM, 0);

  logInfo() << "Found" << globalnumSources << "point sources.";
  const int rank = seissol::Mpi::mpi.rank();
  if (rank == 0 && points.size() > globalnumSources) {
    logError() << (points.size() - globalnumSources) << " point sources are outside the domain.";
  }

  // the sources are dealt out to the simulations of the run in turn; the copy of a cell that holds
  // the simulation of a source takes it
  const auto simulationOf = [&](std::size_t fileIndex) {
    return fileIndex % settings.simulationCount;
  };
  auto copies = std::vector<std::size_t>(numSources);
  for (std::size_t source = 0; source < numSources; ++source) {
    copies[source] = simulationOf(originalIndex[source]) / settings.fusedCount;
  }

  logInfo() << "Mapping point sources to LTS cells...";
  auto clusterMappings = mapPointSourcesToClusters(
      meshIds.data(), copies.data(), numSources, ltsStorage, backmap, memkind);
  std::vector<std::unique_ptr<seissol::kernels::PointSourceCluster>> sourceCluster(
      ltsStorage.numChildren());

  for (std::size_t cluster = 0; cluster < ltsStorage.numChildren(); ++cluster) {
    // the sources of a cluster act on cells of the configuration of its layer
    const auto config = ltsStorage.layer(cluster).getIdentifier().config;
    sourceCluster[cluster] = dispatchConfig(config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      const auto numberOfSources = clusterMappings[cluster].sources.size();

      auto sources = PointSources<Cfg>{memkind};
      sources.numberOfSources = numberOfSources;
      sources.mInvJInvPhisAtSources.resize(numberOfSources);

      std::size_t dataSourceCount = 0;
      std::size_t sampleCount = 0;

      for (std::size_t i = 0; i < numberOfSources; ++i) {
        const auto sourceIndex = clusterMappings[cluster].sources[i];
        dataSourceCount += file.dataSources(sourceIndex);
        sampleCount += file.sampleCount(sourceIndex);
      }

      sources.tensor.resize(dataSourceCount * tensor::update<Cfg>::Size);
      sources.onsetTime.resize(numberOfSources);
      sources.samplingInterval.resize(numberOfSources);
      sources.sampleOffsets.resize(dataSourceCount + 1);
      sources.sampleOffsets[0] = 0;
      sources.sample.resize(sampleCount);

      sources.sampleRange.resize(numberOfSources + 1);
      sources.sampleRange[0] = 0;
      for (std::size_t i = 0; i < numberOfSources; ++i) {
        const auto sourceIndex = clusterMappings[cluster].sources[i];
        sources.sampleRange[i + 1] = sources.sampleRange[i] + file.dataSources(sourceIndex);
      }

      sources.simulationIndex.resize(numberOfSources);

      for (std::size_t clusterSource = 0; clusterSource < numberOfSources; ++clusterSource) {
        const std::size_t sourceIndex = clusterMappings[cluster].sources[clusterSource];
        const auto fileIndex = originalIndex[sourceIndex];

        sources.simulationIndex[clusterSource] = simulationOf(fileIndex) % Cfg::NumSimulations;
        const auto transform = seissol::geometry::cellTransformOf(meshIds[sourceIndex], mesh);
        const Eigen::Vector3d xiEtaZeta = transform->spaceToRef(points[fileIndex]);
        computeMInvJInvPhisAtSources<Cfg>(xiEtaZeta,
                                          *transform,
                                          sources.mInvJInvPhisAtSources[clusterSource],
                                          meshIds[sourceIndex],
                                          mesh);

        // the material of the simulation of the source, which the copy of the cell holding it has
        const auto position = backmap.get(meshIds[sourceIndex], copies[sourceIndex]);
        const auto material = materialAtSource<Cfg>(ltsStorage, position, xiEtaZeta);
        file.template transform<Cfg>(sources, sourceIndex, clusterSource, material);
      }

      return makePointSourceCluster<Cfg>(
          clusterMappings[cluster], sources, meshIds.data(), copies.data(), ltsStorage, backmap);
    });
  }

  // (once for the file: it may have many sources)
  const std::size_t unscaledForces = seissol::Mpi::mpi.reduce(file.unscaledForces, MPI_SUM, 0);
  if (rank == 0 && unscaledForces > 0) {
    logWarning() << unscaledForces
                 << "point sources act with forces on poroelastic cells. The poroelastic equation "
                    "does not scale the force components with the density. For the definition of "
                    "the sources in poroelastic media, we refer to the documentation of SeisSol.";
  }

  // the waves that a source sends out depend on the material around it, more than those that pass
  const auto& elements = mesh.getElements();
  const auto slowedSources = seissol::Mpi::mpi.allreduce(
      static_cast<std::size_t>(
          std::count_if(meshIds.begin(),
                        meshIds.begin() + static_cast<std::ptrdiff_t>(numSources),
                        [&](std::size_t cell) { return elements[cell].slowdown != 1.0; })),
      MPI_SUM);
  if (slowedSources > 0) {
    logWarning() << slowedSources
                 << "point sources are in cells whose waves are slowed down for the sake of their "
                    "time step (mintimestep), which changes what they radiate.";
  }

  logInfo() << ".. finished point source initialization.";

  return sourceCluster;
}

} // namespace

void Manager::loadSources(seissol::initializer::parameters::PointSourceType sourceType,
                          const char* fileName,
                          const seissol::geometry::MeshReader& mesh,
                          LTS::Storage& ltsStorage,
                          LTS::Backmap& backmap,
                          const SimulationSettings& settings,
                          solver::TimeManager& timeManager) {
  const auto memkind =
      useUSM() ? seissol::memory::Memkind::DeviceUnifiedMemory : seissol::memory::Memkind::Standard;
  auto sourceClusters = std::vector<std::unique_ptr<seissol::kernels::PointSourceCluster>>();
  if (sourceType == seissol::initializer::parameters::PointSourceType::NrfSource) {
    logInfo() << "Reading an NRF source (type 42).";
#if defined(USE_NETCDF) && !defined(NETCDF_PASSIVE)
    sourceClusters =
        loadSourceFile<NrfFile>(fileName, mesh, ltsStorage, backmap, settings, memkind);
#else
    logError() << "NRF sources (type 42) need SeisSol to be linked with an (active) Netcdf "
                  "library. However, this is not the case for this build.";
#endif
  } else if (sourceType == seissol::initializer::parameters::PointSourceType::FsrmSource) {
    logInfo() << "Reading an FSRM source (type 50).";
    sourceClusters =
        loadSourceFile<FsrmFile>(fileName, mesh, ltsStorage, backmap, settings, memkind);
  } else if (sourceType == seissol::initializer::parameters::PointSourceType::None) {
    logInfo() << "No source term specified.";
    sourceClusters.resize(ltsStorage.numChildren());
  } else {
    logError() << "The source type" << static_cast<int>(sourceType)
               << "has been defined, but not yet been implemented in SeisSol.";
  }
  // otherwise, we do not have any source term.

  // the clusters of the layers with sources add them after each prediction; the ghost layers have
  // no cluster, nor sources
  for (std::size_t layerId = 0; layerId < sourceClusters.size(); ++layerId) {
    auto& sources = sourceClusters[layerId];
    const bool ghost = ltsStorage.layer(layerId).getIdentifier().halo == HaloType::Ghost;
    if (!ghost && sources != nullptr) {
      timeManager.addStage(
          layerId, std::make_unique<seissol::kernels::PointSourceStage>(std::move(sources)));
    }
  }
}

} // namespace seissol::sourceterm

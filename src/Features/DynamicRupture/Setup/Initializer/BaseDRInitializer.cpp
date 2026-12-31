// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "BaseDRInitializer.h"

#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/Transformation.h"
#include "Core/Parallel/MPI.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Setup/RockStress.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "GeneratedCode/general/init.h"
#include "GeneratedCode/general/kernel.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/CellStresses.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <mpi.h>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr::initializer {

namespace {

/**
 * Stores the initialStresses.
 */
template <typename Cfg>
struct StressTensor {
  explicit StressTensor(size_t size) {
    xx.resize(size);
    yy.resize(size);
    zz.resize(size);
    xy.resize(size);
    yz.resize(size);
    xz.resize(size);
    p.resize(size);
  }
  using VectorOfArraysT = std::vector<std::array<Real<Cfg>, misc::NumPaddedPoints<Cfg>>>;
  VectorOfArraysT xx;
  VectorOfArraysT yy;
  VectorOfArraysT zz;
  VectorOfArraysT xy;
  VectorOfArraysT yz;
  VectorOfArraysT xz;
  VectorOfArraysT p;
};

/// What the fault files give of one stress source for the faces of a layer.
template <typename Cfg>
struct StressSourceValues {
  explicit StressSourceValues(std::size_t size) : stress(size) {}

  /// in the directions of the file, i.e. the traction in those of the fault or the stress in
  /// cartesian coordinates
  StressTensor<Cfg> stress;
  /// per point, if the files give them per point; empty otherwise
  StressTensor<Cfg>::VectorOfArraysT onset;
  StressTensor<Cfg>::VectorOfArraysT riseTime;
};

/**
 * Rotates the fault-aligned traction to cartesian stress coordinates
 * @param layer reference to a Storage layer
 * @param stress reference to a StressTensor
 * IN: stores traction in fault strike/dip coordinate system OUT: stores the the stress in
 * cartesian coordinates
 */
template <typename Cfg>
void rotateTractionToCartesianStress(DynamicRupture::Layer& layer,
                                     StressTensor<Cfg>& stress,
                                     const geometry::MeshReader& mesh) {
  // create rotation kernel
  std::array<double, seissol::general::init::stressRotationMatrix::size()>
      faultTractionToCartesianMatrixValues{};
  auto faultTractionToCartesianMatrixView =
      seissol::general::init::stressRotationMatrix::view::create(
          faultTractionToCartesianMatrixValues.data());
  seissol::general::dynamicRupture::kernel::rotateStress faultTractionToCartesianRotationKernel;
  faultTractionToCartesianRotationKernel.stressRotationMatrix =
      faultTractionToCartesianMatrixValues.data();

  for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
    const auto& drFaceInformation = layer.var<DynamicRupture::FaceInformation>();
    const auto meshFace = drFaceInformation[ltsFace].meshFace;
    const Fault& fault = mesh.getFault().at(meshFace);

    // if we read the traction in strike, dip and normal direction, we first transform it to stress
    // in cartesian coordinates
    CoordinateT strike{};
    CoordinateT dip{};
    misc::computeStrikeAndDipVectors(fault.normal, strike, dip);
    seissol::transformations::symmetricTensor2RotationMatrix(
        fault.normal, strike, dip, faultTractionToCartesianMatrixView, 0, 0);

    using namespace dr::misc::quantity_indices;
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
      const std::array<double, seissol::general::init::initialStress::size()> initialTraction{
          stress.xx[ltsFace][pointIndex],
          stress.yy[ltsFace][pointIndex],
          stress.zz[ltsFace][pointIndex],
          stress.xy[ltsFace][pointIndex],
          stress.yz[ltsFace][pointIndex],
          stress.xz[ltsFace][pointIndex]};
      assert(std::abs(initialTraction[YY]) < 1e-15);
      assert(std::abs(initialTraction[ZZ]) < 1e-15);
      assert(std::abs(initialTraction[YZ]) < 1e-15);

      std::array<double, seissol::general::init::initialStress::size()> cartesianStress{};
      faultTractionToCartesianRotationKernel.initialStress = initialTraction.data();
      faultTractionToCartesianRotationKernel.rotatedStress = cartesianStress.data();
      faultTractionToCartesianRotationKernel.execute();
      stress.xx[ltsFace][pointIndex] = cartesianStress[XX];
      stress.yy[ltsFace][pointIndex] = cartesianStress[YY];
      stress.zz[ltsFace][pointIndex] = cartesianStress[ZZ];
      stress.xy[ltsFace][pointIndex] = cartesianStress[XY];
      stress.yz[ltsFace][pointIndex] = cartesianStress[YZ];
      stress.xz[ltsFace][pointIndex] = cartesianStress[XZ];
    }
  }
}

/**
 * Rotates the stress tensor to a fault aligned coordinate system and stores it in stressInFaultCS
 * @param layer reference to a Storage layer
 * @param stressInFaultCS pointer to array of size [numCells][6][numPaddedPoints], stores rotated
 * stress
 * @param index stress index per cell (set to 0, unless initializing multi-nucleation)
 * @param count stress count per cell (set to 1, unless initializing multi-nucleation)
 * @param stress reference to a StressTensor, stores the stress in cartesian coordinates
 */
template <typename Cfg>
void rotateStressToFaultCS(DynamicRupture::Layer& layer,
                           Real<Cfg> (*stressInFaultCS)[6][misc::NumPaddedPoints<Cfg>],
                           std::size_t index,
                           std::size_t count,
                           const StressTensor<Cfg>& stress,
                           const geometry::MeshReader& mesh) {
  // create rotation kernel
  std::array<double, seissol::general::init::stressRotationMatrix::size()>
      cartesianToFaultCSMatrixValues{};
  auto cartesianToFaultCSMatrixView = seissol::general::init::stressRotationMatrix::view::create(
      cartesianToFaultCSMatrixValues.data());
  seissol::general::dynamicRupture::kernel::rotateStress cartesianToFaultCSRotationKernel;
  cartesianToFaultCSRotationKernel.stressRotationMatrix = cartesianToFaultCSMatrixValues.data();

  for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
    constexpr auto NumStressComponents = model::MaterialOf<Cfg>::TractionComponents;
    const auto& drFaceInformation = layer.var<DynamicRupture::FaceInformation>();
    const auto meshFace = drFaceInformation[ltsFace].meshFace;
    const Fault& fault = mesh.getFault().at(meshFace);

    // now rotate the stress in cartesian coordinates to the element aligned coordinate system.
    seissol::transformations::inverseSymmetricTensor2RotationMatrix(
        fault.normal, fault.tangent1, fault.tangent2, cartesianToFaultCSMatrixView, 0, 0);

    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
      const std::array<double, seissol::general::init::initialStress::size()> initialStress{
          stress.xx[ltsFace][pointIndex],
          stress.yy[ltsFace][pointIndex],
          stress.zz[ltsFace][pointIndex],
          stress.xy[ltsFace][pointIndex],
          stress.yz[ltsFace][pointIndex],
          stress.xz[ltsFace][pointIndex]};
      std::array<double, seissol::general::init::initialStress::size()> rotatedStress{};
      cartesianToFaultCSRotationKernel.initialStress = initialStress.data();
      cartesianToFaultCSRotationKernel.rotatedStress = rotatedStress.data();
      cartesianToFaultCSRotationKernel.execute();
      for (std::size_t stressIndex = 0; stressIndex < NumStressComponents; ++stressIndex) {
        stressInFaultCS[ltsFace * count + index][stressIndex][pointIndex] =
            rotatedStress[stressIndex];
      }
    }
  }
}

/// The stress of the rock at the points of the faces of a layer: (face, point, component), in
/// cartesian coordinates.
template <typename Cfg>
using StressOfFaces =
    std::vector<std::array<std::array<double, seissol::initializer::CellStresses::Components>,
                           misc::NumPaddedPointsSingleSim<Cfg>>>;

/// The stress of the rock `rock` at the points of the faces of `layer`.
template <typename Cfg>
StressOfFaces<Cfg> stressBeside(const DynamicRupture::Layer& layer,
                                const RockStress& rock,
                                const geometry::MeshReader& mesh) {
  const auto* information = layer.var<DynamicRupture::FaceInformation>();
  StressOfFaces<Cfg> stress(layer.size());
#pragma omp parallel for schedule(static)
  for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
    const auto meshFace = information[ltsFace].meshFace;
    const seissol::initializer::FaultFacePlace face(mesh.getFault().at(meshFace), mesh);
    for (std::size_t point = 0; point < stress[ltsFace].size(); ++point) {
      stress[ltsFace][point] = rock.at(meshFace, face.template at<Cfg>(point));
    }
  }
  return stress;
}

/// Sets the stress `stress` of the faces, for all fused simulations, to the one of the rock.
template <typename Cfg>
void takeStress(const StressOfFaces<Cfg>& ofRock, StressTensor<Cfg>& stress) {
  using namespace misc::quantity_indices;
  for (std::size_t ltsFace = 0; ltsFace < ofRock.size(); ++ltsFace) {
    for (std::size_t i = 0; i < misc::NumPaddedPoints<Cfg>; ++i) {
      const auto& given = ofRock[ltsFace][i / Cfg::NumSimulations];
      stress.xx[ltsFace][i] = static_cast<Real<Cfg>>(given[XX]);
      stress.yy[ltsFace][i] = static_cast<Real<Cfg>>(given[YY]);
      stress.zz[ltsFace][i] = static_cast<Real<Cfg>>(given[ZZ]);
      stress.xy[ltsFace][i] = static_cast<Real<Cfg>>(given[XY]);
      stress.yz[ltsFace][i] = static_cast<Real<Cfg>>(given[YZ]);
      stress.xz[ltsFace][i] = static_cast<Real<Cfg>>(given[XZ]);
    }
  }
}

/// How far the traction of the stress `stress`, in cartesian coordinates, on the faces of `layer`
/// is from that of the rock, at most.
template <typename Cfg>
double largestDifference(const DynamicRupture::Layer& layer,
                         const StressOfFaces<Cfg>& ofRock,
                         const StressTensor<Cfg>& stress,
                         const geometry::MeshReader& mesh) {
  using namespace misc::quantity_indices;
  const auto* information = layer.var<DynamicRupture::FaceInformation>();
  double largest = 0;
  for (std::size_t ltsFace = 0; ltsFace < ofRock.size(); ++ltsFace) {
    const auto& normal = mesh.getFault().at(information[ltsFace].meshFace).normal;
    for (std::size_t i = 0; i < misc::NumPaddedPoints<Cfg>; ++i) {
      const auto& given = ofRock[ltsFace][i / Cfg::NumSimulations];
      const double xx = stress.xx[ltsFace][i] - given[XX];
      const double yy = stress.yy[ltsFace][i] - given[YY];
      const double zz = stress.zz[ltsFace][i] - given[ZZ];
      const double xy = stress.xy[ltsFace][i] - given[XY];
      const double yz = stress.yz[ltsFace][i] - given[YZ];
      const double xz = stress.xz[ltsFace][i] - given[XZ];
      largest = std::max(largest,
                         std::hypot(xx * normal[0] + xy * normal[1] + xz * normal[2],
                                    xy * normal[0] + yy * normal[1] + yz * normal[2],
                                    xz * normal[0] + yz * normal[1] + zz * normal[2]));
    }
  }
  return largest;
}
} // namespace

void BaseDRInitializer::initializeFault(DynamicRupture::Storage& drStorage) {
  readFault(drStorage);
  deriveInitialState(drStorage);
}

void BaseDRInitializer::deriveInitialState(DynamicRupture::Storage& drStorage) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    initializeOtherVariables(layer);
  }
}

std::unordered_map<std::string, void*>
    BaseDRInitializer::lawParameters(DynamicRupture::Layer& layer) {
  std::unordered_map<std::string, void*> parameterToStorageMap;
  addAdditionalParameters(parameterToStorageMap, layer);
  return parameterToStorageMap;
}

const FaultMesh& BaseDRInitializer::faultMesh() const {
  if (!faultMesh_.has_value()) {
    logError() << "Reading the parameters of the faults needs the mesh and the fault files.";
  }
  return *faultMesh_;
}

void BaseDRInitializer::readLayers(
    DynamicRupture::Storage& drStorage,
    const std::function<StoreLayer(seissol::initializer::FaultParameterDB& faultParameterDB,
                                   DynamicRupture::Layer& layer)>& request) {
  logQuadratureRules(drStorage);
  seissol::initializer::FaultParameterDB faultParameterDB(faultMesh().mesh, models_);
  std::vector<StoreLayer> storeLayers;
  for (auto& layer : drStorage.leaves(Ghost)) {
    storeLayers.push_back(request(faultParameterDB, layer));
  }
  faultParameterDB.evaluate();
  for (const auto& storeLayer : storeLayers) {
    storeLayer();
  }
}

void BaseDRInitializer::readFault(DynamicRupture::Storage& drStorage) {
  // the stress sources of a face: the nucleations, and the initial state as the last one, the one
  // without a rise time
  const auto sourceCount = stressSourceCount(*drParameters_);
  const auto initialSource = drParameters_->nucleationCount;

  // what holds for a stress source in all layers
  std::vector<bool> parameterizedByTraction(sourceCount);
  // a nucleation may carry its onset and its rise time per point; where it does not, the parameter
  // file's is the one of all of its points
  std::vector<bool> onsetFromFault(sourceCount);
  std::vector<bool> riseTimeFromFault(sourceCount);
  for (std::uint32_t i = 0; i < drParameters_->nucleationCount; ++i) {
    onsetFromFault[i] = this->faultProvides(onsetIdentifier(i + 1));
    riseTimeFromFault[i] = this->faultProvides(riseTimeIdentifier(i + 1));
  }
  std::vector<bool> riseTimeNegative(sourceCount);

  // the stress of the rock beside the faults, if the run has it: the faults take it where their
  // files give none
  const auto& mesh = faultMesh().mesh;
  std::optional<RockStress> rock;
  if (!faultMesh().rockStressFile.empty()) {
    rock.emplace(faultMesh().rockStressFile, mesh);
  }
  const bool fromRock = rock.has_value() && !faultProvidesInitialStress();
  double difference = 0;

  const auto requestLayer = [&](seissol::initializer::FaultParameterDB& faultParameterDB,
                                DynamicRupture::Layer& layer) -> StoreLayer {
    return dispatchConfig(layer.getIdentifier().config, [&](auto cfg) -> StoreLayer {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      // parameters to be read from fault parameters yaml file
      std::unordered_map<std::string, void*> parameterToStorageMap;

      // A face holds the values of all of its stress sources together, but the fault files give
      // them source by source, and the stresses in the directions of the file; hence, what they
      // give goes through arrays of its own first.
      const auto values = std::make_shared<std::vector<StressSourceValues<Cfg>>>(
          sourceCount, StressSourceValues<Cfg>(layer.size()));

      // return pointer to first element, which a layer without faces does not have
      const auto getRawData = [](StressTensor<Cfg>::VectorOfArraysT& vectorOfArrays) {
        return vectorOfArrays.empty() ? nullptr : vectorOfArrays.front().data();
      };
      // (the porous cells of a run may all lie away from its faults, which then need no pore
      // pressure)
      const bool withPressure =
          model::MaterialOf<Cfg>::Type == model::MaterialType::Poroelastic && layer.size() > 0;

      // read initial stress and nucleation stress
      const auto addStressesToStorageMap = [&](StressTensor<Cfg>& stress, int readNucleation) {
        // fault can be either initialized by traction or by cartesian stress
        // this method reads either the nucleation stress or the initial stress
        auto [identifiers, parametrization] = this->stressIdentifiers(readNucleation, withPressure);
        const bool isFaultParameterizedByTraction = parametrization == Parametrization::Traction;
        // (the arrays start with zeros, which stay where the files give nothing)
        if (isFaultParameterizedByTraction) {
          // only read traction in normal, strike and dip direction
          parameterToStorageMap.insert({identifiers[0], getRawData(stress.xx)});
          parameterToStorageMap.insert({identifiers[1], getRawData(stress.xy)});
          parameterToStorageMap.insert({identifiers[2], getRawData(stress.xz)});
        } else { // read all stress components from the parameter file
          parameterToStorageMap.insert({identifiers[0], getRawData(stress.xx)});
          parameterToStorageMap.insert({identifiers[1], getRawData(stress.yy)});
          parameterToStorageMap.insert({identifiers[2], getRawData(stress.zz)});
          parameterToStorageMap.insert({identifiers[3], getRawData(stress.xy)});
          parameterToStorageMap.insert({identifiers[4], getRawData(stress.yz)});
          parameterToStorageMap.insert({identifiers[5], getRawData(stress.xz)});
        }
        if (withPressure) {
          // the last one of either parametrization
          parameterToStorageMap.insert({identifiers.back(), getRawData(stress.p)});
        }

        return isFaultParameterizedByTraction;
      };

      auto& initialStress = values->at(initialSource).stress;
      if (!fromRock) {
        parameterizedByTraction[initialSource] = addStressesToStorageMap(initialStress, 0);
      } else if (withPressure) {
        // the rock has the stress only
        parameterToStorageMap.insert({"p", getRawData(initialStress.p)});
      }
      for (std::uint32_t i = 0; i < drParameters_->nucleationCount; ++i) {
        auto& ofNucleation = values->at(i);
        parameterizedByTraction[i] = addStressesToStorageMap(ofNucleation.stress, i + 1);
        if (onsetFromFault[i]) {
          ofNucleation.onset.resize(layer.size());
          parameterToStorageMap.insert(
              {onsetIdentifier(i + 1), reinterpret_cast<real*>(ofNucleation.onset.data())});
        }
        if (riseTimeFromFault[i]) {
          ofNucleation.riseTime.resize(layer.size());
          parameterToStorageMap.insert(
              {riseTimeIdentifier(i + 1), reinterpret_cast<real*>(ofNucleation.riseTime.data())});
        }
      }

      // get additional parameters (for derived friction laws)
      addAdditionalParameters(parameterToStorageMap, layer);

      requestParameters<Cfg>(faultParameterDB, layer, parameterToStorageMap);

      return [&, values, this] {
        if (fromRock) {
          takeStress<Cfg>(stressBeside<Cfg>(layer, *rock, mesh), values->at(initialSource).stress);
        }
        // rotate the stresses to the fault coordinate system
        auto* stressInFaultCS = layer.var<DynamicRupture::StressSourceInFaultCS>(Cfg());
        for (std::uint32_t source = 0; source < sourceCount; ++source) {
          auto& stress = values->at(source).stress;
          if (parameterizedByTraction[source]) {
            rotateTractionToCartesianStress(layer, stress, mesh);
          }
          if (source == initialSource && rock.has_value() && !fromRock) {
            difference = std::max(
                difference,
                largestDifference<Cfg>(layer, stressBeside<Cfg>(layer, *rock, mesh), stress, mesh));
          }
          rotateStressToFaultCS(layer, stressInFaultCS, source, sourceCount, stress, mesh);
        }

        auto* pressure = layer.var<DynamicRupture::StressSourcePressure>(Cfg());
        auto* stressSourceOnset = layer.var<DynamicRupture::StressSourceOnset>(Cfg());
        auto* stressSourceRiseTime = layer.var<DynamicRupture::StressSourceRiseTime>(Cfg());
        for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
          for (std::uint32_t source = 0; source < sourceCount; ++source) {
            const auto& ofSource = values->at(source);
            // the initial state is in effect from the start, without a rise time
            const bool isNucleation = source != initialSource;
            const auto commonOnset =
                static_cast<real>(isNucleation ? drParameters_->s0[source] : 0.0);
            const auto commonRiseTime =
                static_cast<real>(isNucleation ? drParameters_->t0[source] : 0.0);
            const auto index = ltsFace * sourceCount + source;
            for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>;
                 ++pointIndex) {
              stressSourceOnset[index][pointIndex] =
                  onsetFromFault[source] ? ofSource.onset[ltsFace][pointIndex] : commonOnset;
              stressSourceRiseTime[index][pointIndex] = riseTimeFromFault[source]
                                                            ? ofSource.riseTime[ltsFace][pointIndex]
                                                            : commonRiseTime;
              if (stressSourceRiseTime[index][pointIndex] < 0) {
                riseTimeNegative[source] = true;
              }
              pressure[index][pointIndex] = ofSource.stress.p[ltsFace][pointIndex];
            }
          }
        }
      };
    });
  };
  readLayers(drStorage, requestLayer);

  for (std::uint32_t i = 0; i < drParameters_->nucleationCount; ++i) {
    logInfo() << "Nucleation" << (i + 1) << "is parameterized by"
              << (parameterizedByTraction[i] ? "traction," : "stress,") << "takes its onset"
              << (onsetFromFault[i] ? "from " + onsetIdentifier(i + 1)
                                    : "to be " + std::to_string(drParameters_->s0[i]) + " s")
              << "and its rise time"
              << (riseTimeFromFault[i] ? "from " + riseTimeIdentifier(i + 1)
                                       : "to be " + std::to_string(drParameters_->t0[i]) + " s")
              << ".";
    if (riseTimeNegative[i]) {
      logWarning() << "Nucleation" << (i + 1)
                   << "has a negative rise time; where it does, it is applied in full at its"
                   << "onset.";
    }
  }
  if (fromRock) {
    logInfo() << "The initial state is the stress of the rock beside the faults, from"
              << faultMesh().rockStressFile << ", and is in effect from the start.";
    return;
  }
  logInfo() << "The initial state is parameterized by"
            << (parameterizedByTraction[initialSource] ? "traction" : "stress")
            << "and is in effect from the start.";
  if (rock.has_value()) {
    logInfo() << "Its traction is up to" << Mpi::mpi.allreduce(difference, MPI_MAX) / 1e6
              << "MPa apart from the one of the rock beside the faults, from"
              << faultMesh().rockStressFile;
  }
}

void BaseDRInitializer::logQuadratureRules(DynamicRupture::Storage& drStorage) {
  // one line for every configuration that fault faces compute in
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    for (const auto& layer : drStorage.leaves(Ghost)) {
      if (layer.getIdentifier().config == configIdOf<Cfg>()) {
        logInfo() << "Initializing Fault, using a quadrature rule with "
                  << misc::NumBoundaryGaussPoints<Cfg> << " points.";
        break;
      }
    }
  });
}

template <typename Cfg>
void BaseDRInitializer::requestParameters(
    seissol::initializer::FaultParameterDB& faultParameterDB,
    DynamicRupture::Layer& layer,
    const std::unordered_map<std::string, void*>& parameterToStorageMap) {
  const auto* drFaceInformation = layer.var<DynamicRupture::FaceInformation>();
  const auto copyCount = faultMesh().backmap.copyCount();

  for (std::size_t copy = 0; copy < copyCount; ++copy) {
    std::vector<seissol::initializer::FaultFacePosition> faces;
    for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
      if (drFaceInformation[ltsFace].copy == copy) {
        faces.push_back({.meshFace = drFaceInformation[ltsFace].meshFace, .position = ltsFace});
      }
    }

    // the simulations of the copy, by the files that give their parameters
    std::map<std::string, std::vector<std::size_t>> simulationsOfFile;
    for (std::size_t i = 0; i < Cfg::NumSimulations; ++i) {
      simulationsOfFile[faultFileOf(copy * Cfg::NumSimulations + i)].push_back(i);
    }
    for (const auto& [fileName, simulations] : simulationsOfFile) {
      faultParameterDB.request<Cfg>(fileName, faces, simulations, parameterToStorageMap);
    }
  }
}

const std::string& BaseDRInitializer::faultFileOf(std::size_t simid) const {
  const auto& fileNames = drParameters_->faultFileNames;
  // the fused simulations which only fill up the last copy of the faces repeat the first
  // simulations
  const auto& fileName = fileNames[simid % fileNames.size()];
  return fileName.has_value() ? fileName.value() : fileNames[0].value();
}

void BaseDRInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  // do nothing for base friction law
}

void BaseDRInitializer::initializeOtherVariables(DynamicRupture::Layer& layer) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    // initialize rupture front flag
    bool (*ruptureTimePending)[misc::NumPaddedPoints<Cfg>] =
        layer.var<DynamicRupture::RuptureTimePending>(Cfg());
    for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
      for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
        ruptureTimePending[ltsFace][pointIndex] = true;
      }
    }

    // initialize all other variables to zero
    real(*peakSlipRate)[misc::NumPaddedPoints<Cfg>] =
        layer.var<DynamicRupture::PeakSlipRate>(Cfg());
    real(*ruptureTime)[misc::NumPaddedPoints<Cfg>] = layer.var<DynamicRupture::RuptureTime>(Cfg());
    real(*dynStressTime)[misc::NumPaddedPoints<Cfg>] =
        layer.var<DynamicRupture::DynStressTime>(Cfg());
    real(*accumulatedSlipMagnitude)[misc::NumPaddedPoints<Cfg>] =
        layer.var<DynamicRupture::AccumulatedSlipMagnitude>(Cfg());
    real(*slip1)[misc::NumPaddedPoints<Cfg>] = layer.var<DynamicRupture::Slip1>(Cfg());
    real(*slip2)[misc::NumPaddedPoints<Cfg>] = layer.var<DynamicRupture::Slip2>(Cfg());
    real(*slipRateMagnitude)[misc::NumPaddedPoints<Cfg>] =
        layer.var<DynamicRupture::SlipRateMagnitude>(Cfg());
    real(*traction1)[misc::NumPaddedPoints<Cfg>] = layer.var<DynamicRupture::Traction1>(Cfg());
    real(*traction2)[misc::NumPaddedPoints<Cfg>] = layer.var<DynamicRupture::Traction2>(Cfg());

    for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
      for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
        peakSlipRate[ltsFace][pointIndex] = 0;
        ruptureTime[ltsFace][pointIndex] = 0;
        dynStressTime[ltsFace][pointIndex] = 0;
        accumulatedSlipMagnitude[ltsFace][pointIndex] = 0;
        slip1[ltsFace][pointIndex] = 0;
        slip2[ltsFace][pointIndex] = 0;
        slipRateMagnitude[ltsFace][pointIndex] = 0;
        traction1[ltsFace][pointIndex] = 0;
        traction2[ltsFace][pointIndex] = 0;
      }
    }
  });
}

bool BaseDRInitializer::faultProvides(const std::string& parameter) {
  return faultParameterNames_.contains(parameter);
}

bool BaseDRInitializer::faultProvidesInitialStress() {
  const auto names = {
      "T_n", "Pn0", "T_s", "Ts0", "T_d", "Td0", "s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz"};
  return std::ranges::any_of(names, [&](const char* name) { return faultProvides(name); });
}

std::string BaseDRInitializer::onsetIdentifier(int readNucleation) {
  const std::string index = readNucleation > 1 ? std::to_string(readNucleation) : "";
  return "nuc" + index + "_onset";
}

std::string BaseDRInitializer::riseTimeIdentifier(int readNucleation) {
  const std::string index = readNucleation > 1 ? std::to_string(readNucleation) : "";
  return "nuc" + index + "_rise_time";
}

std::pair<std::vector<std::string>, BaseDRInitializer::Parametrization>
    BaseDRInitializer::stressIdentifiers(int readNucleation, bool withPressure) {
  std::vector<std::string> tractionNames;
  std::vector<std::string> cartesianNames;
  std::vector<std::string> commonNames;

  const std::string index = readNucleation > 1 ? std::to_string(readNucleation) : "";

  const auto insertIndex = [&](const std::string& name, const std::string& subscript) {
    return name + index + "_" + subscript;
  };

  if (readNucleation > 0) {
    tractionNames = {insertIndex("Tnuc", "n"), insertIndex("Tnuc", "s"), insertIndex("Tnuc", "d")};
    cartesianNames = {insertIndex("nuc", "xx"),
                      insertIndex("nuc", "yy"),
                      insertIndex("nuc", "zz"),
                      insertIndex("nuc", "xy"),
                      insertIndex("nuc", "yz"),
                      insertIndex("nuc", "xz")};
  } else {
    const auto tnName = faultNameAlternatives({"T_n", "Pn0"});
    const auto tsName = faultNameAlternatives({"T_s", "Ts0"});
    const auto tdName = faultNameAlternatives({"T_d", "Td0"});

    tractionNames = {tnName, tsName, tdName};
    cartesianNames = {"s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz"};
  }
  if (withPressure) {
    if (readNucleation > 0) {
      commonNames.emplace_back(insertIndex("nuc", "p"));
    } else {
      commonNames.emplace_back("p");
    }
  }

  bool allTractionParametersSupplied = true;
  bool allCartesianParametersSupplied = true;
  bool anyTractionParametersSupplied = false;
  bool anyCartesianParametersSupplied = false;
  for (const auto& name : tractionNames) {
    const auto b = faultProvides(name);
    allTractionParametersSupplied &= b;
    anyTractionParametersSupplied |= b;
  }
  for (const auto& name : cartesianNames) {
    const auto b = faultProvides(name);
    allCartesianParametersSupplied &= b;
    anyCartesianParametersSupplied |= b;
  }
  for (const auto& name : commonNames) {
    const auto b = faultProvides(name);
    allCartesianParametersSupplied &= b;
    allTractionParametersSupplied &= b;

    // only insert common names after we checked their existence
    cartesianNames.push_back(name);
    tractionNames.push_back(name);
  }

  if (allCartesianParametersSupplied && !anyTractionParametersSupplied) {
    return {cartesianNames, Parametrization::Cartesian};
  } else if (allTractionParametersSupplied && !anyCartesianParametersSupplied) {
    return {tractionNames, Parametrization::Traction};
  } else {
    // readNucleation numbers the nucleations as the documentation does: 1 for nuc_*, 2 for nuc2_*
    const std::string stress = readNucleation > 0
                                   ? "nucleation stress " + std::to_string(readNucleation) + "."
                                   : std::string("initial stress.");
    logError() << "Please specify a correct parametrization of the" << stress.c_str()
               << "You have either not specified all parameters or an uncommon mixture of "
                  "parameters. Give either all of"
               << cartesianNames << "or all of" << tractionNames << ", but not a mixture of them.";
    return {};
  }
}

std::string BaseDRInitializer::faultNameAlternatives(const std::vector<std::string>& parameter) {
  for (const auto& name : parameter) {
    if (faultProvides(name)) {
      if (name != parameter[0]) {
        logWarning() << "You are using the deprecated fault parameter name" << name << "for"
                     << parameter[0];
      }
      return name;
    }
  }
  return parameter[0];
}

// the argument is a type, which the check takes for an expression in template arguments
// NOLINTBEGIN(bugprone-macro-parentheses)
#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template void BaseDRInitializer::requestParameters<Cfg>(                                         \
      seissol::initializer::FaultParameterDB & faultParameterDB,                                   \
      DynamicRupture::Layer & layer,                                                               \
      const std::unordered_map<std::string, void*>& parameterToStorageMap);
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr::initializer

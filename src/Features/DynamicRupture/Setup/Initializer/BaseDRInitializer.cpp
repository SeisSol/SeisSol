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
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/Transformation.h"
#include "Features/DynamicRupture/FaultGeometry.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/general/init.h"
#include "GeneratedCode/general/kernel.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <Eigen/Dense>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <vector>

#ifndef NDEBUG
#include <cmath>
#endif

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
    // the frame of the fault at each of its points, which turns along a curved face
    const auto frames = faultFramesAtPoints<Cfg>(meshFace, mesh);

    using namespace dr::misc::voigt;
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
      // if we read the traction in strike, dip and normal direction, we first transform it to
      // stress in cartesian coordinates
      const auto& normalAtPoint = frames[quadraturePointOf<Cfg>(pointIndex).value_or(0)].normal;
      const CoordinateT normal{normalAtPoint(0), normalAtPoint(1), normalAtPoint(2)};
      CoordinateT strike{};
      CoordinateT dip{};
      misc::computeStrikeAndDipVectors(normal, strike, dip);
      seissol::transformations::symmetricTensor2RotationMatrix(
          normal, strike, dip, faultTractionToCartesianMatrixView, 0, 0);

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
    // the frame of the fault at each of its points, which turns along a curved face
    const auto frames = faultFramesAtPoints<Cfg>(meshFace, mesh);

    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
      // now rotate the stress in cartesian coordinates to the element aligned coordinate system
      const auto& frame = frames[quadraturePointOf<Cfg>(pointIndex).value_or(0)];
      const auto toCoordinate = [](const auto& vector) {
        return CoordinateT{vector(0), vector(1), vector(2)};
      };
      seissol::transformations::inverseSymmetricTensor2RotationMatrix(toCoordinate(frame.normal),
                                                                      toCoordinate(frame.tangent1),
                                                                      toCoordinate(frame.tangent2),
                                                                      cartesianToFaultCSMatrixView,
                                                                      0,
                                                                      0);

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

void BaseDRInitializer::readFault(DynamicRupture::Storage& drStorage) {
  logQuadratureRules(drStorage);
  bool sourcesDescribed = false;
  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      // parameters to be read from fault parameters yaml file
      std::unordered_map<std::string, void*> parameterToStorageMap;

      // read initial stress and nucleation stress
      const auto addStressesToStorageMap = [&parameterToStorageMap, &layer, this](
                                               StressTensor<Cfg>& initialStress,
                                               int readNucleation) {
        // return pointer to first element, which a layer without faces does not have
        const auto getRawData = [](StressTensor<Cfg>::VectorOfArraysT& vectorOfArrays) {
          return vectorOfArrays.empty() ? nullptr : vectorOfArrays.front().data();
        };
        // fault can be either initialized by traction or by cartesian stress
        // this method reads either the nucleation stress or the initial stress
        // (the porous cells of a run may all lie away from its faults, which then need no pore
        // pressure)
        const bool withPressure =
            model::MaterialOf<Cfg>::Type == model::MaterialType::Poroelastic && layer.size() > 0;
        auto [identifiers, parametrization] = this->stressIdentifiers(readNucleation, withPressure);
        const bool isFaultParameterizedByTraction = parametrization == Parametrization::Traction;
        if (isFaultParameterizedByTraction) {
          // only read traction in normal, strike and dip direction
          parameterToStorageMap.insert({identifiers[0], getRawData(initialStress.xx)});
          parameterToStorageMap.insert({identifiers[1], getRawData(initialStress.xy)});
          parameterToStorageMap.insert({identifiers[2], getRawData(initialStress.xz)});
          // set the rest to zero
          for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
            for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>;
                 ++pointIndex) {
              initialStress.yy[ltsFace][pointIndex] = 0.0;
              initialStress.zz[ltsFace][pointIndex] = 0.0;
              initialStress.yz[ltsFace][pointIndex] = 0.0;
            }
          }
        } else { // read all stress components from the parameter file
          parameterToStorageMap.insert({identifiers[0], getRawData(initialStress.xx)});
          parameterToStorageMap.insert({identifiers[1], getRawData(initialStress.yy)});
          parameterToStorageMap.insert({identifiers[2], getRawData(initialStress.zz)});
          parameterToStorageMap.insert({identifiers[3], getRawData(initialStress.xy)});
          parameterToStorageMap.insert({identifiers[4], getRawData(initialStress.yz)});
          parameterToStorageMap.insert({identifiers[5], getRawData(initialStress.xz)});
        }
        if (withPressure) {
          // the last one of either parametrization
          parameterToStorageMap.insert({identifiers.back(), getRawData(initialStress.p)});
        } else {
          for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
            for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>;
                 ++pointIndex) {
              initialStress.p[ltsFace][pointIndex] = 0.0;
            }
          }
        }

        return isFaultParameterizedByTraction;
      };

      StressTensor<Cfg> initialStress(layer.size());
      const bool initialStressParameterizedByTraction = addStressesToStorageMap(initialStress, 0);

      std::vector<bool> nucleationStressParameterizedByTraction(drParameters_->nucleationCount);
      std::vector<StressTensor<Cfg>> nucleationStresses;
      nucleationStresses.reserve(drParameters_->nucleationCount);
      for (std::uint32_t i = 0; i < drParameters_->nucleationCount; ++i) {
        nucleationStresses.emplace_back(layer.size());
        nucleationStressParameterizedByTraction[i] =
            addStressesToStorageMap(nucleationStresses[i], i + 1);
      }

      // a nucleation may carry its onset and its rise time per point; where it does not, the
      // parameter file's is the one of all of its points. A face holds them for all of its stress
      // sources together, but the fault file is read face by face; hence, what it gives goes
      // through arrays of its own first, as the stresses do.
      const auto sourceCount = stressSourceCount(*drParameters_);
      const auto initialSource = drParameters_->nucleationCount;
      auto* stressSourceOnset = layer.var<DynamicRupture::StressSourceOnset>(Cfg());
      auto* stressSourceRiseTime = layer.var<DynamicRupture::StressSourceRiseTime>(Cfg());
      using PointArrays = StressTensor<Cfg>::VectorOfArraysT;
      std::vector<PointArrays> onsetsFromFault(drParameters_->nucleationCount);
      std::vector<PointArrays> riseTimesFromFault(drParameters_->nucleationCount);
      std::vector<bool> onsetFromFault(drParameters_->nucleationCount);
      std::vector<bool> riseTimeFromFault(drParameters_->nucleationCount);
      for (std::uint32_t i = 0; i < drParameters_->nucleationCount; ++i) {
        const auto onset = onsetIdentifier(i + 1);
        onsetFromFault[i] = this->faultProvides(onset);
        if (onsetFromFault[i]) {
          onsetsFromFault[i].resize(layer.size());
          parameterToStorageMap.insert({onset, reinterpret_cast<real*>(onsetsFromFault[i].data())});
        }
        const auto riseTime = riseTimeIdentifier(i + 1);
        riseTimeFromFault[i] = this->faultProvides(riseTime);
        if (riseTimeFromFault[i]) {
          riseTimesFromFault[i].resize(layer.size());
          parameterToStorageMap.insert(
              {riseTime, reinterpret_cast<real*>(riseTimesFromFault[i].data())});
        }
      }

      // get additional parameters (for derived friction laws)
      addAdditionalParameters(parameterToStorageMap, layer);

      queryParameters<Cfg>(layer, parameterToStorageMap);

      // rotate initial stress to fault coordinate system
      if (initialStressParameterizedByTraction) {
        rotateTractionToCartesianStress(layer, initialStress, faultMesh().mesh);
      }

      // the initial state is the last stress source of the face, the one without a rise time
      auto* stressInFaultCS = layer.var<DynamicRupture::StressSourceInFaultCS>(Cfg());
      rotateStressToFaultCS(
          layer, stressInFaultCS, initialSource, sourceCount, initialStress, faultMesh().mesh);
      if constexpr (NodalImpedance<Cfg>) {
        // Where the boundaries hold the background stress of a damaged material, the sides
        // transport its perturbation, and the background is the fault's as much as the fault
        // file's initial stress is: it is added to it, in the frame of the face, as the
        // impedance of a point keeps it (model::damage::NodalImpedanceParameters).
        const auto* parameters = layer.var<DynamicRupture::NodalImpedanceParams>(Cfg());
        for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
          for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>;
               ++pointIndex) {
            const auto& point = parameters[ltsFace].at(pointIndex);
            for (std::size_t component = 0; component < 6; ++component) {
              stressInFaultCS[ltsFace * sourceCount + initialSource][component][pointIndex] +=
                  point.heldBackground * point.background[component];
            }
          }
        }
      }
      if constexpr (MayMeetDamagedSide<Cfg>) {
        // Of a damaged side, a face that is not damaged itself reads the perturbation of the
        // background stress alone, whether the boundaries hold it or not. So the background
        // belongs to the initial stress of the fault here as well.
        const auto* sideBackground = layer.var<DynamicRupture::SideBackground>(Cfg());
        for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
          for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>;
               ++pointIndex) {
            const auto& background = sideBackground[ltsFace].at(pointIndex);
            for (std::size_t component = 0; component < background.size(); ++component) {
              stressInFaultCS[ltsFace * sourceCount + initialSource][component][pointIndex] +=
                  static_cast<real>(background[component]);
            }
          }
        }
      }
      // rotate nucleation stress to fault coordinate system
      for (std::uint32_t i = 0; i < drParameters_->nucleationCount; ++i) {
        if (nucleationStressParameterizedByTraction[i]) {
          rotateTractionToCartesianStress(layer, nucleationStresses[i], faultMesh().mesh);
        }
        rotateStressToFaultCS(
            layer, stressInFaultCS, i, sourceCount, nucleationStresses[i], faultMesh().mesh);
      }

      std::vector<bool> riseTimeNegative(drParameters_->nucleationCount);
      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t i = 0; i < drParameters_->nucleationCount; ++i) {
          for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>;
               ++pointIndex) {
            stressSourceOnset[ltsFace * sourceCount + i][pointIndex] =
                onsetFromFault[i] ? onsetsFromFault[i][ltsFace][pointIndex]
                                  : static_cast<real>(drParameters_->s0[i]);
            stressSourceRiseTime[ltsFace * sourceCount + i][pointIndex] =
                riseTimeFromFault[i] ? riseTimesFromFault[i][ltsFace][pointIndex]
                                     : static_cast<real>(drParameters_->t0[i]);
            riseTimeNegative[i] = riseTimeNegative[i] ||
                                  stressSourceRiseTime[ltsFace * sourceCount + i][pointIndex] < 0;
          }
        }
        // the initial state is in effect from the start, without a rise time
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
          stressSourceOnset[ltsFace * sourceCount + initialSource][pointIndex] = 0;
          stressSourceRiseTime[ltsFace * sourceCount + initialSource][pointIndex] = 0;
        }
      }

      for (std::uint32_t i = 0; i < drParameters_->nucleationCount; ++i) {
        if (sourcesDescribed) {
          break;
        }
        logInfo() << "Nucleation" << (i + 1) << "is parameterized by"
                  << (nucleationStressParameterizedByTraction[i] ? "traction," : "stress,")
                  << "takes its onset"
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
      if (!sourcesDescribed) {
        logInfo() << "The initial state is parameterized by"
                  << (initialStressParameterizedByTraction ? "traction" : "stress")
                  << "and is in effect from the start.";
        sourcesDescribed = true;
      }

      auto* pressure = layer.var<DynamicRupture::StressSourcePressure>(Cfg());
      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
          pressure[ltsFace * sourceCount + initialSource][pointIndex] =
              initialStress.p[ltsFace][pointIndex];
          for (std::uint32_t i = 0; i < drParameters_->nucleationCount; ++i) {
            pressure[ltsFace * sourceCount + i][pointIndex] =
                nucleationStresses[i].p[ltsFace][pointIndex];
          }
        }
      }
    });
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
void BaseDRInitializer::queryParameters(
    DynamicRupture::Layer& layer,
    const std::unordered_map<std::string, void*>& parameterToStorageMap) {
  using real = Real<Cfg>;
  const auto* drFaceInformation = layer.var<DynamicRupture::FaceInformation>();
  const auto copyCount = faultMesh().backmap.copyCount();

  for (std::size_t copy = 0; copy < copyCount; ++copy) {
    // the faces of the copy, by their mesh ids and by their positions in the layer
    std::vector<std::size_t> faceIDs;
    std::vector<std::size_t> faces;
    for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
      if (drFaceInformation[ltsFace].copy == copy) {
        faceIDs.push_back(drFaceInformation[ltsFace].meshFace);
        faces.push_back(ltsFace);
      }
    }

    for (std::size_t i = 0; i < Cfg::NumSimulations; ++i) {
      seissol::initializer::FaultParameterDB<real> faultParameterDB(i, Cfg::NumSimulations);
      // read parameters from yaml file
      for (const auto& parameterStoragePair : parameterToStorageMap) {
        faultParameterDB.addParameter(parameterStoragePair.first,
                                      static_cast<real*>(parameterStoragePair.second));
      }
      if (copyCount > 1) {
        // the faces of the other copies lie in between
        faultParameterDB.setFaces(faces, misc::NumPaddedPointsSingleSim<Cfg>);
      }
      queryModel<Cfg>(faultParameterDB, faceIDs, copy * Cfg::NumSimulations + i);
    }
  }
}

template <typename Cfg>
void BaseDRInitializer::queryModel(
    seissol::initializer::FaultParameterDB<Real<Cfg>>& faultParameterDB,
    const std::vector<std::size_t>& faceIDs,
    std::size_t simid) {
  // the fused simulations which only fill up the last copy of the faces repeat the first
  // simulations
  simid %= drParameters_->faultFileNames.size();
  // create a query and evaluate the model
  if (!drParameters_->faultFileNames[simid].has_value()) {
    simid = 0;
  }
  {
    const seissol::initializer::FaultGPGenerator<Cfg> queryGen(faultMesh().mesh, faceIDs);
    const auto model = models_(drParameters_->faultFileNames[simid].value(), {"x", "y", "z"});
    faultParameterDB.evaluate(*model, queryGen);
  }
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
  template void BaseDRInitializer::queryParameters<Cfg>(                                           \
      DynamicRupture::Layer & layer,                                                               \
      const std::unordered_map<std::string, void*>& parameterToStorageMap);                        \
  template void BaseDRInitializer::queryModel<Cfg>(                                                \
      seissol::initializer::FaultParameterDB<Real<Cfg>> & faultParameterDB,                        \
      const std::vector<std::size_t>& faceIDs,                                                     \
      std::size_t simid);
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr::initializer

// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "FaultEnergies.h"

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/PreProcessorMacros.h"
#include "Core/Common/Real.h"
#include "Core/Common/Unit.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/HostData.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/MPI.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/OutputAux.h"
#include "Features/DynamicRupture/Solver/FaultConfigBoundary.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Output/Energies.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/EnergyBase.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/anisotropic/Impedance.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <iomanip>
#include <limits>
#include <mpi.h>
#include <string>
#include <string_view>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr::output {

namespace {

constexpr std::string_view SeismicMoment = "seismic_moment";
constexpr std::string_view TotalFrictionalWork = "total_frictional_work";
constexpr std::string_view StaticFrictionalWork = "static_frictional_work";
constexpr std::string_view Potency = "potency";

// (the energy output prints them in a block of their own, see printEnergies(), so their
// descriptors carry no label)
constexpr std::array FaultEnergyDescriptors{
    model::EnergyDescriptor{.name = SeismicMoment,
                            .unit = model::EnergyUnit::Moment,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {},
                            .everyOutput = true},
    model::EnergyDescriptor{.name = TotalFrictionalWork,
                            .unit = model::EnergyUnit::Energy,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {},
                            .everyOutput = true},
    model::EnergyDescriptor{.name = StaticFrictionalWork,
                            .unit = model::EnergyUnit::Energy,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {},
                            .everyOutput = true},
    model::EnergyDescriptor{.name = Potency,
                            .unit = model::EnergyUnit::Scalar,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {},
                            .everyOutput = true},
};
static_assert(model::detail::descriptorsWellFormed(FaultEnergyDescriptors),
              "energy descriptors must be named, unique, and grouped consistently");

/// The strain at the point `point` of what a side transports to the points of a fault face.
template <typename Cfg>
std::array<Real<Cfg>, 6> strainAt(const Real<Cfg> (*transported)[dr::misc::NumPaddedPoints<Cfg>],
                                  std::size_t point) {
  using QI = dr::misc::TransportIndices<Cfg>;
  return {transported[QI::EXX][point],
          transported[QI::EYY][point],
          transported[QI::EZZ][point],
          transported[QI::EXY][point],
          transported[QI::EYZ][point],
          transported[QI::EXZ][point]};
}

/// The traction both sides interpolate at the points of a fault face of the configuration `Cfg`,
/// where the impedance belongs to the point (dr::NodalImpedance): at every point, the matrices are
/// formed from what both sides transport there, as the friction solve forms them and in its
/// precision, and the two tractions are weighted with them, in double precision; without the
/// background of the sides, as the traction of a fault without its initial stress.
template <typename Cfg>
void nodalTractionInterpolated(const dr::NodalImpedanceParameters<Cfg>& params,
                               const Real<Cfg>* qInterpolatedPlus,
                               const Real<Cfg>* qInterpolatedMinus,
                               double* tractionInterpolated) {
  using real = Real<Cfg>;
  using QI = dr::misc::TransportIndices<Cfg>;
  using QShape = const real(*)[dr::misc::NumPaddedPoints<Cfg>];
  const auto* qPlus = reinterpret_cast<QShape>(qInterpolatedPlus);
  const auto* qMinus = reinterpret_cast<QShape>(qInterpolatedMinus);
  auto traction = init::tractionInterpolated<Cfg>::view::create(tractionInterpolated);
  traction.setZero();

  for (std::size_t i = 0; i < dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations; ++i) {
    const auto strainPlus = strainAt<Cfg>(qPlus, i);
    const auto strainMinus = strainAt<Cfg>(qMinus, i);

    real admittancePlus[9];
    real admittanceMinus[9];
    real eta[9];
    real lateralStress[9];
    model::damage::nodalAdmittance(params.at(i),
                                   qPlus[QI::ALPHA][i],
                                   qPlus[QI::BREAKAGE][i],
                                   strainPlus.data(),
                                   qMinus[QI::ALPHA][i],
                                   qMinus[QI::BREAKAGE][i],
                                   strainMinus.data(),
                                   admittancePlus,
                                   admittanceMinus,
                                   eta,
                                   lateralStress);

    double local[3];
    model::damage::interpolatedTraction<double>(
        toDouble(std::to_array(admittancePlus)).data(),
        toDouble(std::to_array(admittanceMinus)).data(),
        toDouble(std::to_array(eta)).data(),
        std::array<double, 3>{qPlus[QI::N][i], qPlus[QI::T1][i], qPlus[QI::T2][i]}.data(),
        std::array<double, 3>{qMinus[QI::N][i], qMinus[QI::T1][i], qMinus[QI::T2][i]}.data(),
        local);
    // without the background, as the traction of a fault without the initial stress
    real background[3];
    model::damage::transportedBackgroundTraction(params.at(i), background);
    auto tractionOfSim = multisim::simtensor<Cfg>(traction, i % Cfg::NumSimulations);
    for (std::size_t direction = 0; direction < 3; ++direction) {
      tractionOfSim(i / Cfg::NumSimulations, direction) = local[direction] - background[direction];
    }
  }
}

template <typename Cfg>
std::array<double, Cfg::NumSimulations>
    computeStaticWork(const void* degreesOfFreedomPlus,
                      const void* degreesOfFreedomMinus,
                      const kernels::FaultSideData& dataPlus,
                      const kernels::FaultSideData& dataMinus,
                      [[maybe_unused]] const dr::NodalImpedanceParameters<Cfg>& nodalParams,
                      const DRFaceInformation& faceInfo,
                      const DRGodunovData<Cfg>& godunovData,
                      const dr::ImpedanceMatrices<Cfg>& impedanceMatrices,
                      const Real<Cfg> slip[seissol::tensor::slipInterpolated<Cfg>::size()],
                      const GlobalData<Cfg>& global) {
  using real = Real<Cfg>;

  alignas(PagesizeStack) real qInterpolatedPlus[tensor::QInterpolatedPlus<Cfg>::size()];
  alignas(PagesizeStack) real qInterpolatedMinus[tensor::QInterpolatedMinus<Cfg>::size()];
  alignas(Alignment) double tractionInterpolated[tensor::tractionInterpolated<Cfg>::size()];
  alignas(Alignment) real tracePlus[kernels::SolverOf<Cfg>::FaceTraceSize];
  alignas(Alignment) real traceMinus[kernels::SolverOf<Cfg>::FaceTraceSize];

  // the field of each side on the face, in the side's own parametrisation of the face, as the
  // cells write their traces; the evaluation at the points of the fault reads the minus side
  // through the reflection of the face (its member 1)
  kernels::faultTraceOfDofs<Cfg>(
      faceInfo.sideConfigs[0], faceInfo.plusSide, degreesOfFreedomPlus, dataPlus, tracePlus);
  kernels::faultTraceOfDofs<Cfg>(
      faceInfo.sideConfigs[1], faceInfo.minusSide, degreesOfFreedomMinus, dataMinus, traceMinus);

  dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg> krnl;
  krnl.bindGlobals(global);
  const auto toPoints = [&](std::size_t side, const real* trace, real* qInterpolated) {
    kernels::bindOperands<Cfg>(krnl,
                               kernels::heldBy(godunovData),
                               kernels::operand<tensor::faceTraceNeighbor>(trace),
                               kernels::operand<tensor::QInterpolated>(qInterpolated));
    krnl.execute(side);
  };
  toPoints(0, tracePlus, qInterpolatedPlus);
  toPoints(1, traceMinus, qInterpolatedMinus);

  constexpr auto Variant = configIdOf<Cfg>();
  if constexpr (dr::NodalImpedance<Cfg>) {
    // the averaging weights belong to the points, and follow what both sides transport there
    nodalTractionInterpolated<Cfg>(
        nodalParams, qInterpolatedPlus, qInterpolatedMinus, tractionInterpolated);
  } else if constexpr (dr::PointwiseImpedances<Cfg>) {
    // the averaging weights are those of each point, so the contraction the kernel below does with
    // one pair of matrices for the whole face is done point by point instead
    auto traction = init::tractionInterpolated<Cfg>::view::create(tractionInterpolated);
    auto plus = init::QInterpolatedPlus<Cfg>::view::create(qInterpolatedPlus);
    auto minus = init::QInterpolatedMinus<Cfg>::view::create(qInterpolatedMinus);
    traction.setZero();
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      auto tractionOfSim = multisim::simtensor<Cfg>(traction, sim);
      const auto plusOfSim = multisim::simtensor<Cfg>(plus, sim);
      const auto minusOfSim = multisim::simtensor<Cfg>(minus, sim);
      for (std::size_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
        const auto index = point * Cfg::NumSimulations + sim;
        const auto weightsPlus = init::tractionPlusMatrix<Cfg>::view::create(
            const_cast<real*>(impedanceMatrices.tractionPlus.at(index)));
        const auto weightsMinus = init::tractionMinusMatrix<Cfg>::view::create(
            const_cast<real*>(impedanceMatrices.tractionMinus.at(index)));
        weightsPlus.forall([&](const auto* entry, const auto& weight) {
          tractionOfSim(point, entry[1]) +=
              static_cast<double>(weight) * plusOfSim(point, entry[0]);
        });
        weightsMinus.forall([&](const auto* entry, const auto& weight) {
          tractionOfSim(point, entry[1]) +=
              static_cast<double>(weight) * minusOfSim(point, entry[0]);
        });
      }
    }
  } else {
    runtime::dynamicRupture::kernel::computeTractionInterpolated trKrnl;
    trKrnl.tractionPlusMatrix =
        runtime::init::tractionPlusMatrix::view(Variant, impedanceMatrices.tractionPlus.at(0));
    trKrnl.tractionMinusMatrix =
        runtime::init::tractionMinusMatrix::view(Variant, impedanceMatrices.tractionMinus.at(0));
    trKrnl.QInterpolatedPlus = runtime::init::QInterpolatedPlus::view(Variant, qInterpolatedPlus);
    trKrnl.QInterpolatedMinus =
        runtime::init::QInterpolatedMinus::view(Variant, qInterpolatedMinus);
    trKrnl.tractionInterpolated =
        runtime::init::tractionInterpolated::view(Variant, tractionInterpolated);
    trKrnl.execute(Variant);
  }

  alignas(Alignment) double staticFrictionalWork[tensor::staticFrictionalWork<Cfg>::size()]{};

  runtime::dynamicRupture::kernel::accumulateStaticFrictionalWork feKrnl;
  feKrnl.slipInterpolated = runtime::init::slipInterpolated::view(Variant, slip);
  feKrnl.tractionInterpolated =
      runtime::init::tractionInterpolated::view(Variant, tractionInterpolated);
  feKrnl.staticFrictionalWork =
      runtime::init::staticFrictionalWork::view(Variant, staticFrictionalWork);
  feKrnl.minusSurfaceArea = -0.5 * godunovData.doubledSurfaceArea;

  if constexpr (MayBeCurved<Cfg>) {
    // a face that may be curved weighs every point with its own surface Jacobian, which rides on
    // the traction there
    auto traction = init::tractionInterpolated<Cfg>::view::create(tractionInterpolated);
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      auto tractionOfSim = multisim::simtensor<Cfg>(traction, sim);
      for (std::size_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
        for (std::size_t direction = 0; direction < Cell::Dim; ++direction) {
          tractionOfSim(point, direction) *= godunovData.surfaceJacobians[point];
        }
      }
    }
    feKrnl.minusSurfaceArea = -0.5;
  }
  feKrnl.execute(Variant);

  std::array<double, Cfg::NumSimulations> frictionalWorkReturn{};
  std::copy_n(staticFrictionalWork, Cfg::NumSimulations, frictionalWorkReturn.begin());
  return frictionalWorkReturn;
}

/// Adds the frictional work, the seismic moment and the potency of the faces of `layer`, which
/// compute in the configuration `Cfg`, and lowers the times since the slip rate fell below its
/// threshold to the ones of these faces; for the `simulationCount` simulations of the run, which
/// the copies of the faces hold.
template <typename Cfg>
void addFaultEnergies(const DynamicRupture::Layer& layer,
                      const FaultSides::Storage& sides,
                      const GlobalData<Cfg>& global,
                      std::size_t simulationCount,
                      writer::EnergiesStorage& energies,
                      std::vector<double>& minTimeSinceSlipRateBelowThreshold) {
  using real = Real<Cfg>;
  constexpr auto SimCount = Cfg::NumSimulations;

  // the fused simulations of all copies; the copy c holds the simulations from c * SimCount on
  const auto copyCount = (simulationCount + SimCount - 1) / SimCount;
  const auto allCount = copyCount * SimCount;

  std::vector<double> totalFrictionalWorkData(allCount);
  std::vector<double> staticFrictionalWorkData(allCount);
  std::vector<double> seismicMomentData(allCount);
  std::vector<double> potencyData(allCount);
  auto* totalFrictionalWork = totalFrictionalWorkData.data();
  auto* staticFrictionalWork = staticFrictionalWorkData.data();
  auto* seismicMoment = seismicMomentData.data();
  auto* potency = potencyData.data();

  // the unknowns of the cells at the output time, when the slip is taken as well (those of cells on
  // other ranks come from dofSync)
  void* const* timeDofsPlus = layer.var<DynamicRupture::TimeDofsPlus>();
  void* const* timeDofsMinus = layer.var<DynamicRupture::TimeDofsMinus>();

  const auto* godunovData = layer.var<DynamicRupture::GodunovData>(Cfg());
  const auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
  const auto* drEnergyOutput = layer.var<DynamicRupture::DREnergyOutputVar>(Cfg());
  const auto* waveSpeedsPlus = layer.var<DynamicRupture::WaveSpeedsPlus>(Cfg());
  const auto* waveSpeedsMinus = layer.var<DynamicRupture::WaveSpeedsMinus>(Cfg());
  const auto* impedanceMatrices = layer.var<DynamicRupture::ImpedanceMatrices>(Cfg());
  const auto* nodalImpedanceParams = layer.var<DynamicRupture::NodalImpedanceParams>(Cfg());
  const auto layerSize = layer.size();

#if !NVHPC_AVOID_OMP
#pragma omp parallel for reduction(+ : totalFrictionalWork[ : allCount],                           \
                                       staticFrictionalWork[ : allCount],                          \
                                       seismicMoment[ : allCount],                                 \
                                       potency[ : allCount])
#endif
  for (std::size_t i = 0; i < layerSize; ++i) {
    if (faceInformation[i].plusSideOnThisRank) {
      const auto staticFrictionalWorkIncrease =
          computeStaticWork<Cfg>(timeDofsPlus[i],
                                 timeDofsMinus[i],
                                 kernels::faultSideData<Cfg>(layer, sides, i, 0),
                                 kernels::faultSideData<Cfg>(layer, sides, i, 1),
                                 nodalImpedanceParams[i],
                                 faceInformation[i],
                                 godunovData[i],
                                 impedanceMatrices[i],
                                 drEnergyOutput[i].slip,
                                 global);

      const auto offset = faceInformation[i].copy * SimCount;

#pragma omp simd
      for (size_t sim = 0; sim < SimCount; sim++) {
        staticFrictionalWork[offset + sim] += staticFrictionalWorkIncrease[sim];
        for (std::size_t j = 0; j < seissol::dr::misc::NumBoundaryGaussPoints<Cfg>; ++j) {
          totalFrictionalWork[offset + sim] +=
              drEnergyOutput[i].frictionalEnergy[j * SimCount + sim];
        }

        // the weight of a point in an integral over the face: the quadrature weight, times the
        // surface Jacobian there where the face may be curved, and times the one of the whole face
        // below where it is plane
        const double areaWeight = MayBeCurved<Cfg> ? 1.0 : godunovData[i].doubledSurfaceArea;
        const auto pointWeight = [&](std::size_t point) -> double {
          if constexpr (MayBeCurved<Cfg>) {
            return init::quadweightsF64<Cfg>::Values[point] *
                   godunovData[i].surfaceJacobians[point];
          } else {
            return init::quadweightsF64<Cfg>::Values[point];
          }
        };
        double potencyIncrease = 0.0;
        double momentIncrease = 0.0;

        if constexpr (seissol::dr::FullFaultImpedance<Cfg>) {
          // The modulus turning potency into moment is d^T Gamma d with the fault-local
          // Christoffel matrix Gamma and the unit slip direction d, i.e. the contraction of the
          // moment tensor C_ijkl (n_k d_l + n_l d_k) / 2 with the source geometry. Both the
          // orientation of the fault and the rake enter, so the modulus varies from point to
          // point and cannot be pulled out of the quadrature sum.
          constexpr int Count = seissol::dr::TractionCount<Cfg>;
          static_assert(tensor::Zplus<Cfg>::size() == Count * Count &&
                        tensor::Zminus<Cfg>::size() == Count * Count);
          using AnisotropicImpedance = model::ImpedanceCompute<model::AnisotropicMaterial>;

          // The modulus of the medium with the admittance `data` along the slip (d1, d2). A porous
          // solid has an isotropic frame, whose shear modulus rho * cs^2 is; the fluid carries no
          // shear. That a side has no pores shows in its admittance: no fluid passes there.
          const auto modulusAlong = [](const real* data,
                                       const seissol::dr::WaveSpeeds<Cfg>& speeds,
                                       std::size_t index,
                                       double d1,
                                       double d2) -> double {
            const Eigen::Matrix<double, Count, Count> admittance =
                Eigen::Map<const Eigen::Matrix<real, Count, Count>>(data).template cast<double>();
            if (seissol::dr::PorousFault<Cfg> && admittance(Count - 1, Count - 1) != 0) {
              return speeds.density(index) * speeds.sWaveVelocity(index) *
                     speeds.sWaveVelocity(index);
            }
            const auto gamma = AnisotropicImpedance::christoffelFromAdmittance(
                admittance.template topLeftCorner<3, 3>(), speeds.density(index));
            return gamma(1, 1) * d1 * d1 + (gamma(1, 2) + gamma(2, 1)) * d1 * d2 +
                   gamma(2, 2) * d2 * d2;
          };

          const seissol::dr::misc::PointColumns<init::slipInterpolated<Cfg>, const real> slip(
              drEnergyOutput[i].slip);

          for (std::size_t k = 0; k < seissol::dr::misc::NumBoundaryGaussPoints<Cfg>; ++k) {
            const auto index = k * SimCount + sim;

            // the rake is taken from the net slip; it is the instantaneous one only as long as
            // the slip direction does not turn during rupture
            const double slipStrike = slip[1][index];
            const double slipDip = slip[2][index];
            const double magnitude = std::sqrt(slipStrike * slipStrike + slipDip * slipDip);
            const double d1 = magnitude > 0 ? slipStrike / magnitude : 1.0;
            const double d2 = magnitude > 0 ? slipDip / magnitude : 0.0;

            // the admittance and the density are read at this point of the face, since a material
            // varying along the fault gives a different Christoffel matrix there
            const double muPlus = modulusAlong(
                impedanceMatrices[i].impedance.at(index), waveSpeedsPlus[i], index, d1, d2);
            const double muMinus = modulusAlong(
                impedanceMatrices[i].impedanceNeig.at(index), waveSpeedsMinus[i], index, d1, d2);

            const double slipIncrease = drEnergyOutput[i].accumulatedSlip[index] * pointWeight(k);
            potencyIncrease += slipIncrease;
            momentIncrease += slipIncrease * 2.0 * muPlus * muMinus / (muPlus + muMinus);
          }
          potencyIncrease *= areaWeight;
          momentIncrease *= areaWeight;
        } else {
          // rho * cs^2 is the shear modulus of an isotropic solid, for a damaged one that of its
          // undamaged moduli
          const auto shearModulus = [&](std::size_t index) {
            const double muPlus = waveSpeedsPlus[i].density(index) *
                                  waveSpeedsPlus[i].sWaveVelocity(index) *
                                  waveSpeedsPlus[i].sWaveVelocity(index);
            const double muMinus = waveSpeedsMinus[i].density(index) *
                                   waveSpeedsMinus[i].sWaveVelocity(index) *
                                   waveSpeedsMinus[i].sWaveVelocity(index);
            return 2.0 * muPlus * muMinus / (muPlus + muMinus);
          };
          if constexpr (seissol::dr::PointwiseImpedances<Cfg>) {
            // the modulus of each point, where the material varies along the fault
            for (std::size_t k = 0; k < seissol::dr::misc::NumBoundaryGaussPoints<Cfg>; ++k) {
              const auto index = k * SimCount + sim;
              const double slipIncrease = drEnergyOutput[i].accumulatedSlip[index] * pointWeight(k);
              potencyIncrease += slipIncrease;
              momentIncrease += slipIncrease * shearModulus(index);
            }
            potencyIncrease *= areaWeight;
            momentIncrease *= areaWeight;
          } else {
            const double mu = shearModulus(0);
            for (std::size_t k = 0; k < seissol::dr::misc::NumBoundaryGaussPoints<Cfg>; ++k) {
              potencyIncrease +=
                  drEnergyOutput[i].accumulatedSlip[k * SimCount + sim] * pointWeight(k);
            }
            potencyIncrease *= areaWeight;
            momentIncrease = potencyIncrease * mu;
          }
        }

        potency[offset + sim] += potencyIncrease;
        seismicMoment[offset + sim] += momentIncrease;
      }
    }
  }

  std::vector<double> localMinData(allCount, std::numeric_limits<double>::max());
  auto* localMin = localMinData.data();

#if !NVHPC_AVOID_OMP
#pragma omp parallel for reduction(min : localMin[ : allCount]) default(none)                      \
    shared(layerSize, drEnergyOutput, faceInformation, SimCount, allCount)
#endif
  for (std::size_t i = 0; i < layerSize; ++i) {
    if (faceInformation[i].plusSideOnThisRank) {
      const auto offset = faceInformation[i].copy * SimCount;

#pragma omp simd
      for (size_t sim = 0; sim < SimCount; sim++) {
        for (std::size_t j = 0; j < seissol::dr::misc::NumBoundaryGaussPoints<Cfg>; ++j) {
          localMin[offset + sim] = std::min(
              static_cast<double>(
                  drEnergyOutput[i]
                      .timeSinceSlipRateBelowThreshold[static_cast<size_t>(j * SimCount) + sim]),
              localMin[offset + sim]);
        }
      }
    }
  }

  // the fused simulations past the last simulation of the run only fill up the last copy
  for (std::size_t sim = 0; sim < simulationCount; ++sim) {
    minTimeSinceSlipRateBelowThreshold[sim] =
        std::min(localMin[sim], minTimeSinceSlipRateBelowThreshold[sim]);
  }

  for (std::size_t sim = 0; sim < simulationCount; ++sim) {
    energies.energy(TotalFrictionalWork, sim) += totalFrictionalWork[sim];
    energies.energy(StaticFrictionalWork, sim) += staticFrictionalWork[sim];
    energies.energy(SeismicMoment, sim) += seismicMoment[sim];
    energies.energy(Potency, sim) += potency[sim];
  }
}

} // namespace

FaultEnergies::FaultEnergies(DynamicRupture::Storage& faults,
                             const FaultSides::Storage& sides,
                             GlobalDataStore& globalData,
                             FaultStop stop)
    : faults_(faults), sides_(sides), globalData_(globalData), stop_(stop),
      // the stop by the slip rates is on exactly when a finite time after the rupture is given
      stopBySlipRate_(stop.maxTimePostRupture < std::numeric_limits<double>::max()),
      stopByMomentRate_(stop.momentRateThreshold > 0) {}

void FaultEnergies::addEnergies(writer::EnergiesStorage& energies, std::size_t simulationCount) {
  simulationCount_ = simulationCount;
  minTimeSinceSlipRateBelowThreshold_.assign(simulationCount, 0.0);
  minTimeSinceMomentRateBelowThreshold_.assign(simulationCount, 0.0);
  seismicMomentPrevious_.assign(simulationCount, 0.0);
  for (const auto& descriptor : FaultEnergyDescriptors) {
    energies.addEnergy(descriptor);
  }
}

void FaultEnergies::addHostData(seissol::initializer::HostData& hostData) {
  hostData.add<DynamicRupture::DREnergyOutputVar>(faults_);
}

void FaultEnergies::computeEnergies(writer::EnergiesStorage& energies, bool /*volume*/) {
  std::ranges::fill(minTimeSinceSlipRateBelowThreshold_, std::numeric_limits<double>::max());

  for (const auto& layer : faults_.leaves()) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      // (a material without faults has no fault face, see initializeDynamicRuptureMatrices)
      if constexpr (model::MaterialOf<Cfg>::SupportsDR) {
        addFaultEnergies<Cfg>(layer,
                              sides_,
                              globalData_.onHost<Cfg>(),
                              simulationCount_,
                              energies,
                              minTimeSinceSlipRateBelowThreshold_);
      }
    });
  }
}

void FaultEnergies::energiesSummed(const writer::EnergiesStorage& energies, double time) {
  if (stopBySlipRate_) {
    Mpi::mpi.allreduceContainer(minTimeSinceSlipRateBelowThreshold_, MPI_MIN);
  }
  if ((Mpi::mpi.rank() == 0) && stopByMomentRate_) {
    for (std::size_t sim = 0; sim < simulationCount_; sim++) {
      const double seismicMomentRate =
          (energies.energy(SeismicMoment, sim) - seismicMomentPrevious_[sim]) / stop_.interval;
      seismicMomentPrevious_[sim] = energies.energy(SeismicMoment, sim);
      if (time > 0 && seismicMomentRate < stop_.momentRateThreshold) {
        minTimeSinceMomentRateBelowThreshold_[sim] += stop_.interval;
      } else {
        minTimeSinceMomentRateBelowThreshold_[sim] = 0.0;
      }
    }
  }
}

void FaultEnergies::printEnergies(const writer::EnergiesStorage& energies,
                                  std::size_t sim,
                                  const writer::EnergyPrinting& printing,
                                  bool /*volume*/) const {
  const auto printValue = [&](double value, const SIUnit& unit) {
    return unit.formatScientific(value, {}, printing.precision);
  };
  const auto magnitude = [](double moment) { return 2.0 / 3.0 * std::log10(moment) - 6.07; };

  const auto totalFrictionalWork = energies.energy(TotalFrictionalWork, sim);
  if (std::abs(totalFrictionalWork) > 1.e-20) {
    const auto staticFrictionalWork = energies.energy(StaticFrictionalWork, sim);
    const auto seismicMoment = energies.energy(SeismicMoment, sim);
    const auto ratio1 = staticFrictionalWork / totalFrictionalWork * 100.0;
    const auto ratio2 = (totalFrictionalWork - staticFrictionalWork) / totalFrictionalWork * 100.0;
    logInfo() << std::setprecision(printing.precision) << printing.prefix.c_str()
              << "Frictional work: " << printValue(totalFrictionalWork, UnitEnergy).c_str()
              << ", static" << ratio1 << "% , radiated" << ratio2 << "%";

    logInfo() << std::setprecision(printing.precision) << printing.prefix.c_str()
              << "Seismic moment (without plasticity):"
              << printValue(seismicMoment, UnitMoment).c_str()
              << ", Mw:" << magnitude(seismicMoment);
  }
}

bool FaultEnergies::mayStop() {
  // (both decide on all ranks)
  const bool bySlipRate =
      stopBySlipRate_ && mayStop(minTimeSinceSlipRateBelowThreshold_, "All slip rates are");
  const bool byMomentRate = stopByMomentRate_ && mayStop(minTimeSinceMomentRateBelowThreshold_,
                                                         "The seismic moment rate is");
  return bySlipRate || byMomentRate;
}

bool FaultEnergies::mayStop(const std::vector<double>& timeSinceThreshold,
                            const std::string& prefixMessage) const {
  // A simulation counts as "ready to abort" once it has been below the threshold
  // for longer than the configured time. Simulations that have not reached the
  // threshold at all are still running and must block the abort; simulations that
  // never entered the observation window (timeSinceThreshold == 0, or the largest
  // double with which the minimum over the faces starts, or infinite where every
  // point still waits for its rupture) carry no information and must *not* block
  // it, or a single such simulation would keep a fused run alive indefinitely --
  // and must not count as ready either, or a run would abort before its rupture.
  std::size_t abortCount = 0;
  std::size_t decidableCount = 0;
  for (std::size_t sim = 0; sim < simulationCount_; sim++) {
    if ((timeSinceThreshold[sim] > 0) and
        (timeSinceThreshold[sim] < std::numeric_limits<double>::max())) {
      ++decidableCount;
      if (static_cast<double>(timeSinceThreshold[sim]) < stop_.maxTimePostRupture) {
        logInfo() << prefixMessage.c_str() << "below threshold since" << timeSinceThreshold[sim]
                  << "s; in simulation: " << sim
                  << "(lower than the abort criteria: " << stop_.maxTimePostRupture << "s)";
      } else {
        logInfo() << prefixMessage.c_str() << "below threshold since" << timeSinceThreshold[sim]
                  << "s; in simulation: " << sim
                  << "(greater than the abort criteria: " << stop_.maxTimePostRupture << "s)";
        ++abortCount;
      }
    }
  }

  bool abort = (decidableCount > 0) and (abortCount == decidableCount);
  Mpi::mpi.broadcast(&abort, 0);
  return abort;
}

} // namespace seissol::dr::output

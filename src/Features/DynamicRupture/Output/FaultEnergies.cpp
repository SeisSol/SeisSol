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
#include "Core/Memory/HostData.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/MPI.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Output/Energies.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/EnergyBase.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/anisotropic/Impedance.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/StarOperands.h"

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
                            .shortLabel = {}},
    model::EnergyDescriptor{.name = TotalFrictionalWork,
                            .unit = model::EnergyUnit::Energy,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {}},
    model::EnergyDescriptor{.name = StaticFrictionalWork,
                            .unit = model::EnergyUnit::Energy,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {}},
    model::EnergyDescriptor{.name = Potency,
                            .unit = model::EnergyUnit::Scalar,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {}},
};
static_assert(model::detail::descriptorsWellFormed(FaultEnergyDescriptors),
              "energy descriptors must be named, unique, and grouped consistently");

/// The traction both sides interpolate at the points of a fault face of the configuration `Cfg`,
/// where the impedance belongs to the point (dr::NodalImpedance): at every point, the matrices are
/// formed from what both sides transport there, as the friction solve forms them, and the two
/// tractions are weighted with them; without the background of the sides, as the traction of a
/// fault without its initial stress. The traction is laid out as the slip it is contracted with,
/// one row of points per component.
template <typename Cfg>
void nodalTractionInterpolated(const dr::NodalImpedanceParameters<Cfg>& params,
                               const Real<Cfg>* qInterpolatedPlus,
                               const Real<Cfg>* qInterpolatedMinus,
                               Real<Cfg>* tractionInterpolated) {
  using real = Real<Cfg>;
  using QI = dr::misc::TransportIndices<Cfg>;
  constexpr auto Points = dr::misc::NumPaddedPoints<Cfg>;
  static_assert(tensor::tractionInterpolated<Cfg>::size() == tensor::slipInterpolated<Cfg>::size(),
                "the traction is laid out as the slip it is contracted with");

  using QShape = const real(*)[Points];
  const auto* qPlus = reinterpret_cast<QShape>(qInterpolatedPlus);
  const auto* qMinus = reinterpret_cast<QShape>(qInterpolatedMinus);
  auto* traction = reinterpret_cast<real(*)[Points]>(tractionInterpolated);

  for (std::size_t i = 0; i < Points; ++i) {
    const auto strain = [i](QShape side, real* into) {
      into[0] = side[QI::EXX][i];
      into[1] = side[QI::EYY][i];
      into[2] = side[QI::EZZ][i];
      into[3] = side[QI::EXY][i];
      into[4] = side[QI::EYZ][i];
      into[5] = side[QI::EXZ][i];
    };
    real strainPlus[6];
    real strainMinus[6];
    strain(qPlus, strainPlus);
    strain(qMinus, strainMinus);

    real admittancePlus[9];
    real admittanceMinus[9];
    real eta[9];
    real lateralStress[9];
    model::damage::nodalAdmittance(params.at(i),
                                   qPlus[QI::ALPHA][i],
                                   qPlus[QI::BREAKAGE][i],
                                   strainPlus,
                                   qMinus[QI::ALPHA][i],
                                   qMinus[QI::BREAKAGE][i],
                                   strainMinus,
                                   admittancePlus,
                                   admittanceMinus,
                                   eta,
                                   lateralStress);

    const real tractionPlus[3] = {qPlus[QI::N][i], qPlus[QI::T1][i], qPlus[QI::T2][i]};
    const real tractionMinus[3] = {qMinus[QI::N][i], qMinus[QI::T1][i], qMinus[QI::T2][i]};
    real local[3];
    model::damage::interpolatedTraction(
        admittancePlus, admittanceMinus, eta, tractionPlus, tractionMinus, local);
    // without the background, as the traction of a fault without the initial stress
    real background[3];
    model::damage::transportedBackgroundTraction(params.at(i), background);
    for (std::size_t direction = 0; direction < 3; ++direction) {
      traction[direction][i] = local[direction] - background[direction];
    }
  }
}

template <typename Cfg>
std::array<Real<Cfg>, Cfg::NumSimulations>
    computeStaticWork(const Real<Cfg>* degreesOfFreedomPlus,
                      const Real<Cfg>* degreesOfFreedomMinus,
                      [[maybe_unused]] const DynamicRupture::SideLocalData<Cfg>& sidePlus,
                      [[maybe_unused]] const DynamicRupture::SideLocalData<Cfg>& sideMinus,
                      [[maybe_unused]] const dr::NodalImpedanceParameters<Cfg>& nodalParams,
                      const DRFaceInformation& faceInfo,
                      const DRGodunovData<Cfg>& godunovData,
                      const dr::ImpedanceMatrices<Cfg>& impedanceMatrices,
                      const Real<Cfg> slip[seissol::tensor::slipInterpolated<Cfg>::size()],
                      const GlobalData<Cfg>& global) {
  using real = Real<Cfg>;

  alignas(PagesizeStack) real qInterpolatedPlus[tensor::QInterpolatedPlus<Cfg>::size()];
  alignas(PagesizeStack) real qInterpolatedMinus[tensor::QInterpolatedMinus<Cfg>::size()];
  alignas(Alignment) real tractionInterpolated[tensor::tractionInterpolated<Cfg>::size()];
  // what the two cells transport, which is their state where the flux of the solver is linear
  alignas(Alignment) real qPlus[tensor::I<Cfg>::size()];
  alignas(Alignment) real qMinus[tensor::I<Cfg>::size()];
  alignas(Alignment) real tracePlus[tensor::faceTrace<Cfg>::size()];
  alignas(Alignment) real traceMinus[tensor::faceTrace<Cfg>::size()];

  if constexpr (kernels::TransportsMoreThanState<Cfg>) {
    // what a damaged cell transports is a function of its state -- the stress above all -- and
    // of its material, which each side gives for its own cell
    alignas(Alignment) real statePlus[tensor::Q<Cfg>::size()];
    alignas(Alignment) real stateMinus[tensor::Q<Cfg>::size()];
    // needed to counter potential mis-alignment
    std::memcpy(statePlus, degreesOfFreedomPlus, sizeof(statePlus));
    std::memcpy(stateMinus, degreesOfFreedomMinus, sizeof(stateMinus));
    kernels::Time<Cfg>::stateToTransport(statePlus, sidePlus, qPlus);
    kernels::Time<Cfg>::stateToTransport(stateMinus, sideMinus, qMinus);
  } else {
    static_assert(tensor::Q<Cfg>::size() == tensor::I<Cfg>::size());
    // needed to counter potential mis-alignment
    std::memcpy(qPlus, degreesOfFreedomPlus, sizeof(qPlus));
    std::memcpy(qMinus, degreesOfFreedomMinus, sizeof(qMinus));
  }

  // the field of each side on the face, in the side's own parametrisation of the face, as the
  // cells write their traces; the evaluation at the points of the fault reads the minus side
  // through the reflection of the face (its member 1)
  kernel::faceTrace<Cfg> traceKrnl;
  traceKrnl.bindGlobals(global);
  traceKrnl.I = qPlus;
  traceKrnl.faceTrace = tracePlus;
  traceKrnl.execute(faceInfo.plusSide);
  traceKrnl.I = qMinus;
  traceKrnl.faceTrace = traceMinus;
  traceKrnl.execute(faceInfo.minusSide);

  dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg> krnl;
  krnl.bindGlobals(global);
  kernels::bindFaultRotation<Cfg>(krnl, godunovData.dataTinvT);

  krnl.QInterpolated = qInterpolatedPlus;
  krnl.faceTraceNeighbor = tracePlus;
  krnl.execute(0);

  krnl.QInterpolated = qInterpolatedMinus;
  krnl.faceTraceNeighbor = traceMinus;
  krnl.execute(1);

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
          tractionOfSim(point, entry[1]) += weight * plusOfSim(point, entry[0]);
        });
        weightsMinus.forall([&](const auto* entry, const auto& weight) {
          tractionOfSim(point, entry[1]) += weight * minusOfSim(point, entry[0]);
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

  alignas(Alignment) real staticFrictionalWork[tensor::staticFrictionalWork<Cfg>::size()]{};

  runtime::dynamicRupture::kernel::accumulateStaticFrictionalWork feKrnl;
  feKrnl.slipInterpolated = runtime::init::slipInterpolated::view(Variant, slip);
  feKrnl.tractionInterpolated =
      runtime::init::tractionInterpolated::view(Variant, tractionInterpolated);
  feKrnl.staticFrictionalWork =
      runtime::init::staticFrictionalWork::view(Variant, staticFrictionalWork);
  feKrnl.minusSurfaceArea = -0.5 * godunovData.doubledSurfaceArea;

  // a face that may be curved weighs every point with its own surface Jacobian, which rides on
  // the slip there (written only there, read by the kernel below)
  // NOLINTNEXTLINE(misc-const-correctness)
  alignas(Alignment) real weightedSlip[tensor::slipInterpolated<Cfg>::size()]{};
  if constexpr (MayBeCurved<Cfg>) {
    using SlipShapeT = real(*)[seissol::dr::misc::NumPaddedPoints<Cfg>];
    const auto* slipOfPoints =
        reinterpret_cast<const real(*)[seissol::dr::misc::NumPaddedPoints<Cfg>]>(slip);
    auto* weighted = reinterpret_cast<SlipShapeT>(weightedSlip);
    for (std::size_t direction = 0; direction < Cell::Dim; ++direction) {
      for (std::size_t index = 0; index < seissol::dr::misc::NumPaddedPoints<Cfg>; ++index) {
        weighted[direction][index] = slipOfPoints[direction][index] *
                                     godunovData.surfaceJacobians[index / Cfg::NumSimulations];
      }
    }
    feKrnl.slipInterpolated = runtime::init::slipInterpolated::view(Variant, weightedSlip);
    feKrnl.minusSurfaceArea = -0.5;
  }
  feKrnl.execute(Variant);

  std::array<real, Cfg::NumSimulations> frictionalWorkReturn{};
  std::copy_n(staticFrictionalWork, Cfg::NumSimulations, frictionalWorkReturn.begin());
  return frictionalWorkReturn;
}

/// Adds the frictional work, the seismic moment and the potency of the faces of `layer`, which
/// compute in the configuration `Cfg`, and lowers the times since the slip rate fell below its
/// threshold to the ones of these faces; for the `simulationCount` simulations of the run, which
/// the copies of the faces hold.
template <typename Cfg>
void addFaultEnergies(const DynamicRupture::Layer& layer,
                      const GlobalData<Cfg>& global,
                      std::size_t simulationCount,
                      writer::EnergiesStorage& energies,
                      std::vector<double>& minTimeSinceSlipRateBelowThreshold) {
  using real = Real<Cfg>;
  using MaterialT = model::MaterialOf<Cfg>;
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
  real* const* timeDofsPlus = layer.var<DynamicRupture::TimeDofsPlus>(Cfg());
  real* const* timeDofsMinus = layer.var<DynamicRupture::TimeDofsMinus>(Cfg());

  const auto* godunovData = layer.var<DynamicRupture::GodunovData>(Cfg());
  const auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
  const auto* drEnergyOutput = layer.var<DynamicRupture::DREnergyOutputVar>(Cfg());
  const auto* waveSpeedsPlus = layer.var<DynamicRupture::WaveSpeedsPlus>(Cfg());
  const auto* waveSpeedsMinus = layer.var<DynamicRupture::WaveSpeedsMinus>(Cfg());
  const auto* impedanceMatrices = layer.var<DynamicRupture::ImpedanceMatrices>(Cfg());
  const auto* sideLocalDataPlus = layer.var<DynamicRupture::SideLocalDataPlus>(Cfg());
  const auto* sideLocalDataMinus = layer.var<DynamicRupture::SideLocalDataMinus>(Cfg());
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
      const auto staticFrictionalWorkIncrease = computeStaticWork<Cfg>(timeDofsPlus[i],
                                                                       timeDofsMinus[i],
                                                                       sideLocalDataPlus[i],
                                                                       sideLocalDataMinus[i],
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
            return init::quadweights<Cfg>::Values[point] * godunovData[i].surfaceJacobians[point];
          } else {
            return init::quadweights<Cfg>::Values[point];
          }
        };
        double potencyIncrease = 0.0;
        double momentIncrease = 0.0;

        if constexpr (MaterialT::Type == model::MaterialType::Anisotropic) {
          // The modulus turning potency into moment is d^T Gamma d with the fault-local
          // Christoffel matrix Gamma and the unit slip direction d, i.e. the contraction of the
          // moment tensor C_ijkl (n_k d_l + n_l d_k) / 2 with the source geometry. Both the
          // orientation of the fault and the rake enter, so the modulus varies from point to
          // point and cannot be pulled out of the quadrature sum.

          static_assert(MaterialT::Type != model::MaterialType::Anisotropic ||
                        (tensor::Zplus<Cfg>::size() == 9 && tensor::Zminus<Cfg>::size() == 9));

          const auto admittance = [](const real* data) {
            return Eigen::Map<const Eigen::Matrix<real, 3, 3>>(data).template cast<double>();
          };
          using AnisotropicImpedance = model::ImpedanceCompute<model::AnisotropicMaterial>;

          const auto* slip =
              reinterpret_cast<const real(*)[seissol::dr::misc::NumPaddedPoints<Cfg>]>(
                  drEnergyOutput[i].slip);

          for (std::size_t k = 0; k < seissol::dr::misc::NumBoundaryGaussPoints<Cfg>; ++k) {
            const auto index = k * SimCount + sim;

            // the admittance and the density are read at this point of the face, since a material
            // varying along the fault gives a different Christoffel matrix there
            const auto gammaPlus = AnisotropicImpedance::christoffelFromAdmittance(
                admittance(impedanceMatrices[i].impedance.at(index)),
                waveSpeedsPlus[i].density(index));
            const auto gammaMinus = AnisotropicImpedance::christoffelFromAdmittance(
                admittance(impedanceMatrices[i].impedanceNeig.at(index)),
                waveSpeedsMinus[i].density(index));

            // the rake is taken from the net slip; it is the instantaneous one only as long as
            // the slip direction does not turn during rupture
            const double slipStrike = slip[1][index];
            const double slipDip = slip[2][index];
            const double magnitude = std::sqrt(slipStrike * slipStrike + slipDip * slipDip);
            const double d1 = magnitude > 0 ? slipStrike / magnitude : 1.0;
            const double d2 = magnitude > 0 ? slipDip / magnitude : 0.0;

            const auto project = [d1, d2](const Eigen::Matrix3d& gamma) {
              return gamma(1, 1) * d1 * d1 + (gamma(1, 2) + gamma(2, 1)) * d1 * d2 +
                     gamma(2, 2) * d2 * d2;
            };
            const double muPlus = project(gammaPlus);
            const double muMinus = project(gammaMinus);

            const double slipIncrease = drEnergyOutput[i].accumulatedSlip[index] * pointWeight(k);
            potencyIncrease += slipIncrease;
            momentIncrease += slipIncrease * 2.0 * muPlus * muMinus / (muPlus + muMinus);
          }
          potencyIncrease *= areaWeight;
          momentIncrease *= areaWeight;
        } else {
          // rho * cs^2 is the shear modulus of the frame for every material with an isotropic
          // one, poroelasticity included -- there the fluid carries no shear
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
                             GlobalDataStore& globalData,
                             FaultStop stop)
    : faults_(faults), globalData_(globalData), stop_(stop),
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

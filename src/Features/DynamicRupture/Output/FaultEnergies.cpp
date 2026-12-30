// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "FaultEnergies.h"

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/PreProcessorMacros.h"
#include "Core/Common/Real.h"
#include "Core/Common/Unit.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/HostData.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Numerical/ExactSum.h"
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
#include "WavePropagation/Physics/anisotropic/Impedance.h"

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
constexpr std::string_view TotalOpeningWork = "total_opening_work";
constexpr std::string_view StaticOpeningWork = "static_opening_work";
constexpr std::string_view GapVolume = "gap_volume";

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

/// those of faults that may open, besides
constexpr std::array OpeningEnergyDescriptors{
    model::EnergyDescriptor{.name = TotalOpeningWork,
                            .unit = model::EnergyUnit::Energy,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {},
                            .everyOutput = true},
    model::EnergyDescriptor{.name = StaticOpeningWork,
                            .unit = model::EnergyUnit::Energy,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {},
                            .everyOutput = true},
    model::EnergyDescriptor{.name = GapVolume,
                            .unit = model::EnergyUnit::Scalar,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {},
                            .everyOutput = true},
};
static_assert(model::detail::descriptorsWellFormed(OpeningEnergyDescriptors),
              "energy descriptors must be named, unique, and grouped consistently");

/// Half the work of the change of the traction on the slip `slip` of a face, per simulation.
template <typename Cfg>
struct StaticWork {
  /// that of all components, or of those along the fault if it may open
  std::array<double, Cfg::NumSimulations> frictional{};
  /// that of the component along the normal, if the fault may open
  std::array<double, Cfg::NumSimulations> opening{};
};

template <typename Cfg>
StaticWork<Cfg>
    computeStaticWork(const Real<Cfg>* degreesOfFreedomPlus,
                      const Real<Cfg>* degreesOfFreedomMinus,
                      const DRFaceInformation& faceInfo,
                      const DRGodunovData<Cfg>& godunovData,
                      const Real<Cfg> slip[seissol::tensor::slipInterpolated<Cfg>::size()],
                      bool mayOpen,
                      const GlobalData<Cfg>& global) {
  using real = Real<Cfg>;

  dynamicRupture::kernel::evaluateAndRotateQAtInterpolationPoints<Cfg> krnl;
  krnl.bindGlobals(global);

  alignas(PagesizeStack) real qInterpolatedPlus[tensor::QInterpolatedPlus<Cfg>::size()];
  alignas(PagesizeStack) real qInterpolatedMinus[tensor::QInterpolatedMinus<Cfg>::size()];
  alignas(Alignment) double tractionInterpolated[tensor::tractionInterpolated<Cfg>::size()];
  alignas(Alignment) real qPlus[tensor::Q<Cfg>::size()];
  alignas(Alignment) real qMinus[tensor::Q<Cfg>::size()];

  // needed to counter potential mis-alignment
  std::memcpy(qPlus, degreesOfFreedomPlus, sizeof(qPlus));
  std::memcpy(qMinus, degreesOfFreedomMinus, sizeof(qMinus));

  krnl.QInterpolated = qInterpolatedPlus;
  krnl.Q = qPlus;
  krnl.TinvT = godunovData.dataTinvT;
  krnl._prefetch.QInterpolated = qInterpolatedPlus;
  krnl.execute(faceInfo.plusSide, 0);

  krnl.QInterpolated = qInterpolatedMinus;
  krnl.Q = qMinus;
  krnl.TinvT = godunovData.dataTinvT;
  krnl._prefetch.QInterpolated = qInterpolatedMinus;
  krnl.execute(faceInfo.minusSide, faceInfo.faceRelation);

  constexpr auto Variant = configIdOf<Cfg>();
  runtime::dynamicRupture::kernel::computeTractionInterpolated trKrnl;
  trKrnl.tractionPlusMatrix =
      runtime::init::tractionPlusMatrix::view(Variant, godunovData.tractionPlusMatrix);
  trKrnl.tractionMinusMatrix =
      runtime::init::tractionMinusMatrix::view(Variant, godunovData.tractionMinusMatrix);
  trKrnl.QInterpolatedPlus = runtime::init::QInterpolatedPlus::view(Variant, qInterpolatedPlus);
  trKrnl.QInterpolatedMinus = runtime::init::QInterpolatedMinus::view(Variant, qInterpolatedMinus);
  trKrnl.tractionInterpolated =
      runtime::init::tractionInterpolated::view(Variant, tractionInterpolated);
  trKrnl.execute(Variant);

  // the work on `ofSlip`, which has the components of the slip
  const auto workOn = [&](const real* ofSlip) {
    alignas(Alignment) double staticFrictionalWork[tensor::staticFrictionalWork<Cfg>::size()]{};

    runtime::dynamicRupture::kernel::accumulateStaticFrictionalWork feKrnl;
    feKrnl.slipInterpolated = runtime::init::slipInterpolated::view(Variant, ofSlip);
    feKrnl.tractionInterpolated =
        runtime::init::tractionInterpolated::view(Variant, tractionInterpolated);
    feKrnl.staticFrictionalWork =
        runtime::init::staticFrictionalWork::view(Variant, staticFrictionalWork);
    feKrnl.minusSurfaceArea = -0.5 * godunovData.doubledSurfaceArea;
    feKrnl.execute(Variant);

    std::array<double, Cfg::NumSimulations> work{};
    std::copy_n(staticFrictionalWork, Cfg::NumSimulations, work.begin());
    return work;
  };

  if (!mayOpen) {
    return {.frictional = workOn(slip), .opening = {}};
  }
  // the first of the three components is the opening
  constexpr std::size_t Size = seissol::tensor::slipInterpolated<Cfg>::size();
  constexpr std::size_t NumPaddedPoints = misc::NumPaddedPoints<Cfg>;
  static_assert(Size == 3 * NumPaddedPoints);
  alignas(Alignment) real along[Size]{};
  alignas(Alignment) real normal[Size]{};
  std::copy_n(slip, NumPaddedPoints, normal);
  std::copy_n(slip + NumPaddedPoints, Size - NumPaddedPoints, along + NumPaddedPoints);
  return {.frictional = workOn(along), .opening = workOn(normal)};
}

/// Adds the work of the opening of the faces of `layer`, which compute in the configuration `Cfg`,
/// and the volume of their gaps, for the `simulationCount` simulations of the run; the static work
/// is that of computeStaticWork, `staticWork`.
template <typename Cfg>
void addOpeningEnergies(const DynamicRupture::Layer& layer,
                        const numerical::ThreadSums& staticWork,
                        std::size_t simulationCount,
                        writer::EnergiesStorage& energies) {
  constexpr auto SimCount = Cfg::NumSimulations;
  const auto allCount = (simulationCount + SimCount - 1) / SimCount * SimCount;

  numerical::ThreadSums totalWork(allCount);
  numerical::ThreadSums volume(allCount);

  const auto* godunovData = layer.var<DynamicRupture::GodunovData>(Cfg());
  const auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
  const auto* openingEnergy = layer.var<DynamicRupture::OpeningEnergy>(Cfg());
  const auto* gap = layer.var<DynamicRupture::Gap>(Cfg());
  const auto layerSize = layer.size();

#if !NVHPC_AVOID_OMP
#pragma omp parallel for shared(totalWork, volume)
#endif
  for (std::size_t i = 0; i < layerSize; ++i) {
    if (faceInformation[i].plusSideOnThisRank) {
      const auto offset = faceInformation[i].copy * SimCount;
      for (std::size_t sim = 0; sim < SimCount; ++sim) {
        double work = 0;
        double meanGap = 0;
        for (std::size_t k = 0; k < misc::NumBoundaryGaussPoints<Cfg>; ++k) {
          work += openingEnergy[i][k * SimCount + sim];
          meanGap += gap[i][k * SimCount + sim] * init::quadweightsF64<Cfg>::Values[k];
        }
        totalWork.own()[offset + sim] += work;
        volume.own()[offset + sim] += meanGap * godunovData[i].doubledSurfaceArea;
      }
    }
  }

  for (std::size_t sim = 0; sim < simulationCount; ++sim) {
    energies.add(TotalOpeningWork, sim, totalWork.total(sim));
    energies.add(StaticOpeningWork, sim, staticWork.total(sim));
    energies.add(GapVolume, sim, volume.total(sim));
  }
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

  const bool mayOpen = layer.has<DynamicRupture::Gap>();

  numerical::ThreadSums totalFrictionalWork(allCount);
  numerical::ThreadSums staticFrictionalWork(allCount);
  numerical::ThreadSums staticOpeningWork(allCount);
  numerical::ThreadSums seismicMoment(allCount);
  numerical::ThreadSums potency(allCount);

  // the unknowns of the cells at the output time, when the slip is taken as well (those of cells on
  // other ranks come from dofSync)
  real* const* timeDofsPlus = layer.var<DynamicRupture::TimeDofsPlus>(Cfg());
  real* const* timeDofsMinus = layer.var<DynamicRupture::TimeDofsMinus>(Cfg());

  const auto* godunovData = layer.var<DynamicRupture::GodunovData>(Cfg());
  const auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
  const auto* drEnergyOutput = layer.var<DynamicRupture::DREnergyOutputVar>(Cfg());
  const auto* waveSpeedsPlus = layer.var<DynamicRupture::WaveSpeedsPlus>();
  const auto* waveSpeedsMinus = layer.var<DynamicRupture::WaveSpeedsMinus>();
  const auto* impedanceMatrices = layer.var<DynamicRupture::ImpedanceMatrices>(Cfg());
  const auto layerSize = layer.size();

#if !NVHPC_AVOID_OMP
#pragma omp parallel for shared(                                                                   \
        totalFrictionalWork, staticFrictionalWork, staticOpeningWork, seismicMoment, potency)
#endif
  for (std::size_t i = 0; i < layerSize; ++i) {
    if (faceInformation[i].plusSideOnThisRank) {
      const auto staticWork = computeStaticWork<Cfg>(timeDofsPlus[i],
                                                     timeDofsMinus[i],
                                                     faceInformation[i],
                                                     godunovData[i],
                                                     drEnergyOutput[i].slip,
                                                     mayOpen,
                                                     global);

      const auto offset = faceInformation[i].copy * SimCount;

      for (size_t sim = 0; sim < SimCount; sim++) {
        double totalFrictionalWorkIncrease = 0.0;
        for (std::size_t j = 0; j < seissol::dr::misc::NumBoundaryGaussPoints<Cfg>; ++j) {
          totalFrictionalWorkIncrease += drEnergyOutput[i].frictionalEnergy[j * SimCount + sim];
        }

        const double areaWeight = godunovData[i].doubledSurfaceArea;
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
          const auto gammaPlus = AnisotropicImpedance::christoffelFromAdmittance(
              admittance(impedanceMatrices[i].impedance), waveSpeedsPlus[i].density);
          const auto gammaMinus = AnisotropicImpedance::christoffelFromAdmittance(
              admittance(impedanceMatrices[i].impedanceNeig), waveSpeedsMinus[i].density);

          const auto* slip =
              reinterpret_cast<const real(*)[seissol::dr::misc::NumPaddedPoints<Cfg>]>(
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

            const auto project = [d1, d2](const Eigen::Matrix3d& gamma) {
              return gamma(1, 1) * d1 * d1 + (gamma(1, 2) + gamma(2, 1)) * d1 * d2 +
                     gamma(2, 2) * d2 * d2;
            };
            const double muPlus = project(gammaPlus);
            const double muMinus = project(gammaMinus);

            const double slipIncrease =
                drEnergyOutput[i].accumulatedSlip[index] * init::quadweightsF64<Cfg>::Values[k];
            potencyIncrease += slipIncrease;
            momentIncrease += slipIncrease * 2.0 * muPlus * muMinus / (muPlus + muMinus);
          }
          potencyIncrease *= areaWeight;
          momentIncrease *= areaWeight;
        } else {
          // rho * cs^2 is the shear modulus of the frame for every material with an isotropic
          // one, poroelasticity included -- there the fluid carries no shear
          const double muPlus = waveSpeedsPlus[i].density * waveSpeedsPlus[i].sWaveVelocity *
                                waveSpeedsPlus[i].sWaveVelocity;
          const double muMinus = waveSpeedsMinus[i].density * waveSpeedsMinus[i].sWaveVelocity *
                                 waveSpeedsMinus[i].sWaveVelocity;
          const double mu = 2.0 * muPlus * muMinus / (muPlus + muMinus);
          for (std::size_t k = 0; k < seissol::dr::misc::NumBoundaryGaussPoints<Cfg>; ++k) {
            potencyIncrease += drEnergyOutput[i].accumulatedSlip[k * SimCount + sim] *
                               init::quadweightsF64<Cfg>::Values[k];
          }
          potencyIncrease *= areaWeight;
          momentIncrease = potencyIncrease * mu;
        }

        totalFrictionalWork.own()[offset + sim] += totalFrictionalWorkIncrease;
        staticFrictionalWork.own()[offset + sim] += staticWork.frictional[sim];
        staticOpeningWork.own()[offset + sim] += staticWork.opening[sim];
        potency.own()[offset + sim] += potencyIncrease;
        seismicMoment.own()[offset + sim] += momentIncrease;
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
    energies.add(TotalFrictionalWork, sim, totalFrictionalWork.total(sim));
    energies.add(StaticFrictionalWork, sim, staticFrictionalWork.total(sim));
    energies.add(SeismicMoment, sim, seismicMoment.total(sim));
    energies.add(Potency, sim, potency.total(sim));
  }
  if (mayOpen) {
    addOpeningEnergies<Cfg>(layer, staticOpeningWork, simulationCount, energies);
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
  if (faults_.has<DynamicRupture::Gap>()) {
    for (const auto& descriptor : OpeningEnergyDescriptors) {
      energies.addEnergy(descriptor);
    }
  }
}

void FaultEnergies::addHostData(seissol::initializer::HostData& hostData) {
  hostData.add<DynamicRupture::DREnergyOutputVar>(faults_);
  if (faults_.has<DynamicRupture::Gap>()) {
    hostData.add<DynamicRupture::OpeningEnergy>(faults_);
    hostData.add<DynamicRupture::Gap>(faults_);
  }
}

void FaultEnergies::computeEnergies(writer::EnergiesStorage& energies, bool /*volume*/) {
  std::ranges::fill(minTimeSinceSlipRateBelowThreshold_, std::numeric_limits<double>::max());

  for (const auto& layer : faults_.leaves()) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      addFaultEnergies<Cfg>(layer,
                            globalData_.onHost<Cfg>(),
                            simulationCount_,
                            energies,
                            minTimeSinceSlipRateBelowThreshold_);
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

  if (faults_.has<DynamicRupture::Gap>()) {
    const auto openingWork = energies.energy(TotalOpeningWork, sim);
    logInfo() << std::setprecision(printing.precision) << printing.prefix.c_str()
              << "Work of the opening of the faults:" << printValue(openingWork, UnitEnergy).c_str()
              << ", volume of the gaps:" << energies.energy(GapVolume, sim) << "m^3";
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

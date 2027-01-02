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
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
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

/// What the unknowns of the cell on one side of a face lack of its stress: the further fields that
/// it may have there (see LTSWeakSymmetry), with their amplitudes and the matrix for their
/// tractions; both null for a cell without them.
template <typename Cfg>
struct FurtherFields {
  const Real<Cfg>* amplitudes{nullptr};
  const Real<Cfg>* tractionOfFields{nullptr};
};

/// Adds the tractions of the further fields of a cell to the unknowns `atPoints` at the points of
/// the side `side` of the cell with the face relation `relation`.
template <typename Cfg>
void addFurtherFields(const FurtherFields<Cfg>& fields,
                      std::size_t side,
                      std::size_t relation,
                      const GlobalData<Cfg>& global,
                      Real<Cfg>* atPoints) {
  if constexpr (LTSWeakSymmetry::Available<Cfg>) {
    if (fields.amplitudes != nullptr) {
      weakSymmetry::kernel::addTractionAbove<Cfg> krnl;
      krnl.bindGlobals(global);
      krnl.amplitude = fields.amplitudes;
      krnl.tractionOfFields = fields.tractionOfFields;
      krnl.atPoints = atPoints;
      krnl.execute(side, relation);
    }
  }
}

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

template <typename Cfg>
std::array<double, Cfg::NumSimulations>
    computeStaticWork(const Real<Cfg>* degreesOfFreedomPlus,
                      const Real<Cfg>* degreesOfFreedomMinus,
                      const FurtherFields<Cfg>& fieldsPlus,
                      const FurtherFields<Cfg>& fieldsMinus,
                      const DRFaceInformation& faceInfo,
                      const DRGodunovData<Cfg>& godunovData,
                      const Real<Cfg> slip[seissol::tensor::slipInterpolated<Cfg>::size()],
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

  addFurtherFields(fieldsPlus, faceInfo.plusSide, 0, global, qInterpolatedPlus);
  addFurtherFields(
      fieldsMinus, faceInfo.minusSide, faceInfo.faceRelation, global, qInterpolatedMinus);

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

  alignas(Alignment) double staticFrictionalWork[tensor::staticFrictionalWork<Cfg>::size()]{};

  runtime::dynamicRupture::kernel::accumulateStaticFrictionalWork feKrnl;
  feKrnl.slipInterpolated = runtime::init::slipInterpolated::view(Variant, slip);
  feKrnl.tractionInterpolated =
      runtime::init::tractionInterpolated::view(Variant, tractionInterpolated);
  feKrnl.staticFrictionalWork =
      runtime::init::staticFrictionalWork::view(Variant, staticFrictionalWork);
  feKrnl.minusSurfaceArea = -0.5 * godunovData.doubledSurfaceArea;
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

  numerical::ThreadSums totalFrictionalWork(allCount);
  numerical::ThreadSums staticFrictionalWork(allCount);
  numerical::ThreadSums seismicMoment(allCount);
  numerical::ThreadSums potency(allCount);

  // the unknowns of the cells at the output time, when the slip is taken as well (those of cells on
  // other ranks come from dofSync)
  real* const* timeDofsPlus = layer.var<DynamicRupture::TimeDofsPlus>(Cfg());
  real* const* timeDofsMinus = layer.var<DynamicRupture::TimeDofsMinus>(Cfg());
  // (null in a run without such fields)
  real* const* amplitudesPlus = layer.var<DynamicRupture::AmplitudesPlus>(Cfg());
  real* const* amplitudesMinus = layer.var<DynamicRupture::AmplitudesMinus>(Cfg());
  const auto* tractionOfFieldsPlus = layer.var<DynamicRupture::TractionOfFieldsPlus>(Cfg());
  const auto* tractionOfFieldsMinus = layer.var<DynamicRupture::TractionOfFieldsMinus>(Cfg());

  const auto* godunovData = layer.var<DynamicRupture::GodunovData>(Cfg());
  const auto* faceInformation = layer.var<DynamicRupture::FaceInformation>();
  const auto* drEnergyOutput = layer.var<DynamicRupture::DREnergyOutputVar>(Cfg());
  const auto* waveSpeedsPlus = layer.var<DynamicRupture::WaveSpeedsPlus>();
  const auto* waveSpeedsMinus = layer.var<DynamicRupture::WaveSpeedsMinus>();
  const auto* impedanceMatrices = layer.var<DynamicRupture::ImpedanceMatrices>(Cfg());
  const auto layerSize = layer.size();

#if !NVHPC_AVOID_OMP
#pragma omp parallel for shared(totalFrictionalWork, staticFrictionalWork, seismicMoment, potency)
#endif
  for (std::size_t i = 0; i < layerSize; ++i) {
    if (faceInformation[i].plusSideOnThisRank) {
      FurtherFields<Cfg> fieldsPlus;
      FurtherFields<Cfg> fieldsMinus;
      if (amplitudesPlus != nullptr) {
        fieldsPlus = {.amplitudes = amplitudesPlus[i], .tractionOfFields = tractionOfFieldsPlus[i]};
        fieldsMinus = {.amplitudes = amplitudesMinus[i],
                       .tractionOfFields = tractionOfFieldsMinus[i]};
      }
      const auto staticFrictionalWorkIncrease = computeStaticWork<Cfg>(timeDofsPlus[i],
                                                                       timeDofsMinus[i],
                                                                       fieldsPlus,
                                                                       fieldsMinus,
                                                                       faceInformation[i],
                                                                       godunovData[i],
                                                                       drEnergyOutput[i].slip,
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
        staticFrictionalWork.own()[offset + sim] += staticFrictionalWorkIncrease[sim];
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

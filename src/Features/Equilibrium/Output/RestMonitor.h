// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_OUTPUT_RESTMONITOR_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_OUTPUT_RESTMONITOR_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/HostData.h"
#include "Core/Modules/Module.h"
#include "Features/Equilibrium/PorePressure.h"
#include "WavePropagation/Setup/CellStresses.h"

#include <array>
#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace seissol::equilibrium {

/// How something fades: how far it went in each of the intervals of the same length that it was
/// watched for.
class Fading {
  public:
  /// It went `change` far in the interval after those before.
  void add(double change);

  /// The factor by which it fades from one interval to the next, once that has settled.
  [[nodiscard]] std::optional<double> steadyFactor() const;

  /// Forgets the intervals so far, e.g. since something changed how it fades.
  void restart() { *this = Fading{}; }

  private:
  /// the number of the intervals behind the two factors
  static constexpr std::size_t Needed = 3;

  /// the last intervals, the latest one first
  std::array<double, Needed> changes_{};
  std::size_t intervals_{0};
};

/**
 * Watches the pre-run for the equilibrium come to rest: at synchronization points, it looks at how
 * fast the cells move, as the damping carries what the stress does not carry of the weight, and
 * ends the run once that is no more than the tolerance. If the stress creeps towards its rest, it
 * lowers the damping, by what the creep tells about the slowest oscillation. At the end, it writes
 * the stress of all cells to a file (see initializer::writeCellStresses()); the run fails if the
 * stress is not at rest by then.
 */
class RestMonitor : public Module {
  public:
  /// When the pre-run ends, how its motion fades until then, and where the stress goes.
  struct Settings {
    /// the stress that the rock may lack at the end to carry its weight [Pa]
    double tolerance{0};
    /// the length over which forces add up to a stress in the model [m]
    double reach{0};
    /// the simulated time between two looks at the stress [s]
    double interval{0};
    /// the rate at which the motion fades at the start [1/s]
    double damping{0};
    /// sets this rate; empty if it has to stay as it is
    std::function<void(double)> setDamping;
    /// ends the run
    std::function<void()> stop;
    /// where the stress goes
    std::string file;
    /// what the pores take of the stress, so that the file gets the one of the rock alone
    PorePressure pressure;
  };

  /// For the pre-run on the cells `cells` of the mesh `mesh`.
  RestMonitor(Settings settings, const LTS::Storage& cells, const geometry::MeshReader& mesh);

  [[nodiscard]] initializer::HostData hostData() const override;
  void simulationStart(std::optional<double> checkpointTime) override;
  void syncPoint(double currentTime) override;
  void simulationEnd() override;

  [[nodiscard]] const initializer::RestState& state() const { return state_; }

  private:
  /// Lowers the damping if the stress of the rock, which changed by up to `change` since the last
  /// look, creeps under it; it still carries the stress `carried` [Pa].
  void adaptDamping(double change, double carried);

  /// The stress of the cells of this rank as polynomials.
  [[nodiscard]] initializer::CellStresses stresses() const;

  Settings settings_;
  const LTS::Storage& cells_;
  const geometry::MeshReader& mesh_;

  /// the mean stresses of the cells of the mesh at the last look at them
  std::vector<double> means_;
  Fading fading_;
  double lastTime_{0};
  initializer::RestState state_;
  /// whether the stress seemed to be at rest at the last look
  bool calm_{false};
};

} // namespace seissol::equilibrium

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_OUTPUT_RESTMONITOR_H_

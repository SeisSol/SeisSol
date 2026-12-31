// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_PREFLIGHTSTRESS_H_
#define SEISSOL_SRC_SIMULATION_PREFLIGHTSTRESS_H_

#include "Core/Common/RunConfigs.h"
#include "Core/Data/DataReader.h"
#include "Features/Equilibrium/Setup/StressModel.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "Simulation/PreflightMesh.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace seissol::initializer::stresscheck {

//! @brief A largest value, and where in the model it is.
struct Largest {
  double value{0};
  Eigen::Vector3d place{Eigen::Vector3d::Zero()};

  //! @brief Takes @p candidate , which is at @p where , if it is larger.
  void offer(double candidate, const Eigen::Vector3d& where) {
    if (candidate > value) {
      value = candidate;
      place = where;
    }
  }
};

//! @brief What the check of the initial stress needs to know of the run. The models have to outlive
//! the check.
struct StressCheckSettings {
  //! gives the stress of the rock, as s_xx, s_yy, s_zz, s_xy, s_yz and s_xz, and the pressure p in
  //! its pores as well if they are effective stresses
  data::DataReader* stress{nullptr};
  //! the file with the stress that a pre-run for the equilibrium found (see readCellStresses()), in
  //! place of that model, if there is one
  std::optional<std::string> stressFile{std::nullopt};
  //! gives the parameters of the plasticity, if the run has it
  data::DataReader* plasticity{nullptr};
  //! gives the stress on the faults, if the run has any
  data::DataReader* fault{nullptr};
  parameters::PlasticityParameters plasticityParameters{};
  parameters::RunConfigs runConfigs{};
  double gravitationalAcceleration{0};
  //! the number of the nodes of the mesh
  std::size_t nodes{0};
  //! how many nodes, faces of the surface and faces of the faults the check looks at, at most
  std::size_t sample{8192};
};

/**
 * @brief How the initial stress of the rock fits its weight, the surface, its strength and the
 * faults; a tension is positive.
 */
struct StressFindings {
  //! the nodes of the mesh that the check looked at, and the cells of the rock around them
  std::size_t nodes{0};
  std::size_t cells{0};

  //! whether the pressure in the pores counts, which effective stresses leave out
  bool withPressure{false};

  //! the share of the weight at all of these nodes together that the stress carries
  double carried{0};
  //! the force that is missing at a node for a balance, as a share of the weight at it: half of the
  //! nodes lack this at most
  double missingMedian{0};
  //! 99 % of them lack this at most
  double missing99{0};
  Largest missing;

  //! the traction at the surface, which nothing holds there [Pa]
  std::size_t surfaceFaces{0};
  Largest surface;

  //! the cells with plasticity among those above, those of them that yield at the start, and how
  //! far the stress is beyond the strength (sqrt(J2) - c cos(phi) + sigma_m sin(phi)) [Pa]
  std::size_t plasticCells{0};
  std::size_t yieldingCells{0};
  Largest beyondStrength;

  //! how far the traction on a fault is from the one of the rock on both sides of it [Pa]
  std::size_t faultFaces{0};
  Largest fault;

  //! the largest component of the stress of the rock that the check met, to tell rounding by [Pa]
  double scale{0};
};

/**
 * @brief Of the things offered to it, it keeps those with the smallest hashes, at most `limit`:
 * an even choice among them, whatever their order and number, which need not be known.
 */
template <typename T>
class Sample {
  public:
  explicit Sample(std::size_t limit) : limit_(limit) {}

  //! @brief The entry of the thing with the hash @p hash , a new one if there is none yet; nullptr
  //! if it is not among the smallest ones.
  T* find(std::uint64_t hash) {
    if (entries_.size() >= limit_ && (limit_ == 0 || hash > std::prev(entries_.end())->first)) {
      return nullptr;
    }
    auto& entry = entries_[hash];
    if (entries_.size() > limit_) {
      entries_.erase(std::prev(entries_.end()));
    }
    return &entry;
  }

  [[nodiscard]] const std::map<std::uint64_t, T>& entries() const { return entries_; }

  private:
  std::size_t limit_;
  std::map<std::uint64_t, T> entries_;
};

/**
 * @brief Compares the initial stress of the rock with its weight, with the surface, with its
 * strength and with the faults, as it visits the cells of the mesh (see
 * meshscan::MeshScanSettings).
 *
 * The stress and the weight are in balance if div(sigma) + rho g = 0 in the rock. The check asks
 * for it in the weak form, with the functions N that are linear in each cell and one at one node of
 * the mesh: the force missing at the node is
 *
 *   R = - int sigma grad(N) dV + int rho g N dV + int_boundary sigma n N dA,
 *
 * which also sees a jump of the traction between two cells, and needs no derivative of the stress.
 * It takes the traction at the boundary as the stress gives it; the one at the surface, which
 * should vanish, is a finding of its own. Effective stresses (with a pore pressure p) count as
 * sigma - p.
 *
 * On a large mesh, the check looks at some of the nodes only, and at all cells around these; at a
 * node next to a fluid it does not look at all, as the model gives no stress there.
 */
class StressCheck {
  public:
  explicit StressCheck(StressCheckSettings settings);

  /**
   * @brief Looks at the cells of @p chunk , each with the density of its medium as a whole in
   * @p densities . Chunks come one after the other.
   */
  void visit(const meshscan::CellChunk& chunk, const std::vector<double>& densities);

  //! @brief What it found in all chunks.
  [[nodiscard]] StressFindings findings() const;

  private:
  //! what the cells around a node add up to at it
  struct NodeSum {
    Eigen::Vector3d place{Eigen::Vector3d::Zero()};
    Eigen::Vector3d force{Eigen::Vector3d::Zero()};
    double weight{0};
    //! whether all cells around it are rock
    bool complete{true};
  };
  //! a cell of the mesh, by its index in the mesh file
  struct CellPlace {
    std::size_t id{0};
    Eigen::Vector3d center{Eigen::Vector3d::Zero()};
  };
  //! a face, seen from outside of one of its cells
  struct FaceCorners {
    std::array<Eigen::Vector3d, 3> corners{};
    int group{0};
    CellPlace cell;
  };
  //! a face of a fault: from outside of the cell on its plus side, and the cells on both sides
  struct FaultSides {
    std::optional<FaceCorners> plus;
    std::optional<FaceCorners> minus;
    std::uint32_t tag{0};
  };

  //! whether the check looks at a node
  [[nodiscard]] bool isChosen(std::uint64_t node) const;
  //! whether the cells of a mesh group have the stresses of a solid
  [[nodiscard]] bool isRock(int group) const;
  //! offers the faces of the cell `cell` of the chunk at the surface and at faults to the samples
  void offerFaces(const meshscan::CellChunk& chunk, std::size_t cell);
  //! adds the forces in the cells `cells` of the chunk to the nodes
  void addForces(const meshscan::CellChunk& chunk,
                 const std::vector<std::size_t>& cells,
                 const std::vector<double>& densities);
  //! looks for the cells among `cells` that yield
  void addYielding(const meshscan::CellChunk& chunk, const std::vector<std::size_t>& cells);
  void checkSurface(StressFindings& findings) const;
  void checkFaults(StressFindings& findings) const;

  //! points in the rock
  class RockPoints;
  //! the cell `cell` of the chunk
  static CellPlace placeOf(const meshscan::CellChunk& chunk, std::size_t cell);
  //! the stress of the rock at the points `points`
  [[nodiscard]] std::vector<equilibrium::PointStress> stressAt(const RockPoints& points) const;

  StressCheckSettings settings_;
  bool withPressure_{false};
  //! the nodes with a hash up to this one are chosen
  std::uint64_t largestHash_{0};
  std::map<std::uint64_t, NodeSum> sums_;
  Sample<FaceCorners> surface_;
  Sample<FaultSides> faults_;
  //! what does not wait for the end
  StressFindings findings_;
};

} // namespace seissol::initializer::stresscheck

#endif // SEISSOL_SRC_SIMULATION_PREFLIGHTSTRESS_H_

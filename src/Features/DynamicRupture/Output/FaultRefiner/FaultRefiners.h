// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTREFINER_FAULTREFINERS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTREFINER_FAULTREFINERS_H_

#include "Features/DynamicRupture/Output/DataTypes.h"
#include "Features/DynamicRupture/Output/FaultOutputParameters.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::dr::output::refiner {
/// Divides fault faces into the triangles that the elementwise output writes, and collects the
/// receivers on all of them: one per point of a triangle and simulation.
class FaultRefiner {
  public:
  /// What refineAndAccumulate() needs of a face besides its corners: how many levels are left to
  /// divide, the cell and side of the face, the order of the output, which gives the points of a
  /// triangle, and the number of simulations. `fault` is a face of the mesh, not owned.
  struct Data {
    int refinementLevel{};
    std::size_t faultFaceIndex{};
    std::int8_t localFaceSideId{};
    std::size_t elementId{};
    const Fault* fault{nullptr};
    std::uint32_t order{0};
    std::size_t simcount{1};
  };
  using PointsPair = std::pair<CoordinateT, CoordinateT>;
  using TrianglePair = std::pair<ExtTriangle, ExtTriangle>;

  [[nodiscard]] virtual int getNumSubTriangles() const = 0;
  /// Divides `face`, given in space and on the reference cell in this order, and adds the receivers
  /// on its parts to those collected so far.
  virtual void refineAndAccumulate(Data data, TrianglePair face) = 0;
  virtual ~FaultRefiner() = default;

  Receivers&& moveAllReceivers() { return std::move(points_); }

  protected:
  Receivers points_;

  static constexpr size_t Global = 0;
  static constexpr size_t Reference = 1;

  std::unordered_map<std::uint32_t, std::vector<std::array<double, 2>>> orderPoints_;

  inline void
      repeatRefinement(Data data, PointsPair& point1, PointsPair& point2, PointsPair& point3);
  inline void addReceiver(Data data, TrianglePair& face);
};

/// Keeps a face as one triangle, whatever the number of levels.
class NoRefiner : public FaultRefiner {
  public:
  [[nodiscard]] int getNumSubTriangles() const final { return 1; }
  void refineAndAccumulate(Data data, TrianglePair face) final;
};

/// Divides a triangle, in every level, into three that share its barycenter as a corner.
class FaultFaceTripleRefiner : public FaultRefiner {
  public:
  [[nodiscard]] int getNumSubTriangles() const final { return 3; }
  void refineAndAccumulate(Data data, TrianglePair face) final;
};

/// Divides a triangle, in every level, into four through the midpoints of its sides.
class FaultFaceQuadRefiner : public FaultRefiner {
  public:
  [[nodiscard]] int getNumSubTriangles() const final { return 4; }
  void refineAndAccumulate(Data data, TrianglePair face) final;
};

std::unique_ptr<FaultRefiner> get(seissol::initializer::parameters::FaultRefinement strategy);
} // namespace seissol::dr::output::refiner

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTREFINER_FAULTREFINERS_H_

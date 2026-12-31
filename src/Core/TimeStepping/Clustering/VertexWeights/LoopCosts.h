// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_VERTEXWEIGHTS_LOOPCOSTS_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_VERTEXWEIGHTS_LOOPCOSTS_H_

#include <array>

namespace seissol::initializer {

/**
 * What a loop over the cells (or faces) of a layer takes: `fixed` seconds, however many there are
 * (on a device, e.g. what it takes to launch the kernels), and `perElement` seconds for each.
 */
struct LoopCost {
  double fixed{0};
  double perElement{0};
};

/**
 * Splits the times of loops into a fixed part and one per element, the same for all of them.
 *
 * It takes the least squares of the relative errors, so that the loops over a few cells, which show
 * the fixed part, count as much as those over many, which show the part per element. The fixed part
 * is not negative, and an element takes at least a tenth of its share of the loops over many: those
 * over a few cells may take longer than these (e.g. as they start more kernels), and say nothing
 * about the cells then.
 */
class LoopCostFit {
  public:
  /// of the loops, x = 1 / time and y = elements / time: the sums of x, y, x x, x y and y y
  using Sums = std::array<double, 5>;

  LoopCostFit() = default;

  /// continues with the sums of another fit; those of several ranks, added up, are the ones of all
  explicit LoopCostFit(const Sums& sums) : sums_(sums) {}

  /// a loop over `elements` cells or faces that takes `time` seconds
  void add(double elements, double time);

  [[nodiscard]] const Sums& sums() const { return sums_; }

  /// Loops of about the same size do not tell the two parts apart: then, `fixed` seconds count as
  /// the fixed part, or all of the time, if that is less.
  [[nodiscard]] LoopCost cost(double fixed = 0) const;

  private:
  Sums sums_{};
};

/**
 * The time that the loops over some cells or faces took (those of a time cluster in a
 * configuration), and how much of it is what the elements cost by themselves.
 */
class LoopTime {
  public:
  /// `loops` loops of `time` seconds each over `elements` cells or faces, for which such loops take
  /// `cost` in general
  void add(double loops, double time, double elements, const LoopCost& cost);

  [[nodiscard]] double total() const { return total_; }

  /**
   * The time without the fixed part of the loops; between zero and total().
   *
   * As far as the elements take longer than the fixed part, their own times count. The fixed part
   * differs from loop to loop, however, by more than a few elements take: these count with what
   * elements cost in general.
   */
  [[nodiscard]] double ofElements() const;

  private:
  double total_{0};
  //! by the general costs: the fixed part of the loops, and what the elements take
  double fixed_{0};
  double expected_{0};
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_VERTEXWEIGHTS_LOOPCOSTS_H_

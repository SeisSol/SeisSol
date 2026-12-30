// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_READER_DATAFIELD_INTERPOLATION_H_
#define SEISSOL_SRC_READER_DATAFIELD_INTERPOLATION_H_

// Separable interpolation on a replicated uniform Cartesian array.
//
// Ported from easi's InterpolationKernel.h / component/Grid.h
// (davschneller/precommit). The weight functions and the locate branches are
// transcribed unchanged: the same .nc file can be read through easi and through
// here in the same run, and the two results are compared against
// GridCrossPathTolerance. Any edit here is an edit to that comparison.
//
// Deliberately free of HDF5 and MPI so the numerics can be unit-tested without
// a file. Everything specific to the backend — where the bytes came from, which
// file dimension maps to which grid axis — is baked into the ArrayView the
// caller hands over.

#include "Grid.h"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace seissol::reader::datafield {

enum class ElementType : std::uint8_t { Float, Double };

/// Whether the axis whose nodes a file puts at `coordinates` is uniform or one of knots; nothing
/// where it is no axis, because the coordinates neither increase nor decrease, or one of them is
/// not finite. A single node is uniform, wherever it is.
///
/// Uniform means equal distances up to the rounding of the file: a thousandth of the mean distance,
/// for coordinates of few digits, and, where every coordinate is a number of binary32, what the
/// rounding to it can have moved them by. The distances are compared as well as the positions. A
/// coordinate of a map in metres can be off by a good part of the distance of two nodes, so that a
/// missing row would pass for rounding, by the positions alone; the distance next to it is twice
/// the others'. This is the rule of ASAGI (from the version on that defines ASAGI_HAS_COORDINATES):
/// an axis is uniform for both or for neither.
[[nodiscard]] std::optional<AxisKind> axisKindOf(const std::vector<double>& coordinates);

/// One-dimensional weights of the scheme at local coordinate s in [0, 1].
/// Writes kernelOf(type).width entries.
void interpolationWeights(Interpolation type, double s, double* weights);

/// Weights that make a width-w stencil act like linear interpolation between
/// slots `slotOfBase` and `slotOfBase + 1`. Used where the full stencil does not
/// fit inside the array, i.e. within (width/2 - 1) cells of either edge. This is
/// what keeps the scheme from extrapolating there; the order drops locally, and
/// that is the intended behaviour, not a fallback to be optimised away.
void linearFallbackWeights(unsigned width, unsigned slotOfBase, double s, double* weights);

/// A replicated, strided array with uniform Cartesian geometry, in GRID axis
/// order (axis 0 = fastest-varying file dimension, see Grid.h).
///
/// The axis permutation lives entirely in `stride` and `num`: a backend whose
/// file order differs from grid order permutes these once at open() time. The
/// sampling loops below never reverse anything, which is the only way to keep
/// the transposition bug from having somewhere to hide.
struct ArrayView {
  const void* data{nullptr};
  ElementType type{ElementType::Float};
  unsigned dimensions{0};
  unsigned components{1};

  double min[MaxGridDimensions]{};
  /// Reciprocal of the axis spacing, formed once as 1.0 / delta — see the
  /// geometry-derivation note in Grid.h. Zero marks an axis of a single node
  /// (num == 1), which every point samples.
  double deltaInv[MaxGridDimensions]{};
  unsigned num[MaxGridDimensions]{};
  /// Element stride along each grid axis.
  std::size_t stride[MaxGridDimensions]{};
  /// Slices of the file along each axis that lie before and after the resident ones: none but on
  /// the time axis of a grid with a window. A written-out lookup checks with them that the window
  /// serves its time (expandLookups()); the sampling here does not read them.
  std::size_t before[MaxGridDimensions]{};
  std::size_t after[MaxGridDimensions]{};
  /// Element stride between consecutive components of one grid point.
  std::size_t componentStride{1};
  /// Of an axis of knots (AxisKind::Knots), its knots, num of them, and the reciprocals of the
  /// num - 1 spacings between them; null for a uniform axis. Only the written-out lookup reads
  /// them.
  const double* knots[MaxGridDimensions]{};
  const double* inverseSpacings[MaxGridDimensions]{};
};

/// Per-batch working memory. Owned by the caller so that a sampling loop does
/// not allocate; grows monotonically and is reused.
class SampleScratch {
  public:
  void reserve(unsigned dimensions, unsigned width, unsigned components, std::size_t count);

  std::vector<double> weights;     // [(axis * width + slot) * count + lane]
  std::vector<std::int64_t> start; // [axis * count + lane]
  std::vector<double> gather;      // [(flat * components + c) * count + lane]
  std::vector<double> work;        // ping-pong partner of `gather`
};

/// Batch sample. One pointer per axis and one per component, each addressing a
/// contiguous run of `count` values: x[axis][lane], out[component][lane].
///
/// Pointer arrays rather than flat blocks (x[axis * count + lane]), because every
/// caller that matters holds these runs SEPARATELY -- the interpreter keeps each
/// coordinate in its own transient slot and wants each result in its own -- so a
/// flat block would force a copy of dimension * count values in and
/// components * count out, per tile, purely to satisfy the signature.
///
/// `out[c] == nullptr` skips component c entirely: it is neither gathered nor
/// reduced. This is not a micro-optimisation. A Kind::Lookup node names ONE
/// component, so without skipping, every lookup would pay the full
/// tensor-product reduction for components nobody reads -- 4^3 weighted adds
/// per point per component for Cubic in 3-D. Gathering all components at a
/// stencil point stays worthwhile in the other direction, which is why the
/// split is here and not one call per component: componentStride is 1, so the
/// random-access address arithmetic is shared, and it is the expensive half.
///
/// ALIASING: out[c] may alias x[d]. The interpreter's slot allocator is free to
/// reuse a coordinate slot that dies at this instruction as the destination.
/// This is safe because every read of x happens in phase 1, before the first
/// write to out -- a constraint on the implementation, not an accident.
/// out[c] pointers must not alias EACH OTHER; that is a caller error.
///
/// Coordinates outside the array volume are clamped onto the boundary; the
/// return value counts how many lanes were clamped on at least one axis, which
/// is what a BoundaryMode::Fail backend turns into a logError. Non-finite
/// coordinates are clamped too rather than being allowed to reach the index
/// cast (see the note on the clamp idiom in Grid.h).
///
/// The float form differs ONLY in the final store. The reduction itself stays
/// f64 in both: the cross-path tolerance in Grid.h is derived against easi's
/// f64 kernel, and reducing in f32 would move the result far outside it.
std::size_t sampleBatch(const ArrayView& view,
                        Interpolation interp,
                        const double* const* x,
                        std::size_t count,
                        double* const* out,
                        SampleScratch& scratch);
std::size_t sampleBatch(const ArrayView& view,
                        Interpolation interp,
                        const double* const* x,
                        std::size_t count,
                        float* const* out,
                        SampleScratch& scratch);

/// Single point. Convenience wrapper; the batch form is the one that vectorises.
std::size_t sample(const ArrayView& view, Interpolation interp, const double* x, double* out);

// ===========================================================================
// Time window placement
// ===========================================================================
//
// A time-dependent grid keeps `count` consecutive slices of its time axis
// resident, starting at file slice `start`. Kept here rather than in the
// backend because it is pure arithmetic on the stencil geometry, and because
// getting it wrong degrades accuracy silently: a mispositioned window still
// produces a number, just one interpolated by the edge fallback instead of the
// requested scheme.

struct TimeWindow {
  std::size_t start{0};
  std::size_t count{0};

  [[nodiscard]] bool operator==(const TimeWindow& o) const {
    return start == o.start && count == o.count;
  }
};

/// Whether `base` — a cell index on the file's time axis — is inside `window` at
/// the FULL accuracy of `kernel`, i.e. without falling back to linear.
///
/// Near either end of the file the fallback is unavoidable and correct, exactly
/// as it is in space; those positions report true so the window does not chase
/// a placement that does not exist.
bool windowServes(const TimeWindow& window,
                  std::int64_t base,
                  StencilKernel kernel,
                  std::size_t numSlices);

/// Where the window has to sit to serve `base`.
///
/// The window is placed so that `base` lands TimeWindowSlack slots after the
/// first slot the scheme can use, putting the remaining width ahead of the
/// query. Simulated time only ever moves forward, so a centred window would
/// throw away half its headroom and reload twice as often. With as many slices
/// to spare at its end, the usable span is `count - width - 2 * TimeWindowSlack`
/// cells, which is where suggestedSyncInterval()'s (W - w - 2s) * dt comes from.
TimeWindow placeTimeWindow(std::int64_t base,
                           StencilKernel kernel,
                           std::size_t resident,
                           std::size_t numSlices);

} // namespace seissol::reader::datafield

#endif // SEISSOL_SRC_READER_DATAFIELD_INTERPOLATION_H_

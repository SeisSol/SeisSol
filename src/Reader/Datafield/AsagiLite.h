// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_READER_DATAFIELD_ASAGILITE_H_
#define SEISSOL_SRC_READER_DATAFIELD_ASAGILITE_H_

#include "Grid.h"
#include "GridFile.h"
#include "Interpolation.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <mpi.h>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace seissol::reader::datafield {

/// An axis of the grid of a file as ASAGI has it: how many nodes, whether they are uniform or knots
/// (axisKindOf(); nothing where the coordinates of the file are those of no axis), and its bounds,
/// from the lowest coordinate to the highest -- none where the axis has a single node, whose value
/// is that of every point. Without a coordinate variable, the nodes count from zero.
struct AsagiAxis {
  std::size_t nodes{1};
  std::optional<AxisKind> kind{AxisKind::Uniform};
  double lower{-std::numeric_limits<double>::infinity()};
  double upper{std::numeric_limits<double>::infinity()};
};

/// The axes of the grid of `variable` in `file`, in grid order (the fastest dimension of the file
/// first, without a component axis), as ASAGI reads them; nothing where the file or the variable
/// cannot be read, and then `problem`, if given, says why.
[[nodiscard]] std::optional<std::vector<AsagiAxis>> asagiAxesOf(const std::string& file,
                                                                const std::string& variable,
                                                                std::string* problem = nullptr);

/// How many values `variable` has in `file`, every component of every node; nothing where the file
/// or the variable cannot be read.
[[nodiscard]] std::optional<std::size_t> asagiValuesOf(const std::string& file,
                                                       const std::string& variable);

/// Replacement for an ASAGI grid that loads a file once into memory and serves
/// local lookups afterwards: a NetCDF-4 or another HDF5 file, or one in the
/// classic format of NetCDF (GridFile.h).
///
/// MPI is a hard requirement; consumers must link against MPI (and typically
/// against parallel HDF5).
///
/// Storage tier is selected automatically at `open()` time. Two environment
/// variables override the decision:
///   - `ASAGI_LITE_USE_SHMEM`
///       unset (default) -> auto: use MPI-3 shared memory iff replicating
///                          the dataset across every rank on the node would
///                          exceed roughly half of physical node memory.
///                          If memory cannot be queried, the hard fallback
///                          threshold `SharedMemThreshold` is used.
///       `=1`/`on`/...   -> force shared memory.
///       `=0`/`off`/...  -> force per-rank malloc.
///   - `ASAGI_LITE_BCAST`
///       unset (default) -> every reader rank reads the file itself.
///       `=1`/`on`/...   -> global rank 0 reads; the result is broadcast.
///                          In shared-memory mode the broadcast targets a
///                          leader-only sub-communicator (one rank per node);
///                          otherwise it targets the full communicator.
///
/// Supported file layouts (HDF5/NetCDF dimension order, slowest first):
///   - Scalar grid: shape `[d_0, ..., d_{N-1}]`, M = 1
///   - Vector grid: shape `[d_0, ..., d_{N-1}, M]`
///   - Compound grid: shape `[d_0, ..., d_{N-1}]` of a compound of M floating-point members of
///     one size, ASAGI's form; the members are the components, in their order
/// The last dimension is that of the components where it has no dimension scale at all. netCDF-4
/// gives every dimension one, a placeholder where the file has no coordinate variable: such a
/// dimension is an axis whose nodes count from zero, as for ASAGI. In the classic format of NetCDF,
/// which has no compounds either, every dimension is an axis.
///
/// COORDINATES: those of an axis increase or decrease in the file; the nodes of an axis whose
/// coordinates decrease are turned round as they are read, so that every axis of the grid
/// increases. Where the distances of the nodes differ (axisKindOf()), the declaration has to say
/// so (AxisKind::Knots), because the lookup of such an axis is another one; open() refuses the file
/// otherwise.
///
/// AXIS ORDER: the file order above is the reverse of the grid axis order this
/// class exposes through Grid (see Grid.h). The reversal happens exactly once,
/// in buildView(), by permuting stride/num/min/deltaInv into `view_`. Nothing on
/// the sampling path reverses anything, so there is no per-call opportunity to
/// get it half right.
///
/// TIME WINDOWING: a time-dependent grid keeps only `residentSlices` slices of
/// its time axis in memory and slides that window forward as the simulation
/// advances. The file stays open for the lifetime of the grid.
///
/// The time axis must be the SLOWEST file dimension — grid axis
/// dimensions() - 1. That is the NetCDF convention (`z(t, y, x)`) and it is what
/// makes a window a single contiguous hyperslab, so sliding it is one read and
/// one memmove rather than a strided gather. A file with time anywhere else is
/// rejected with a message saying so rather than silently read at a fraction of
/// the speed.
///
/// Sliding reuses the overlap: the slices the old and new window share are
/// memmoved down and only the genuinely new ones are read. The alternative, a
/// ring buffer, would avoid the memmove but put modular arithmetic on the time
/// axis into the innermost sampling loop, which is a bad trade for a window of
/// a handful of slices.
class AsagiLiteGrid final : public Grid {
  public:
  /// Up to 3 spatial dimensions plus one component dimension.
  static constexpr std::size_t MaxFileDimensions = 4;
  /// Hard fallback threshold used by the auto-tier logic when node memory
  /// cannot be queried.
  static constexpr std::size_t SharedMemThreshold = 16ULL << 30; // 16 GiB

  enum class Owner : std::uint8_t { None, Malloc, Shmem };

  /// Failure modes of open(). Internal: the Grid interface has no error return,
  /// so makeGrid() turns anything but Success into a logError naming the file.
  enum class Error : std::uint8_t {
    Success = 0,
    IoError,
    BadRank,
    BadElementType,
    AllocationFailed,
    /// coordinates that neither increase nor decrease, or nodes at different distances without a
    /// declaration of knots; knots without a coordinate variable; a time axis that does not
    /// increase uniformly; or declarations of another number of axes than the file has
    BadAxes,
  };

  AsagiLiteGrid() noexcept = default;
  /// Collective on the node communicator in shared-memory mode.
  ~AsagiLiteGrid() noexcept override;

  AsagiLiteGrid(const AsagiLiteGrid&) = delete;
  AsagiLiteGrid& operator=(const AsagiLiteGrid&) = delete;
  AsagiLiteGrid(AsagiLiteGrid&&) = delete;
  AsagiLiteGrid& operator=(AsagiLiteGrid&&) = delete;

  /// Defaults to `MPI_COMM_SELF`. For cross-rank sharing set e.g.
  /// `MPI_COMM_WORLD` before calling `open()`. With `MPI_COMM_NULL`, the
  /// communicator of a process that has not started MPI, the grid uses none.
  void setComm(MPI_Comm comm) noexcept { comm_ = comm; }

  /// Whether only the written-out lookup samples the grid as declared: an interpolation or a
  /// boundary per axis, which sample() and sampleBatch() do not have; they throw then.
  void setLookupsOnly(bool lookupsOnly) noexcept { lookupsOnly_ = lookupsOnly; }

  /// `interp` and `boundary` come from the GridDesc and are fixed for the
  /// lifetime of the grid; sampleBatch() has no way to take them per call and
  /// should not, since the scheme is a property of the model, not of the query.
  /// Opens the file and reads its metadata. A static grid is fully loaded here.
  /// A time-dependent one is not: call resizeWindow() once the window size is
  /// known, which is what GridStore::load() does after applying its budget.
  /// `axes` (grid order) declares which axes are knots, whose coordinates a lookup searches
  /// (ArrayView::knots); none declares every axis uniform.
  Error open(const std::string& filename,
             const std::string& varname = "z",
             Interpolation interp = Interpolation::Linear,
             BoundaryMode boundary = BoundaryMode::Clamp,
             std::optional<int> timeAxis = std::nullopt,
             const std::vector<AxisKind>& axes = {});

  /// Allocates the resident window and loads its initial slices. Collective.
  /// No-op for a static grid, which open() already loaded.
  Error resizeWindow(std::size_t residentSlices);

  /// Slides the window so that `time` falls on the first slot the configured
  /// scheme can use at full accuracy (placeTimeWindow()), which leaves the whole
  /// remaining window for the times until the next update. Collective. Reads the
  /// slices that come in only, and nothing where `time` stayed in its cell.
  Error advanceTo(double time);

  [[nodiscard]] TimeWindow window() const noexcept { return window_; }
  void close() noexcept;
  /// Closes the file and keeps the array: the grid samples on, and its window stays where it is.
  /// For the end of a run, while HDF5 is still there (GridStore::finish()).
  void closeFile() noexcept;
  [[nodiscard]] bool isOpen() const noexcept { return data_ != nullptr; }

  [[nodiscard]] Owner owner() const noexcept { return owner_; }
  [[nodiscard]] ElementType elementType() const noexcept { return elemType_; }

  // ---------- Grid interface ----------

  [[nodiscard]] std::size_t dimensions() const override { return view_.dimensions; }
  [[nodiscard]] std::size_t components() const override { return view_.components; }
  void geometry(GridGeometry& out) const override;
  void sample(const double* x, double* out) const override;
  void sampleBatch(const double* const* x, std::size_t count, double* const* out) const override;
  void sampleBatch(const double* const* x, std::size_t count, float* const* out) const override;

  private:
  /// Shared by both sampleBatch overloads: the BoundaryMode::Fail diagnostic is
  /// about the query, not about the result type.
  void reportClamped(std::size_t clamped, std::size_t count) const;
  /// Whether sample() and sampleBatch() cannot serve the grid: an axis of knots (they interpolate
  /// on uniform axes only), or setLookupsOnly().
  [[nodiscard]] bool lookupsOnly() const noexcept;

  public:
  [[nodiscard]] std::size_t bytesPerTimeSlice() const override { return sliceBytes_; }
  [[nodiscard]] std::size_t timeSlices() const override { return numTimeSlices_; }
  [[nodiscard]] std::vector<GridAxisInfo> axisInfo() const override;
  [[nodiscard]] std::vector<std::string> componentNamesInFile() const override {
    return memberNames_;
  }
  [[nodiscard]] std::optional<std::pair<double, double>> timeWindow() const override;
  [[nodiscard]] const ArrayView* arrayView() const override {
    return data_ != nullptr ? &view_ : nullptr;
  }
  [[nodiscard]] std::uint64_t revision() const override { return revision_; }

  private:
  Error allocateLocal(std::size_t bytes);
  Error allocateShared(std::size_t bytes);
  void freeBuffer() noexcept;
  void resetMetadata() noexcept;
  /// Permutes the file-order metadata into `view_` and strips the component
  /// axis. Called once at the end of open().
  void buildView() noexcept;
  /// Reads `count` file slices starting at `first` into slice slot `destSlot`.
  /// Collective; honours the same reader/broadcast tiering as the initial load.
  [[nodiscard]] Error readSlices(std::size_t first, std::size_t count, std::size_t destSlot);
  /// Element index of the first entry of a resident slice.
  [[nodiscard]] std::size_t sliceOffset(std::size_t slot) const noexcept {
    return slot * sliceElems_;
  }

  // ---------- file-order metadata, slowest dimension first ----------
  std::array<std::size_t, MaxFileDimensions> size_{{1, 1, 1, 1}};
  std::array<std::size_t, MaxFileDimensions> stride_{{0, 0, 0, 0}};
  /// the lowest coordinate
  std::array<double, MaxFileDimensions> offset_{{0.0, 0.0, 0.0, 0.0}};
  /// Reciprocal of the mean spacing between the ends, formed as 1.0 / ((v[n-1] - v[0]) / (n - 1)),
  /// as ASAGI derives it. See the
  /// geometry-derivation note in Grid.h for why it is not (n-1)/(v[n-1]-v[0]).
  std::array<double, MaxFileDimensions> deltaInv_{{1.0, 1.0, 1.0, 1.0}};
  std::array<double, MaxFileDimensions> delta_{{1.0, 1.0, 1.0, 1.0}};
  /// whether the coordinates decrease in the file: readSlices() turns the nodes round
  std::array<bool, MaxFileDimensions> descends_{{false, false, false, false}};
  /// Set when the last file dimension carries no HDF5 dimension scale, which is
  /// how a vector grid is told apart from an N+1-dimensional scalar grid.
  bool hasComponentAxis_ = false;
  /// The members of a compound element, the components then; 0 for floating point elements.
  std::size_t members_ = 0;
  /// their names, in their order
  std::vector<std::string> memberNames_;

  std::size_t ndims_ = 0;
  /// what the file says about its dimensions, in its order
  std::vector<GridAxisInfo> fileAxes_;
  /// the axes declared knots (grid order), and per grid axis of knots its coordinates and the
  /// reciprocals of their spacings, which `view_` points to
  std::vector<AxisKind> axes_;
  bool lookupsOnly_ = false;
  std::array<std::vector<double>, MaxGridDimensions> knots_{};
  std::array<std::vector<double>, MaxGridDimensions> inverseSpacings_{};
  /// Kept open for the lifetime of the grid: a sliding window has to read again.
  std::unique_ptr<GridVariable> variable_;
  /// Resident portion of the time axis. count == numTimeSlices_ for a static
  /// grid or one that fits entirely, in which case advanceTo() never reads.
  TimeWindow window_;
  std::size_t numTimeSlices_ = 1;
  std::size_t sliceElems_ = 0;
  std::size_t sliceBytes_ = 0;
  /// Origin of the time axis in the FILE, as opposed to view_.min[timeAxis],
  /// which tracks the window and therefore moves.
  double timeOrigin_ = 0.0;
  void* data_ = nullptr;
  ElementType elemType_ = ElementType::Float;
  Owner owner_ = Owner::None;

  // ---------- grid-order view of the array, which the samples read ----------
  ArrayView view_;
  /// Counts the changes of view_ and of the array behind it (Grid::revision()).
  std::uint64_t revision_ = 0;
  /// Batch working memory, reused across calls. Mutable because sampleBatch()
  /// is const on the Grid interface and must stay so -- the scratch is not part
  /// of the observable state.
  mutable SampleScratch scratch_;
  Interpolation interp_ = Interpolation::Linear;
  BoundaryMode boundary_ = BoundaryMode::Clamp;
  std::optional<int> timeAxis_;
  std::string path_;

  MPI_Comm comm_ = MPI_COMM_SELF;
  MPI_Win win_ = MPI_WIN_NULL;
  MPI_Comm nodeComm_ = MPI_COMM_NULL;   // ranks sharing one node
  MPI_Comm leaderComm_ = MPI_COMM_NULL; // one rank per node (broadcast)
};

} // namespace seissol::reader::datafield
#endif // SEISSOL_SRC_READER_DATAFIELD_ASAGILITE_H_

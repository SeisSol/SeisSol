// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "AsagiLite.h"

#include "Common/Concat.h"
#include "Grid.h"
#include "GridFile.h"
#include "Interpolation.h"
#include "utils/logger.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <mpi.h>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unistd.h> // sysconf
#include <utility>
#include <vector>

namespace seissol::reader::datafield {
namespace {

// ---------- Environment ----------

/// Tri-state parse: unset -> nullopt, "0"/"off"/... -> false, otherwise true.
std::optional<bool> envBool(const char* name) noexcept {
  // NOLINTNEXTLINE(concurrency-mt-unsafe)
  const char* v = std::getenv(name);
  if ((v == nullptr) || ((*v) == 0)) {
    return std::nullopt;
  }
  const std::string_view s{v};
  if (s == "0" || s == "false" || s == "FALSE" || s == "no" || s == "off") {
    return false;
  }
  return true;
}

bool envOn(const char* name) noexcept { return envBool(name).value_or(false); }

// ---------- Node memory probing ----------

/// Returns ~half of physical node memory as a budget, or 0 if unavailable.
/// On non-Linux systems where `_SC_PHYS_PAGES` is missing this falls back to
/// returning 0, in which case the caller uses `kSharedMemThreshold`.
std::size_t nodeMemoryBudget() noexcept {
#if defined(_SC_PHYS_PAGES) && defined(_SC_PAGESIZE)
  const long pages = sysconf(_SC_PHYS_PAGES);
  const long pageSize = sysconf(_SC_PAGESIZE);
  if (pages > 0 && pageSize > 0) {
    return (static_cast<std::size_t>(pages) * static_cast<std::size_t>(pageSize)) / 2;
  }
#endif
  return 0;
}

/// Auto-tier decision.  Splits `comm` into a node-local sub-communicator and
/// hands it back to the caller via `outNodeComm`; the caller reuses it if
/// shmem is chosen, or frees it otherwise.
bool decideShmem(std::size_t bytes, MPI_Comm comm, MPI_Comm& outNodeComm) noexcept {
  if (comm == MPI_COMM_NULL) {
    // a process alone, which may not even have started MPI, shares with none
    return false;
  }
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &outNodeComm);

  if (const auto override = envBool("ASAGI_LITE_USE_SHMEM"); override.has_value()) {
    return *override;
  }

  int ranksOnNode = 1;
  MPI_Comm_size(outNodeComm, &ranksOnNode);
  const std::size_t replicated = bytes * static_cast<std::size_t>(ranksOnNode);

  if (const std::size_t budget = nodeMemoryBudget(); budget > 0) {
    return replicated > budget;
  }
  // No memory information: fall back to the fixed per-rank threshold.
  return bytes >= AsagiLiteGrid::SharedMemThreshold;
}

// ---------- MPI helpers ----------

/// MPI_Bcast count is `int`; chunk to handle buffers larger than ~2 GiB.
void bcastLarge(void* buf, std::size_t bytes, int root, MPI_Comm comm) noexcept {
  constexpr std::size_t KChunk = std::size_t{1} << 30; // 1 GiB
  auto* p = static_cast<char*>(buf);
  while (bytes > 0) {
    const int n = static_cast<int>(std::min(bytes, KChunk));
    MPI_Bcast(p, n, MPI_BYTE, root, comm);
    p += n;
    bytes -= static_cast<std::size_t>(n);
  }
}

/// The nodes of an axis: `origin` the lowest coordinate, `delta` the mean distance, and whether the
/// file has them from the highest coordinate to the lowest.
struct AxisNodes {
  double origin = 0.0;
  double delta = 1.0;
  bool descends = false;
  /// uniform or knots; nothing for coordinates that are those of no axis
  std::optional<AxisKind> kind = AxisKind::Uniform;
};

/// The nodes of an axis of the `nodes` nodes at `coordinates`, or, without coordinates, at 0, 1 and
/// so on. The mean distance is ASAGI's, with which easi samples the file, and so is the lowest
/// coordinate of a decreasing axis, from the first one by that distance; matching them is the whole
/// point (see the geometry-derivation note in Grid.h). A single node has no distance: every point
/// samples it.
AxisNodes nodesOf(const std::vector<double>& coordinates, std::size_t nodes) {
  AxisNodes axis;
  if (!coordinates.empty()) {
    axis.origin = coordinates.front();
    axis.kind = axisKindOf(coordinates);
  }
  if (nodes < 2) {
    axis.delta = 0.0;
    return axis;
  }
  if (!coordinates.empty()) {
    const auto cells = static_cast<double>(nodes - 1);
    const double scaling = (coordinates.back() - coordinates.front()) / cells;
    axis.descends = scaling < 0.0;
    axis.delta = std::abs(scaling);
    if (axis.descends) {
      axis.origin =
          axis.kind == AxisKind::Knots ? coordinates.back() : coordinates.front() + scaling * cells;
    }
  }
  return axis;
}

/// A dimension of `nodes` nodes whose coordinates decrease in the file, `stride` values apart.
struct Turned {
  std::size_t nodes;
  std::size_t stride;
};

/// Puts the nodes of the dimensions `turned` of the `count` values at `values` in the opposite
/// order.
template <typename T>
void turnRound(T* values, std::size_t count, const std::vector<Turned>& turned) {
  for (const auto& [nodes, stride] : turned) {
    const std::size_t line = nodes * stride;
    for (std::size_t first = 0; first < count; first += line) {
      T* low = values + first;
      T* high = low + line - stride;
      for (; low < high; low += stride, high -= stride) {
        std::swap_ranges(low, low + stride, high);
      }
    }
  }
}

// ---------- Read distribution ----------

struct DistributeReadCtx {
  const GridVariable& variable;
  /// the nodes of the slowest dimension to read: all of them, or a slice of the window. `data` and
  /// `bytes` describe only the region being read, so the broadcast moves the slice and not the
  /// whole buffer.
  std::size_t first;
  std::size_t count;
  void* data;
  std::size_t bytes;
  /// the dimensions to turn round, once the values are read
  const std::vector<Turned>& turned;
  ElementType type;
  AsagiLiteGrid::Owner owner;
  MPI_Comm comm;
  MPI_Comm nodeComm;
  MPI_Comm leaderComm;
};

/// Reads the file on whichever rank is supposed to read and, if the broadcast
/// option is active, propagates the result via MPI_Bcast.
bool distributeRead(const DistributeReadCtx& c) noexcept {
  const bool bcast = c.comm != MPI_COMM_NULL && envOn("ASAGI_LITE_BCAST");

  // Decide who reads and over which communicator the bytes flow.
  MPI_Comm bcastComm = MPI_COMM_NULL;
  bool readsItself = true;

  if (c.owner == AsagiLiteGrid::Owner::Shmem) {
    int nodeRank = 0;
    MPI_Comm_rank(c.nodeComm, &nodeRank);
    if (bcast && c.leaderComm != MPI_COMM_NULL) {
      // Only the global leader (rank 0 in leaderComm) reads; result is
      // broadcast to every other node leader. Within-node ranks see it
      // through the shared-memory buffer.
      bcastComm = c.leaderComm;
      int leaderRank = 0;
      MPI_Comm_rank(bcastComm, &leaderRank);
      readsItself = (leaderRank == 0);
    } else if (bcast) {
      // Non-leader rank under broadcast mode: no read, only sync.
      readsItself = false;
    } else {
      // Default shmem path: each node leader reads its own copy.
      readsItself = (nodeRank == 0);
    }
  } else {
    // Owner::Malloc — every rank has its own buffer.
    if (bcast) {
      bcastComm = c.comm;
      int br = 0;
      MPI_Comm_rank(bcastComm, &br);
      readsItself = (br == 0);
    }
    // else: every rank reads independently into its own buffer.
  }

  int readOk = 1;
  if (readsItself) {
    if (!c.variable.read(c.first, c.count, c.data)) {
      readOk = 0;
    } else if (c.type == ElementType::Float) {
      turnRound(static_cast<float*>(c.data), c.bytes / sizeof(float), c.turned);
    } else {
      turnRound(static_cast<double*>(c.data), c.bytes / sizeof(double), c.turned);
    }
  }

  if (bcastComm != MPI_COMM_NULL) {
    MPI_Bcast(&readOk, 1, MPI_INT, 0, bcastComm);
    if (readOk != 0) {
      bcastLarge(c.data, c.bytes, 0, bcastComm);
    }
  }

  // Within-node sync: makes the populated shmem buffer visible to every
  // rank on the node (and propagates readOk to non-leaders).
  if (c.owner == AsagiLiteGrid::Owner::Shmem) {
    MPI_Bcast(&readOk, 1, MPI_INT, 0, c.nodeComm);
    MPI_Barrier(c.nodeComm);
  }

  return readOk != 0;
}

} // anonymous namespace

std::optional<std::vector<AsagiAxis>>
    asagiAxesOf(const std::string& file, const std::string& variable, std::string* problem) {
  const auto opened = openGridVariable(file, variable, problem);
  if (opened == nullptr) {
    return std::nullopt;
  }
  const auto refuse = [&](const std::string& reason) {
    if (problem != nullptr) {
      *problem = reason;
    }
    return std::nullopt;
  };
  if (opened->isScale()) {
    return refuse("the variable has the name of its first dimension, so that the file gives no "
                  "coordinates for its values");
  }
  const auto& shape = opened->shape();
  if (shape.empty() || shape.size() > AsagiLiteGrid::MaxFileDimensions) {
    return refuse("the variable has " + std::to_string(shape.size()) + " dimensions, not 1 to " +
                  std::to_string(AsagiLiteGrid::MaxFileDimensions));
  }
  std::vector<AsagiAxis> axes;
  for (std::size_t i = 0; i < shape.size(); ++i) {
    const std::size_t nodes = shape[i];
    const auto dimension = opened->dimension(i);
    // the component axis of a vector grid, as open() tells it
    if (!dimension.scaled && i + 1 == shape.size() && shape.size() > 1 &&
        opened->members().empty()) {
      continue;
    }
    const auto found = nodesOf(dimension.coordinates, nodes);
    AsagiAxis axis;
    axis.nodes = nodes;
    axis.kind = found.kind;
    if (nodes > 1) {
      // ASAGI bounds a uniform axis from its first coordinate on, by the mean distance
      const auto& x = dimension.coordinates;
      const auto cells = static_cast<double>(nodes - 1);
      const double first = x.empty() ? 0.0 : x.front();
      const double last = found.kind == AxisKind::Uniform
                              ? first + (found.descends ? -found.delta : found.delta) * cells
                              : x.back();
      axis.lower = std::min(first, last);
      axis.upper = std::max(first, last);
    }
    axes.push_back(axis);
  }
  std::ranges::reverse(axes);
  return axes;
}

std::optional<std::size_t> asagiValuesOf(const std::string& file, const std::string& variable) {
  const auto opened = openGridVariable(file, variable);
  if (opened == nullptr) {
    return std::nullopt;
  }
  std::size_t values = std::max<std::size_t>(opened->members().size(), 1);
  for (const std::size_t nodes : opened->shape()) {
    values *= nodes;
  }
  return values;
}

// ============================ Lifecycle ============================

AsagiLiteGrid::~AsagiLiteGrid() noexcept { close(); }

// Move operations are gone: a Grid is owned through unique_ptr by GridStore and
// never relocated, and a moved-from grid holding a live MPI window is a hazard
// with no upside.

void AsagiLiteGrid::resetMetadata() noexcept {
  ndims_ = 0;
  size_ = {{1, 1, 1, 1}};
  stride_ = {{0, 0, 0, 0}};
  offset_ = {{0.0, 0.0, 0.0, 0.0}};
  deltaInv_ = {{1.0, 1.0, 1.0, 1.0}};
  delta_ = {{1.0, 1.0, 1.0, 1.0}};
  descends_ = {{false, false, false, false}};
  hasComponentAxis_ = false;
  members_ = 0;
  window_ = TimeWindow{};
  numTimeSlices_ = 1;
  sliceElems_ = 0;
  sliceBytes_ = 0;
  timeOrigin_ = 0.0;
  for (auto& knots : knots_) {
    knots.clear();
  }
  for (auto& spacings : inverseSpacings_) {
    spacings.clear();
  }
  view_ = ArrayView{};
  ++revision_;
}

void AsagiLiteGrid::close() noexcept {
  freeBuffer();
  closeFile();
  resetMetadata();
}

void AsagiLiteGrid::closeFile() noexcept { variable_.reset(); }

void AsagiLiteGrid::freeBuffer() noexcept {
  int finalized = 0;
  MPI_Finalized(&finalized);
  switch (owner_) {
  case Owner::Malloc:
    std::free(data_);
    break;
  case Owner::Shmem:
    // All collective on the corresponding communicator; after MPI_Finalize -- a grid of a store
    // that lives until the process ends -- the end of the process frees them.
    if (finalized != 0) {
      win_ = MPI_WIN_NULL;
      leaderComm_ = MPI_COMM_NULL;
      nodeComm_ = MPI_COMM_NULL;
      break;
    }
    if (win_ != MPI_WIN_NULL) {
      MPI_Win_free(&win_);
      win_ = MPI_WIN_NULL;
    }
    if (leaderComm_ != MPI_COMM_NULL) {
      MPI_Comm_free(&leaderComm_);
      leaderComm_ = MPI_COMM_NULL;
    }
    if (nodeComm_ != MPI_COMM_NULL) {
      MPI_Comm_free(&nodeComm_);
      nodeComm_ = MPI_COMM_NULL;
    }
    break;
  case Owner::None:
  default:
    break;
  }
  data_ = nullptr;
  owner_ = Owner::None;
}

// ============================ open() ============================

AsagiLiteGrid::Error AsagiLiteGrid::open(const std::string& filename,
                                         const std::string& varname,
                                         Interpolation interp,
                                         BoundaryMode boundary,
                                         std::optional<int> timeAxis,
                                         const std::vector<AxisKind>& axes) {
  interp_ = interp;
  boundary_ = boundary;
  timeAxis_ = timeAxis;
  path_ = filename;
  close();
  axes_ = axes;

  // The file stays open: a sliding window reads again on every advance.
  std::string reason;
  variable_ = openGridVariable(filename, varname, &reason);
  if (variable_ == nullptr) {
    logWarning() << "AsagiLite:" << filename << ":" << (reason + ".").c_str();
    return Error::IoError;
  }

  // -------- Shape --------
  const auto& shape = variable_->shape();
  if (shape.empty() || shape.size() > MaxFileDimensions) {
    return Error::BadRank;
  }
  ndims_ = shape.size();
  std::ranges::copy(shape, size_.begin());

  // -------- Element type --------
  //
  // Floating point of 32 or 64 bits; or a compound of such members, all of one size -- the form
  // of ASAGI's files (`compound material { float rho; float mu; } data(y, x)`) -- whose members
  // are the components, in their order, read side by side as a trailing component axis would be.
  if (!variable_->elementType().has_value()) {
    return Error::BadElementType;
  }
  elemType_ = *variable_->elementType();
  memberNames_ = variable_->members();
  members_ = memberNames_.size();

  // -------- Strides (row-major), in values: the members of a compound side by side --------
  stride_[ndims_ - 1] = std::max<std::size_t>(members_, 1);
  for (std::size_t i = ndims_ - 1; i > 0; --i) {
    stride_[i - 1] = stride_[i] * size_[i];
  }

  // -------- Axes --------
  //
  // The geometry of an axis from its coordinate variable (nodesOf()), and whether the declaration
  // is that of the file: the lookups are written for the axes it declares, uniform or of knots.
  if (variable_->isScale()) {
    logWarning() << "AsagiLite:" << filename << ":" << varname.c_str()
                 << "has the name of its first dimension, so that the file gives no coordinates "
                    "for its values; rename the variable or the dimension.";
    close();
    return Error::BadAxes;
  }
  std::vector<FileDimension> dimensions;
  fileAxes_.clear();
  for (std::size_t i = 0; i < ndims_; ++i) {
    dimensions.push_back(variable_->dimension(i));
    fileAxes_.push_back(dimensions.back().info);
  }
  // A trailing dimension with no dimension scale is the component axis of a vector grid -- there is
  // no coordinate to interpolate along it. This is the only signal in the file that tells
  // [d_0..d_{N-1}, M] apart from an (N+1)-dimensional scalar grid.
  hasComponentAxis_ = ndims_ > 1 && members_ == 0 && !dimensions.back().scaled;
  const std::size_t nspatial = ndims_ - (hasComponentAxis_ ? 1 : 0);
  if (!axes_.empty() && axes_.size() != nspatial) {
    logWarning() << "AsagiLite:" << filename << ": the declaration has" << axes_.size() << "axes,"
                 << varname.c_str() << "has" << nspatial;
    close();
    return Error::BadAxes;
  }
  std::vector<AxisNodes> found(nspatial);
  for (std::size_t d = 0; d < nspatial; ++d) {
    const std::size_t f = nspatial - 1 - d;
    found[d] = nodesOf(dimensions[f].coordinates, size_[f]);
  }
  for (std::size_t d = 0; d < nspatial; ++d) {
    const std::size_t f = nspatial - 1 - d;
    auto& nodes = dimensions[f].coordinates;
    const auto& axis = found[d];
    const std::string name =
        "axis " + std::to_string(d) +
        (fileAxes_[f].dimension.empty() ? std::string() : " (" + fileAxes_[f].dimension + ")") +
        " of " + varname;
    const auto problem = [&](const std::string& what) {
      logWarning() << "AsagiLite:" << filename << ":" << concat({name, " ", what, "."}).c_str();
      close();
      return Error::BadAxes;
    };
    if (size_[f] == 0) {
      return problem("has no nodes");
    }
    if (dimensions[f].unreadable) {
      logWarning() << "AsagiLite:" << filename << ": the coordinates of" << name.c_str()
                   << "cannot be read as a number per node; its nodes count from zero.";
    }
    if (!axis.kind.has_value()) {
      return problem("has coordinates that neither increase nor decrease");
    }
    const bool isTime = timeAxis_.has_value() && std::cmp_equal(*timeAxis_, d);
    if (isTime && (axis.kind != AxisKind::Uniform || axis.descends)) {
      return problem("is the time axis, whose coordinates have to increase, at equal distances "
                     "(without `time` in the declaration, SeisSol reads the whole file, and any "
                     "axis will do)");
    }
    const bool declared = d < axes_.size() && axes_[d] == AxisKind::Knots;
    if (axis.kind == AxisKind::Knots && !declared) {
      double shortest = std::numeric_limits<double>::infinity();
      double longest = 0.0;
      for (std::size_t k = 1; k < nodes.size(); ++k) {
        shortest = std::min(shortest, std::abs(nodes[k] - nodes[k - 1]));
        longest = std::max(longest, std::abs(nodes[k] - nodes[k - 1]));
      }
      std::string fitting;
      for (const auto& each : found) {
        fitting += (fitting.empty() ? "\"" : ", \"") +
                   std::string(spelling(each.kind.value_or(AxisKind::Uniform))) + '"';
      }
      std::ostringstream what;
      what << "has nodes at different distances, from " << shortest << " to " << longest
           << ", which the declaration has to say: axes = (" << fitting << ")";
      return problem(what.str());
    }
    offset_[f] = axis.origin;
    delta_[f] = axis.delta;
    deltaInv_[f] = axis.delta > 0.0 ? 1.0 / axis.delta : 0.0;
    descends_[f] = axis.descends;
    if (!declared) {
      continue;
    }
    if (isTime) {
      return problem("is declared knots, but it is the time axis, which is uniform");
    }
    if (nodes.empty()) {
      return problem("is declared knots, but the file has no coordinates for it");
    }
    if (nodes.size() > MaxKnotsOfFile) {
      return problem("is declared knots, of which it has " + std::to_string(nodes.size()) +
                     ", more than " + std::to_string(MaxKnotsOfFile));
    }
    if (axis.descends) {
      std::ranges::reverse(nodes);
    }
    inverseSpacings_[d].clear();
    for (std::size_t k = 0; k + 1 < nodes.size(); ++k) {
      if (!(nodes[k] < nodes[k + 1])) {
        // equal distances but for the rounding of the file, which is larger than they are
        return problem("is declared knots, but two of them are equal, " + std::to_string(nodes[k]));
      }
      inverseSpacings_[d].push_back(1.0 / (nodes[k + 1] - nodes[k]));
    }
    // a lookup reads the spacing of its cell, the first of a single knot as well
    if (inverseSpacings_[d].empty()) {
      inverseSpacings_[d].push_back(0.0);
    }
    knots_[d] = std::move(nodes);
  }

  buildView();

  // -------- Time axis --------
  //
  // A window is only a contiguous hyperslab if time is the slowest file
  // dimension. Anything else would turn every slide into a strided gather, so
  // it is rejected rather than silently paid for.
  const std::size_t elemSize = (elemType_ == ElementType::Float) ? 4 : 8;
  std::size_t nelem = std::max<std::size_t>(members_, 1);
  for (std::size_t i = 0; i < ndims_; ++i) {
    nelem *= size_[i];
  }

  if (timeAxis_.has_value()) {
    const int axis = *timeAxis_;
    if (axis < 0 || static_cast<std::size_t>(axis) + 1 != nspatial) {
      logError() << "AsagiLite:" << filename << "declares grid axis" << axis
                 << "as its time axis, but only axis" << (static_cast<long>(nspatial) - 1)
                 << "can be — the time axis must be the slowest dimension in the file"
                 << "(the NetCDF convention, z(t, y, x)) so that a resident window is one"
                 << "contiguous hyperslab.";
      close();
      return Error::BadRank;
    }
    numTimeSlices_ = size_[0];
    sliceElems_ = nelem / size_[0];
    timeOrigin_ = offset_[0];
  } else {
    numTimeSlices_ = 1;
    sliceElems_ = nelem;
    timeOrigin_ = 0.0;
  }
  sliceBytes_ = sliceElems_ * elemSize;

  // A static grid has nothing to size, so load it now and be done.
  if (!timeAxis_.has_value()) {
    return resizeWindow(1);
  }
  return Error::Success;
}

// ============================ Window management ============================

AsagiLiteGrid::Error AsagiLiteGrid::resizeWindow(std::size_t residentSlices) {
  const std::size_t count = std::min(std::max(residentSlices, std::size_t{1}), numTimeSlices_);
  const std::size_t bytes = count * sliceBytes_;

  freeBuffer();
  MPI_Comm probeNodeComm = MPI_COMM_NULL;
  const bool useShmem = decideShmem(bytes, comm_, probeNodeComm);
  if (useShmem) {
    nodeComm_ = probeNodeComm;
    if (const auto e = allocateShared(bytes); e != Error::Success) {
      close();
      return e;
    }
  } else {
    if (probeNodeComm != MPI_COMM_NULL) {
      MPI_Comm_free(&probeNodeComm);
    }
    if (const auto e = allocateLocal(bytes); e != Error::Success) {
      close();
      return e;
    }
  }

  window_ = TimeWindow{.start = 0, .count = count};
  if (const auto e = readSlices(0, count, 0); e != Error::Success) {
    close();
    return e;
  }
  buildView();
  return Error::Success;
}

AsagiLiteGrid::Error AsagiLiteGrid::advanceTo(double time) {
  if (!timeAxis_.has_value() || window_.count >= numTimeSlices_) {
    return Error::Success; // fully resident: nothing can expire
  }
  const auto axis = static_cast<unsigned>(*timeAxis_);
  const double deltaInv = deltaInv_[0];
  const double raw = (time - timeOrigin_) * deltaInv;
  std::int64_t base = 0;
  if (raw > 0.0) {
    base = static_cast<std::int64_t>(std::floor(raw));
    const auto maxBase = static_cast<std::int64_t>(numTimeSlices_) - 2;
    if (base > maxBase) {
      base = maxBase > 0 ? maxBase : 0;
    }
  }

  // Placed anew whenever `time` moved on by a cell, not only where the window no longer serves
  // `time` itself: the window has to serve every time until the next update, which comes up to
  // GridStore::suggestedSyncInterval() later, (W - w - 2s) cells -- exactly the span ahead of a
  // window placed so (placeTimeWindow()), with s = TimeWindowSlack slices to spare on either side.
  // A window kept while it still serves `time` may serve only a cell more, and the samples after
  // it would be clamped onto its last slice.
  const StencilKernel kernel = kernelOf(interp_);
  const TimeWindow target = placeTimeWindow(base, kernel, window_.count, numTimeSlices_);
  if (target == window_) {
    return Error::Success;
  }

  // Reuse the overlap. Only the buffer owner may touch it: with shared memory
  // that is the node leader, and the barriers keep the other ranks out of a
  // buffer that is mid-move.
  const std::int64_t shift =
      static_cast<std::int64_t>(target.start) - static_cast<std::int64_t>(window_.start);
  const auto count = static_cast<std::int64_t>(window_.count);
  const std::int64_t overlap = (std::abs(shift) < count) ? count - std::abs(shift) : 0;

  bool owns = true;
  if (owner_ == Owner::Shmem) {
    int nodeRank = 0;
    MPI_Comm_rank(nodeComm_, &nodeRank);
    owns = (nodeRank == 0);
    MPI_Barrier(nodeComm_);
  }
  if (overlap > 0 && owns) {
    auto* bytes = static_cast<char*>(data_);
    const std::size_t src = (shift > 0) ? sliceOffset(static_cast<std::size_t>(shift)) : 0;
    const std::size_t dst = (shift > 0) ? 0 : sliceOffset(static_cast<std::size_t>(-shift));
    const std::size_t elemSize = (elemType_ == ElementType::Float) ? 4 : 8;
    std::memmove(bytes + dst * elemSize,
                 bytes + src * elemSize,
                 static_cast<std::size_t>(overlap) * sliceBytes_);
  }
  if (owner_ == Owner::Shmem) {
    MPI_Barrier(nodeComm_);
  }

  window_ = target;
  Error err = Error::Success;
  if (overlap == 0) {
    err = readSlices(target.start, target.count, 0);
  } else if (shift > 0) {
    err = readSlices(target.start + static_cast<std::size_t>(overlap),
                     static_cast<std::size_t>(shift),
                     static_cast<std::size_t>(overlap));
  } else {
    err = readSlices(target.start, static_cast<std::size_t>(-shift), 0);
  }
  if (err != Error::Success) {
    return err;
  }
  // view_.min on the time axis tracks the window, not the file.
  view_.min[axis] = timeOrigin_ + static_cast<double>(target.start) * delta_[0];
  view_.before[axis] = target.start;
  view_.after[axis] = numTimeSlices_ - target.start - target.count;
  ++revision_;
  return Error::Success;
}

AsagiLiteGrid::Error
    AsagiLiteGrid::readSlices(std::size_t first, std::size_t count, std::size_t destSlot) {
  if (count == 0) {
    return Error::Success;
  }
  const std::size_t elemSize = (elemType_ == ElementType::Float) ? 4 : 8;
  void* dest = static_cast<char*>(data_) + sliceOffset(destSlot) * elemSize;
  std::vector<Turned> turned;
  for (std::size_t i = 0; i < ndims_; ++i) {
    if (descends_[i]) {
      turned.push_back(Turned{.nodes = size_[i], .stride = stride_[i]});
    }
  }
  // a grid without a time axis is one slice, the whole variable
  const bool windowed = timeAxis_.has_value();
  const DistributeReadCtx ctx{
      /*variable=*/.variable = *variable_,
      /*first=*/.first = windowed ? first : 0,
      /*count=*/.count = windowed ? count : size_[0],
      /*data=*/.data = dest,
      /*bytes=*/.bytes = count * sliceBytes_,
      /*turned=*/.turned = turned,
      /*type=*/.type = elemType_,
      /*owner=*/.owner = owner_,
      /*comm=*/.comm = comm_,
      /*nodeComm=*/.nodeComm = nodeComm_,
      /*leaderComm=*/.leaderComm = leaderComm_,
  };
  return distributeRead(ctx) ? Error::Success : Error::IoError;
}

// ============================ Grid interface ============================

// Permutes the file-order metadata into grid order, once. Grid axis d is file
// dimension (nspatial - 1 - d), with the component axis stripped first so it
// never appears as a spatial axis.
void AsagiLiteGrid::buildView() noexcept {
  const std::size_t nspatial = ndims_ - (hasComponentAxis_ ? 1 : 0);
  ++revision_;

  view_ = ArrayView{};
  view_.data = data_;
  view_.type = elemType_;
  view_.dimensions = static_cast<unsigned>(nspatial);
  view_.components = hasComponentAxis_ ? static_cast<unsigned>(size_[ndims_ - 1]) : 1U;
  if (members_ > 0) {
    view_.components = static_cast<unsigned>(members_);
  }
  view_.componentStride = hasComponentAxis_ ? stride_[ndims_ - 1] : 1;

  for (std::size_t d = 0; d < nspatial; ++d) {
    const std::size_t f = nspatial - 1 - d;
    view_.min[d] = offset_[f];
    view_.deltaInv[d] = deltaInv_[f];
    view_.num[d] = static_cast<unsigned>(size_[f]);
    view_.stride[d] = stride_[f];
    if (d < knots_.size() && !knots_[d].empty()) {
      view_.min[d] = knots_[d].front();
      view_.knots[d] = knots_[d].data();
      view_.inverseSpacings[d] = inverseSpacings_[d].data();
    }
  }
  // On the time axis the view sees only the resident window, and its origin is
  // the window's first slice rather than the file's. Everything downstream —
  // sampling, bounds(), the stencil edge fallback — then works on the window
  // without knowing a window exists.
  if (timeAxis_.has_value() && window_.count > 0) {
    const auto axis = static_cast<unsigned>(*timeAxis_);
    if (axis < nspatial) {
      view_.num[axis] = static_cast<unsigned>(window_.count);
      view_.min[axis] = timeOrigin_ + static_cast<double>(window_.start) * delta_[0];
      view_.before[axis] = window_.start;
      view_.after[axis] = numTimeSlices_ - window_.start - window_.count;
    }
  }
}

std::vector<GridAxisInfo> AsagiLiteGrid::axisInfo() const {
  // the grid axes are the spatial dimensions of the file, in the opposite order
  const std::size_t nspatial = view_.dimensions;
  std::vector<GridAxisInfo> axes(nspatial);
  for (std::size_t d = 0; d < nspatial && nspatial - 1 - d < fileAxes_.size(); ++d) {
    axes[d] = fileAxes_[nspatial - 1 - d];
  }
  return axes;
}

void AsagiLiteGrid::geometry(GridGeometry& out) const {
  out = GridGeometry{};
  out.dimensions = view_.dimensions;
  const std::size_t nspatial = view_.dimensions;
  for (std::size_t d = 0; d < nspatial; ++d) {
    out.min[d] = view_.min[d];
    out.delta[d] = delta_[nspatial - 1 - d];
    out.num[d] = view_.num[d];
    // knots have no one spacing: the mean, which spans the axis as the knots do
    if (d < knots_.size() && knots_[d].size() > 1) {
      out.delta[d] =
          (knots_[d].back() - knots_[d].front()) / static_cast<double>(knots_[d].size() - 1);
    }
  }
}

bool AsagiLiteGrid::lookupsOnly() const noexcept {
  return lookupsOnly_ ||
         std::ranges::any_of(knots_, [](const auto& knots) { return !knots.empty(); });
}

void AsagiLiteGrid::sample(const double* x, double* out) const {
  if (lookupsOnly()) {
    throw std::invalid_argument(
        "datafield: a grid with axes of knots, or an interpolation or a "
        "boundary per axis, is sampled through the written-out lookup only");
  }
  const std::size_t clamped = datafield::sample(view_, interp_, x, out);
  if (clamped != 0 && boundary_ == BoundaryMode::Fail) {
    logError() << "AsagiLite:" << path_ << "queried outside its volume.";
  }
}

void AsagiLiteGrid::sampleBatch(const double* const* x,
                                std::size_t count,
                                double* const* out) const {
  if (lookupsOnly()) {
    throw std::invalid_argument(
        "datafield: a grid with axes of knots, or an interpolation or a "
        "boundary per axis, is sampled through the written-out lookup only");
  }
  const std::size_t clamped = datafield::sampleBatch(view_, interp_, x, count, out, scratch_);
  reportClamped(clamped, count);
}

void AsagiLiteGrid::sampleBatch(const double* const* x,
                                std::size_t count,
                                float* const* out) const {
  if (lookupsOnly()) {
    throw std::invalid_argument(
        "datafield: a grid with axes of knots, or an interpolation or a "
        "boundary per axis, is sampled through the written-out lookup only");
  }
  const std::size_t clamped = datafield::sampleBatch(view_, interp_, x, count, out, scratch_);
  reportClamped(clamped, count);
}

void AsagiLiteGrid::reportClamped(std::size_t clamped, std::size_t count) const {
  if (clamped != 0 && boundary_ == BoundaryMode::Fail) {
    logError() << "AsagiLite:" << path_ << "queried outside its volume for" << clamped << "of"
               << count << "points.";
  }
}

std::optional<std::pair<double, double>> AsagiLiteGrid::timeWindow() const {
  if (!timeAxis_.has_value()) {
    return std::nullopt;
  }
  const auto axis = static_cast<unsigned>(*timeAxis_);
  if (axis >= view_.dimensions) {
    return std::nullopt;
  }
  if (window_.count == 0) {
    return std::nullopt;
  }
  const double first = timeOrigin_ + static_cast<double>(window_.start) * delta_[0];
  const double last = first + static_cast<double>(window_.count - 1) * delta_[0];
  return std::make_pair(first, last);
}

// ============================ Pointer variants ============================

// coordsToIndices() and coordToIndex<> are gone. Every one of their branches
// cast a std::floor / std::ceil / std::lround result straight to std::size_t
// with no clamp, so a coordinate below the grid origin -- or a non-finite one --
// indexed far out of bounds, guarded only by an assert that is compiled out in
// release. Sampling now goes through Interpolation.cpp, which clamps first.
// Nothing in the tree called them.

// getValue() is gone with the coordinate API above: its only caller would have
// been the index path, and Interpolation.cpp reads the buffer directly through
// the ArrayView. Nothing in the tree called it.

// ============================ Allocation ============================

AsagiLiteGrid::Error AsagiLiteGrid::allocateLocal(std::size_t bytes) {
  void* p = std::malloc(bytes);
  if (p == nullptr) {
    return Error::AllocationFailed;
  }
  data_ = p;
  owner_ = Owner::Malloc;
  return Error::Success;
}

AsagiLiteGrid::Error AsagiLiteGrid::allocateShared(std::size_t bytes) {
  // nodeComm_ has already been set up by the caller (decideShmem()).
  int nodeRank = 0;
  MPI_Comm_rank(nodeComm_, &nodeRank);

  const MPI_Aint ourBytes = (nodeRank == 0) ? static_cast<MPI_Aint>(bytes) : MPI_Aint{0};
  void* base = nullptr;
  const int dispUnit = 1; // bytes
  if (MPI_Win_allocate_shared(
          ourBytes, dispUnit, MPI_INFO_NULL, nodeComm_, static_cast<void*>(&base), &win_) !=
      MPI_SUCCESS) {
    return Error::AllocationFailed;
  }
  if (nodeRank != 0) {
    MPI_Aint qSize = 0;
    int qDisp = 0;
    MPI_Win_shared_query(win_, 0, &qSize, &qDisp, static_cast<void*>(&base));
  }
  data_ = base;
  owner_ = Owner::Shmem;

  // Build a leader-only sub-communicator (one rank per node) when broadcast
  // is requested. Required so the global reader can address peer leaders
  // directly without involving the within-node ranks.
  if (envOn("ASAGI_LITE_BCAST")) {
    int globalRank = 0;
    MPI_Comm_rank(comm_, &globalRank);
    const int color = (nodeRank == 0) ? 0 : MPI_UNDEFINED;
    if (MPI_Comm_split(comm_, color, globalRank, &leaderComm_) != MPI_SUCCESS) {
      // Non-fatal: degrade to per-leader-reads behaviour.
      leaderComm_ = MPI_COMM_NULL;
    }
  }
  return Error::Success;
}

} // namespace seissol::reader::datafield

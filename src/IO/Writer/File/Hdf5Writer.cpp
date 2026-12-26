// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Hdf5Writer.h"

#include "Common/Filesystem.h"
#include "Common/Literals.h"
#include "FileProperties.h"
#include "IO/Datatype/Datatype.h"
#include "IO/Datatype/HDF5Type.h"
#include "IO/Datatype/Inference.h"
#include "IO/Datatype/MPIType.h"
#include "IO/Writer/Instructions/Data.h"
#include "IO/Writer/Instructions/Dimension.h"
#include "IO/Writer/Instructions/Hdf5.h"
#include "RunFiles.h"

#include <algorithm>
#include <async/ExecInfo.h>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <filesystem>
#include <hdf5.h>
#include <memory>
#include <mpi.h>
#include <optional>
#include <stack>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace {
#define _eh(x) _ehh(x, __FILE__, __LINE__)

hid_t _ehh(hid_t data, const char* file, int line) {
  if (data < 0) {
    H5Eprint(H5Eget_current_stack(), stdout);
    logError() << "HDF5 error:" << data << "at" << file << ":" << line;
  }
  return data;
}

#define h5async(function, ...)                                                                     \
  [&]() {                                                                                          \
    if (asyncEnabled) {                                                                            \
      return _eh(function##_async(__VA_ARGS__, asyncHandle));                                      \
    } else {                                                                                       \
      return _eh(function(__VA_ARGS__));                                                           \
    }                                                                                              \
  }()
} // namespace

namespace seissol::io::writer::file {

Hdf5File::Hdf5File(MPI_Comm comm) : comm_(comm) {}

void Hdf5File::openFile(const std::string& name, bool fresh, bool backUp) {
  const hid_t h5falist = _eh(H5Pcreate(H5P_FILE_ACCESS));
#ifdef H5F_LIBVER_V18
  _eh(H5Pset_libver_bounds(h5falist, H5F_LIBVER_V18, H5F_LIBVER_V18));
#else
  _eh(H5Pset_libver_bounds(h5falist, H5F_LIBVER_LATEST, H5F_LIBVER_LATEST));
#endif

  // Keep the metadata of one file together instead of scattering it between the datasets, if asked
  // to: on a parallel file system the small metadata writes are what hurts, not the bulk data.
  const auto metaBlockSize = outputMetaBlockSize();
  if (metaBlockSize > 0) {
    _eh(H5Pset_meta_block_size(h5falist, static_cast<hsize_t>(metaBlockSize)));
  }

  // Align datasets to the stripe size of the file system, if it was given. Unaligned bulk writes
  // make more than one storage target take part in a single write, which serializes them.
  // Objects smaller than the alignment are left where they are: aligning every one of them would
  // pad a file full of small datasets out to a multiple of the stripe size per dataset, which
  // costs far more than the unaligned bulk writes save.
  const auto alignment = outputAlignment();
  if (alignment > 0) {
    _eh(H5Pset_alignment(
        h5falist, static_cast<hsize_t>(alignment), static_cast<hsize_t>(alignment)));
  }

  _eh(H5Pset_fapl_mpio(h5falist, comm_, outputMpioHints()));

  // Every rank carries out the same plan, so every operation on the metadata happens on all of them
  // in the same order anyway. Read independently, each rank fetches every superblock, object header
  // and chunk index node from the file system itself -- thousands of reads of the same few blocks;
  // collectively, one rank reads them for all. Likewise, the metadata is written collectively.
  _eh(H5Pset_all_coll_metadata_ops(h5falist, true));
  _eh(H5Pset_coll_metadata_write(h5falist, true));

  // Opening and creating are collective, so every rank has to make the same choice; rank 0 looks at
  // the file system for all of them, since the ranks may see it differently (e.g. stale caches).
  int rank = 0;
  MPI_Comm_rank(comm_, &rank);
  // The broadcast also keeps the other ranks from creating the file before rank 0 moved an earlier
  // one out of the way.
  int exists = 0;
  if (rank == 0) {
    if (fresh && backUp) {
      backUpFile(name);
    } else if (!fresh) {
      exists = seissol::directoryExists(std::filesystem::directory_entry(name)) ? 1 : 0;
    }
  }
  MPI_Bcast(&exists, 1, MPI_INT, 0, comm_);

  if (exists != 0) {
    file_ = _eh(H5Fopen(name.c_str(), H5F_ACC_RDWR, h5falist));
  } else {
    file_ =
        _eh(H5Fcreate(name.c_str(), fresh ? H5F_ACC_TRUNC : H5F_ACC_EXCL, H5P_DEFAULT, h5falist));
  }
  _eh(H5Pclose(h5falist));

  handles_.push(file_);
}
void Hdf5File::openGroup(const std::string& name) {
  // cf. https://stackoverflow.com/a/18468735
  const auto existenceTest = _eh(H5Lexists(handles_.top(), name.c_str(), H5P_DEFAULT));
  hid_t handle = 0;
  if (existenceTest > 0) {
    handle = _eh(H5Gopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  } else {
    handle = _eh(H5Gcreate(handles_.top(), name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
  }
  handles_.push(handle);
}
void Hdf5File::openDataset(const std::string& name) {
  const hid_t handle = _eh(H5Dopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  handles_.push(handle);
}
void Hdf5File::writeAttribute(const async::ExecInfo& info,
                              const std::string& name,
                              const std::shared_ptr<DataSource>& source) {
  // TODO: store datatype separately
  if (source->distributed()) {
    logError() << "Attempted to write an HDF5 attributed as a distributed source.";
  }
  hid_t h5space = 0;
  if (source->shape().empty()) {
    h5space = _eh(H5Screate(H5S_SCALAR));
  } else {
    const auto& shape = source->shape();
    std::vector<hsize_t> hshape(shape.begin(), shape.end());
    h5space = _eh(H5Screate_simple(shape.size(), hshape.data(), nullptr));
  }
  const hid_t h5type = datatype::convertToHdf5(source->datatype());
  // An attribute cannot be resized, and a temporal file rewrites some of them on every step
  // (NSteps above all), so an existing one is replaced rather than added to.
  if (_eh(H5Aexists(handles_.top(), name.c_str())) > 0) {
    _eh(H5Adelete(handles_.top(), name.c_str()));
  }
  const hid_t handle =
      _eh(H5Acreate(handles_.top(), name.c_str(), h5type, h5space, H5P_DEFAULT, H5P_DEFAULT));
  _eh(H5Awrite(handle, h5type, source->getPointer(info)));
  _eh(H5Aclose(handle));
  _eh(H5Sclose(h5space));
}
namespace {

/**
 * The shape of a dataset and of this rank's share of it, dimension by dimension, in file order.
 *
 * Four shapes are needed, and they differ in ways that are easy to conflate:
 *   - globalSizes / globalSizesMax describe the dataset,
 *   - blockSizes describes what this rank has in memory, and is zero where it has nothing,
 *   - roundSizes describes one collective round of it, which is what the memory dataspace holds,
 *   - chunkSizes describes the storage layout. It has to agree across ranks and be positive
 *     everywhere, so it cannot be derived from what the local rank contributes.
 *
 * At most one dimension is distributed and at most one is appended, but neither has to be the
 * first, and they may be the same one -- that is the flat array a VTKHDF time series slices by
 * itself. Rounds always split the leading dimension, because that is the one a block is
 * contiguous along in memory.
 */
struct DatasetLayout {
  //! Where this rank's block starts, before the part the dataset already holds.
  std::vector<hsize_t> starts;
  std::vector<hsize_t> blockSizes;
  std::vector<hsize_t> roundSizes;
  std::vector<hsize_t> globalSizes;
  std::vector<hsize_t> globalSizesMax;
  std::vector<hsize_t> chunkSizes;

  //! The dimension the ranks share, if any.
  std::optional<std::size_t> distributedDim;
  //! The dimension a write extends, if any.
  std::optional<std::size_t> appendedDim;
  //! Entries the dataset gains along that dimension with this write; the same on every rank.
  std::size_t growth{0};

  //! Entries of the leading dimension one collective round may move.
  std::size_t roundSize{1};
  //! Rounds needed by the rank that needs the most.
  std::size_t rounds{1};
  //! Whether this rank has anything to contribute at all.
  bool empty{false};
  //! Whether no rank has anything to contribute; the same on every rank.
  bool globallyEmpty{false};

  static DatasetLayout
      of(const async::ExecInfo& info, const std::shared_ptr<DataSource>& source, MPI_Comm comm);
};

DatasetLayout DatasetLayout::of(const async::ExecInfo& info,
                                const std::shared_ptr<DataSource>& source,
                                MPI_Comm comm) {
  MPI_Datatype sizetype = datatype::convertToMPI(datatype::inferDatatype<std::size_t>());

  const auto& dimensions = source->dimensions();

  std::optional<std::size_t> distributedDim;
  for (std::size_t i = 0; i < dimensions.size(); ++i) {
    if (dimensions[i].isDistributed()) {
      distributedDim = i;
    }
  }

  // Every dimension but the distributed one declares its extent, so what a rank holds along the
  // distributed one is what is left of the element count.
  std::size_t declared = 1;
  for (const auto& dimension : dimensions) {
    if (!dimension.isDistributed()) {
      declared *= dimension.size;
    }
  }
  const std::size_t total = source->count(info);
  // A write whose other dimensions hold nothing -- an append of zero samples, say -- holds nothing
  // along the distributed one either.
  assert(declared > 0 ? total % declared == 0 : total == 0);
  const std::size_t localRows = declared > 0 ? total / declared : 0;

  int rank = 0;
  MPI_Comm_rank(comm, &rank);

  std::size_t count = localRows;
  std::size_t allcount = localRows;
  std::size_t offset = 0;
  if (distributedDim.has_value()) {
    MPI_Allreduce(&count, &allcount, 1, sizetype, MPI_SUM, comm);
    MPI_Exscan(&count, &offset, 1, sizetype, MPI_SUM, comm);
  }

  DatasetLayout layout;
  layout.distributedDim = distributedDim;
  layout.starts.resize(dimensions.size(), 0);
  layout.blockSizes.resize(dimensions.size(), 0);
  layout.globalSizes.resize(dimensions.size(), 0);
  layout.globalSizesMax.resize(dimensions.size(), 0);
  layout.chunkSizes.resize(dimensions.size(), 1);

  // HDF5 handles data one chunk at a time, and for a dataset with a filter written in parallel it
  // gathers every chunk onto a single rank to compress it. Chunking the whole dataset into one
  // piece would therefore serialize the compression and hold the entire array on one rank, so aim
  // for a few MB along the distributed dimension instead.
  constexpr std::size_t TargetChunkBytes = 4UL * 1024 * 1024;
  std::size_t rowBytes = source->datatype()->size();
  for (const auto& dimension : dimensions) {
    if (!dimension.isDistributed()) {
      rowBytes *= dimension.size;
    }
  }
  rowBytes = std::max(1_UZ, rowBytes);

  for (std::size_t i = 0; i < dimensions.size(); ++i) {
    const auto& dimension = dimensions[i];
    if (dimension.isDistributed()) {
      layout.starts[i] = offset;
      layout.blockSizes[i] = count;
      layout.globalSizes[i] = allcount;
      layout.chunkSizes[i] =
          std::clamp(TargetChunkBytes / rowBytes, 1_UZ, std::max(1_UZ, allcount));
    } else {
      layout.blockSizes[i] = dimension.size;
      layout.globalSizes[i] = dimension.size;
      // One write is one chunk along an appended dimension, so that a reader taking a step out of
      // the dataset touches as few chunks as it can.
      layout.chunkSizes[i] = std::max<hsize_t>(1, dimension.size);
    }
    if (dimension.chunk > 0) {
      layout.chunkSizes[i] = dimension.chunk;
    }
    layout.globalSizesMax[i] = dimension.isAppended() ? H5S_UNLIMITED : layout.globalSizes[i];
    if (dimension.isAppended()) {
      layout.appendedDim = i;
      layout.growth = dimension.isDistributed() ? allcount : dimension.size;
    }
  }

  // Data that is not distributed is the same on every rank and goes into the file once, from rank
  // 0; the other ranks take part in the collective write with nothing. Otherwise every rank would
  // send its own copy of the same entries along -- for the few numbers a step of a time series adds
  // to its metadata, thousands of copies.
  const auto isZero = [](hsize_t size) { return size == 0; };
  layout.empty =
      std::ranges::any_of(layout.blockSizes, isZero) || (!distributedDim.has_value() && rank != 0);
  layout.globallyEmpty = std::ranges::any_of(layout.globalSizes, isZero);

  // Rounds split the leading dimension: a block is contiguous along it in memory, so a round is
  // one run of bytes rather than a gather.
  layout.roundSizes = layout.blockSizes;
  if (!dimensions.empty()) {
    std::size_t trailing = source->datatype()->size();
    for (std::size_t i = 1; i < dimensions.size(); ++i) {
      trailing *= std::max<std::size_t>(1, layout.blockSizes[i]);
    }
    layout.roundSize = std::max(1_UZ, 2'000'000'000_UZ / std::max(1_UZ, trailing));
    layout.roundSizes[0] = std::min<hsize_t>(layout.roundSize, layout.blockSizes[0]);

    std::size_t localRounds = (layout.blockSizes[0] + layout.roundSize - 1) / layout.roundSize;
    MPI_Allreduce(&localRounds, &layout.rounds, 1, sizetype, MPI_MAX, comm);
    layout.rounds = std::max(1_UZ, layout.rounds);
  }

  return layout;
}

/**
 * The block of @p layout, from the contributions the data of @p source is made of.
 *
 * The executor of ASYNC mode NODE holds the data of the ranks of its group one after another, the
 * contribution of each a block of its own. Along the leading dimension, these blocks follow each
 * other as the rows of one, and the data is the block already. Along any other dimension, the
 * contributions are put together here, into @p block; the return value says whether they were.
 */
bool assembleBlock(const async::ExecInfo& info,
                   const std::shared_ptr<DataSource>& source,
                   const DatasetLayout& layout,
                   const char* data,
                   std::vector<char>& block) {
  if (!layout.distributedDim.has_value() || layout.distributedDim.value() == 0 || layout.empty) {
    return false;
  }
  const auto dim = layout.distributedDim.value();

  // the entries of the dimensions in front of the distributed one, and the bytes of one entry
  // along it
  std::size_t leading = 1;
  for (std::size_t i = 0; i < dim; ++i) {
    leading *= layout.blockSizes[i];
  }
  std::size_t rowBytes = source->datatype()->size();
  for (std::size_t i = dim + 1; i < layout.blockSizes.size(); ++i) {
    rowBytes *= layout.blockSizes[i];
  }

  const auto parts = source->parts(info);
  const auto contributing =
      std::count_if(parts.begin(), parts.end(), [](std::size_t part) { return part > 0; });
  if (leading <= 1 || contributing <= 1) {
    return false;
  }

  const std::size_t rows = layout.blockSizes[dim];
  block.resize(leading * rows * rowBytes);
  std::size_t start = 0;
  std::size_t row = 0;
  for (const auto part : parts) {
    const std::size_t bytes = part * source->datatype()->size();
    const std::size_t partRows = bytes / (leading * rowBytes);
    assert(partRows * leading * rowBytes == bytes);
    for (std::size_t entry = 0; entry < leading; ++entry) {
      std::memcpy(block.data() + (entry * rows + row) * rowBytes,
                  data + start + entry * partRows * rowBytes,
                  partRows * rowBytes);
    }
    start += bytes;
    row += partRows;
  }
  assert(row == rows);
  return true;
}

} // namespace

void Hdf5File::writeData(const async::ExecInfo& info,
                         const std::string& name,
                         const std::shared_ptr<DataSource>& source,
                         const std::shared_ptr<datatype::Datatype>& targetType,
                         int compress) {

  const auto layout = DatasetLayout::of(info, source, comm_);

  const auto dimensionCount = layout.blockSizes.size();

  const hid_t h5dxlist = H5Pcreate(H5P_DATASET_XFER);
  _eh(h5dxlist);
  _eh(H5Pset_dxpl_mpio(h5dxlist, H5FD_MPIO_COLLECTIVE));

  const hid_t h5memtype = datatype::convertToHdf5(source->datatype());

  const hid_t h5memspace =
      _eh(H5Screate_simple(layout.roundSizes.size(), layout.roundSizes.data(), nullptr));

  hid_t h5space = H5S_NULL;
  hid_t h5data = H5S_NULL;
  //! What the dataset already holds along the appended dimension.
  std::size_t appendBase = 0;

  const auto exists = _eh(H5Lexists(handles_.top(), name.c_str(), H5P_DEFAULT));

  bool create = true;
  if (exists > 0) {
    if (layout.appendedDim.has_value()) {
      const auto appendedDim = layout.appendedDim.value();

      h5data = _eh(H5Dopen(handles_.top(), name.c_str(), H5P_DEFAULT));

      h5space = _eh(H5Dget_space(h5data));

#if H5_VERSION_GE(1, 10, 5)
      // With MPI-IO, the chunks of the grown extent are allocated right away, and HDF5 2.2 does
      // that without opening the chunk index of a dataset that was only just opened (it trips
      // the assertion `index_is_open` in H5D__chunk_lookup). Looking up the chunk at the origin
      // opens it; it stops at the first chunk and succeeds without one as well. (Looking a chunk
      // up by its number, or counting them, walks the whole index on every append.)
      {
        const std::vector<hsize_t> origin(dimensionCount, 0);
        unsigned filterMask = 0;
        haddr_t chunkAddress = 0;
        hsize_t chunkSize = 0;
        _eh(H5Dget_chunk_info_by_coord(
            h5data, origin.data(), &filterMask, &chunkAddress, &chunkSize));
      }
#endif

      std::vector<hsize_t> newGlobalSizes(dimensionCount);
      std::vector<hsize_t> newGlobalSizesMax(dimensionCount);
      _eh(H5Sget_simple_extent_dims(h5space, newGlobalSizes.data(), newGlobalSizesMax.data()));

      _eh(H5Sclose(h5space));

      if (newGlobalSizesMax[appendedDim] != H5S_UNLIMITED) {
        logError()
            << "Hdf5 writer error: tried to append to a dataset where there is nothing to append.";
      }

      appendBase = newGlobalSizes[appendedDim];
      newGlobalSizes[appendedDim] += layout.growth;

      _eh(H5Dset_extent(h5data, newGlobalSizes.data()));

      create = false;

      h5space = _eh(H5Dget_space(h5data));
    } else {
      logError() << "Hdf5 writer error: the dataset" << name
                 << "already exists and is not appendable, so there is no way to write to it a "
                    "second time. This happens when one write plan targets the same dataset "
                    "twice, or when two writes end up sharing a file name.";
    }
  }

  if (create) {
    const hid_t h5filter = _eh(H5Pcreate(H5P_DATASET_CREATE));
    // Every write covers all of the extent it gives the dataset, so there is nothing for a fill
    // value to stand in for. HDF5 writes one regardless where it can: in parallel, the storage of
    // a dataset is allocated as soon as it is created or extended, and for a chunked one the
    // default fill value counts as set -- every byte went to the file twice, first as a zero.
    _eh(H5Pset_fill_time(h5filter, H5D_FILL_TIME_NEVER));
    // Only a dataset that grows or is compressed needs chunks. A collective write to a chunked
    // dataset looks up and maps every chunk it touches, on every rank; to a contiguous one, it is
    // one write per rank.
    const bool chunked = layout.appendedDim.has_value() || compress > 0;
    if (!layout.chunkSizes.empty() && chunked) {
      _eh(H5Pset_chunk(h5filter, layout.chunkSizes.size(), layout.chunkSizes.data()));
      if (compress > 0) {
        // The shuffle filter groups the bytes of the values of a chunk by their significance, so
        // that the bytes of sign and exponent, which change little from value to value, form runs
        // for deflate. On the outputs of tpv5, it made the fields 2 % to 6 % smaller, and 16 % to
        // 24 % in a run in single precision, whose values are written in double precision; the
        // integers of the cells 11 % to 57 %. The connectivity and the points came out up to 11 %
        // smaller, or up to 9 % larger.
        _eh(H5Pset_shuffle(h5filter));
        const int deflateStrength = compress;
        _eh(H5Pset_deflate(h5filter, deflateStrength));
      }
    }

    const hid_t preh5type = datatype::convertToHdf5(targetType);
    const hid_t h5type = _eh(H5Tcopy(preh5type));
    if (_eh(H5Tget_class(h5type)) == H5T_COMPOUND) {
      _eh(H5Tpack(h5type));
    }
    _eh(H5Tcommit(handles_.top(),
                  (name + std::string("_Type")).c_str(),
                  h5type,
                  H5P_DEFAULT,
                  H5P_DEFAULT,
                  H5P_DEFAULT));

    assert(layout.globalSizes.size() == layout.globalSizesMax.size());
    h5space = _eh(H5Screate_simple(
        layout.globalSizes.size(), layout.globalSizes.data(), layout.globalSizesMax.data()));
    h5data = _eh(H5Dcreate(
        handles_.top(), name.c_str(), h5type, h5space, H5P_DEFAULT, h5filter, H5P_DEFAULT));

    _eh(H5Pclose(h5filter));
    _eh(H5Tclose(h5type));
  }

  std::vector<hsize_t> writeStart = layout.starts;
  if (layout.appendedDim.has_value()) {
    writeStart[layout.appendedDim.value()] += appendBase;
  }
  std::vector<hsize_t> writeLength = layout.roundSizes;

  const std::vector<hsize_t> nullstart(dimensionCount);

  const char* dataloc = reinterpret_cast<const char*>(source->getPointer(info));
  std::vector<char> block;
  if (assembleBlock(info, source, layout, dataloc, block)) {
    dataloc = block.data();
  }

  //! Bytes one entry of the leading dimension takes in the source buffer.
  std::size_t leadingStride = source->datatype()->size();
  for (std::size_t i = 1; i < dimensionCount; ++i) {
    leadingStride *= std::max<hsize_t>(1, layout.blockSizes[i]);
  }

  std::size_t written = 0;

  // Without an entry on any rank -- the free surface output of a mesh that has no free surface,
  // say -- there is nothing to write. A contiguous dataset has no address in the file then, and
  // the collective write of HDF5 1.10 fails on it.
  const std::size_t rounds = layout.globallyEmpty ? 0 : layout.rounds;

  for (std::size_t round = 0; round < rounds; ++round) {
    if (dimensionCount > 0) {
      writeStart[0] = layout.starts[0] + written;
      if (layout.appendedDim.value_or(dimensionCount) == 0) {
        writeStart[0] += appendBase;
      }
      writeLength[0] = std::min<hsize_t>(layout.blockSizes[0] - written, layout.roundSizes[0]);
    }

    if (!nullstart.empty()) {
      if (layout.empty || writeLength[0] == 0) {
        // This rank contributes nothing in this round, but still has to take part in the write.
        // A null dataspace would express that, but it is neither simple nor scalar, so HDF5 drops
        // the whole write to independent I/O -- which it cannot do at all once the dataset has a
        // filter ("Can't perform independent write with filters in pipeline"). An empty selection
        // on the real dataspaces says the same thing and keeps the write collective.
        _eh(H5Sselect_none(h5memspace));
        _eh(H5Sselect_none(h5space));
      } else {
        _eh(H5Sselect_hyperslab(
            h5memspace, H5S_SELECT_SET, nullstart.data(), nullptr, writeLength.data(), nullptr));

        _eh(H5Sselect_hyperslab(
            h5space, H5S_SELECT_SET, writeStart.data(), nullptr, writeLength.data(), nullptr));
      }
    }

    _eh(H5Dwrite(h5data, h5memtype, h5memspace, h5space, h5dxlist, dataloc));

    if (dimensionCount > 0) {
      written += writeLength[0];
      dataloc += writeLength[0] * leadingStride;
    }
  }

  _eh(H5Sclose(h5space));
  _eh(H5Sclose(h5memspace));
  _eh(H5Dclose(h5data));
  _eh(H5Pclose(h5dxlist));
}

void Hdf5File::writeLinkExternal(const std::string& name,
                                 const std::string& targetFile,
                                 const std::string& targetPath) {
  _eh(H5Lcreate_external(targetFile.c_str(),
                         targetPath.c_str(),
                         handles_.top(),
                         name.c_str(),
                         H5P_DEFAULT,
                         H5P_DEFAULT));
}

void Hdf5File::closeDataset() {
  _eh(H5Dclose(handles_.top()));
  handles_.pop();
}
void Hdf5File::closeGroup() {
  _eh(H5Gclose(handles_.top()));
  handles_.pop();
}
void Hdf5File::flushFile() const { _eh(H5Fflush(file_, H5F_SCOPE_LOCAL)); }
void Hdf5File::closeFile() {
  _eh(H5Fclose(file_));
  handles_.pop();
}

Hdf5Writer::Hdf5Writer(MPI_Comm comm, RunFiles* runFiles) : comm_(comm), runFiles_(runFiles) {}

Hdf5File Hdf5Writer::file(const std::string& name) {
  written_.insert(name);
  if (!openFiles_.contains(name)) {
    // a file this run has not written yet belongs to an earlier run, and is replaced; a run
    // resuming from a checkpoint keeps it as a backup, since it holds the output before that
    const bool fresh = runFiles_ != nullptr && runFiles_->firstWrite(name);
    Hdf5File file(comm_);
    file.openFile(name, fresh, fresh && runFiles_->resumed);
    openFiles_.insert({name, file});
  }
  return openFiles_.at(name);
}

void Hdf5Writer::writeAttribute(const async::ExecInfo& info,
                                const instructions::Hdf5AttributeWrite& write) {
  auto file = this->file(write.location.file());
  for (const auto& groupname : write.location.groups()) {
    file.openGroup(groupname);
  }
  if (write.location.dataset().has_value()) {
    file.openDataset(write.location.dataset().value());
  }
  file.writeAttribute(info, write.name, write.dataSource);
  if (write.location.dataset().has_value()) {
    file.closeDataset();
  }
  for (const auto& _ [[maybe_unused]] : write.location.groups()) {
    file.closeGroup();
  }
}

void Hdf5Writer::writeData(const async::ExecInfo& info, const instructions::Hdf5DataWrite& write) {
  auto file = this->file(write.location.file());
  for (const auto& groupname : write.location.groups()) {
    file.openGroup(groupname);
  }
  if (write.location.dataset().has_value()) {
    file.openDataset(write.location.dataset().value());
  }
  file.writeData(info, write.name, write.dataSource, write.targetType, write.compress);
  if (write.location.dataset().has_value()) {
    file.closeDataset();
  }
  for (const auto& _ [[maybe_unused]] : write.location.groups()) {
    file.closeGroup();
  }
}

void Hdf5Writer::writeLinkExternal(const async::ExecInfo& /*info*/,
                                   const instructions::Hdf5LinkExternalWrite& write) {
  auto file = this->file(write.location.file());
  for (const auto& groupname : write.location.groups()) {
    file.openGroup(groupname);
  }
  if (write.location.dataset().has_value()) {
    file.openDataset(write.location.dataset().value());
  }
  file.writeLinkExternal(write.name, write.remote.file(), write.remote.infilePath());
  if (write.location.dataset().has_value()) {
    file.closeDataset();
  }
  for (const auto& _ [[maybe_unused]] : write.location.groups()) {
    file.closeGroup();
  }
}

void Hdf5Writer::endWrite() {
  for (auto entry = openFiles_.begin(); entry != openFiles_.end();) {
    const auto& name = entry->first;
    if (written_.contains(name) && writtenBefore_.contains(name)) {
      if (outputFlush()) {
        entry->second.flushFile();
      }
      ++entry;
    } else {
      entry->second.closeFile();
      entry = openFiles_.erase(entry);
    }
  }
  writtenBefore_ = std::move(written_);
  written_.clear();
}

void Hdf5Writer::finalize() {
  for (auto [_, file] : openFiles_) {
    file.closeFile();
  }
  openFiles_.clear();
  written_.clear();
  writtenBefore_.clear();
}

} // namespace seissol::io::writer::file

// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "BinaryWriter.h"

#include "Core/IO/Writer/Instructions/Binary.h"
#include "Core/Parallel/MPI.h"
#include "FileProperties.h"
#include "RunFiles.h"

#include <algorithm>
#include <async/ExecInfo.h>
#include <cstddef>
#include <filesystem>
#include <hdf5.h>
#include <map>
#include <memory>
#include <mpi.h>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::io::writer::file {

BinaryFile::BinaryFile(MPI_Comm comm, bool rootOnly, std::size_t maxPiece, bool collective)
    : comm_(comm), rootOnly_(rootOnly), rank_(Mpi::rankOf(comm)),
      maxPiece_(std::max<std::size_t>(1, maxPiece)), collective_(collective) {}
bool BinaryFile::rootOnly() const { return rootOnly_; }
void BinaryFile::openFile(const std::string& name,
                          bool append,
                          const std::optional<std::string>& backupStamp) {
  if (rootOnly_ && rank_ != 0) {
    return;
  }
  if (backupStamp.has_value()) {
    if (rank_ == 0) {
      backUpFile(name, backupStamp.value());
    }
    // no rank may open the file before rank 0 moved the earlier one out of the way
    if (!rootOnly_) {
      Mpi::mpi.barrier(comm_);
    }
  }
  name_ = name;
  const auto mode = append ? MPI_MODE_APPEND : 0;
  // the same hints the HDF5 backend uses; the payload of an Xdmf output goes through here
  const MpioInfo hints;
  Mpi::checkFile(MPI_File_open(rootOnly_ ? MPI_COMM_SELF : comm_,
                               name.c_str(),
                               MPI_MODE_CREATE | MPI_MODE_WRONLY | mode,
                               hints.get(),
                               &file_),
                 "open",
                 name_);
  if (!append) {
    // not appending means writing the file from its start, so whatever it held before goes;
    // distributed writes are placed behind the current end of the file
    Mpi::checkFile(MPI_File_set_size(file_, 0), "truncate", name_);
  }
  if (!append && !rootOnly_) {
    // every rank may set the size by itself (OMPIO of Open MPI, Microsoft MPI): none writes before
    // all of them have, or a late truncation takes away what is in the file by then
    Mpi::mpi.barrier(comm_);
  }
}
void BinaryFile::writeGlobal(const void* data, std::size_t size) {
  if (rank_ == 0) {
    const auto* bytes = static_cast<const char*>(data);
    for (std::size_t written = 0; written < size;) {
      const auto piece = std::min(size - written, maxPiece_);
      MPI_Status status{};
      const int code =
          MPI_File_write(file_, bytes + written, static_cast<int>(piece), MPI_BYTE, &status);
      Mpi::checkFileWrite(code, status, piece, name_);
      written += piece;
    }
  }
  // a distributed write behind it takes the size of the file for where it starts
  if (!rootOnly_) {
    Mpi::mpi.barrier(comm_);
  }
}
void BinaryFile::writeGlobalAt(const void* data, std::size_t size, std::size_t offset) {
  if (rank_ == 0) {
    const auto* bytes = static_cast<const char*>(data);
    for (std::size_t written = 0; written < size;) {
      const auto piece = std::min(size - written, maxPiece_);
      MPI_Status status{};
      const int code =
          MPI_File_write_at(file_,
                            static_cast<MPI_Offset>(offset) + static_cast<MPI_Offset>(written),
                            bytes + written,
                            static_cast<int>(piece),
                            MPI_BYTE,
                            &status);
      Mpi::checkFileWrite(code, status, piece, name_);
      written += piece;
    }
  }
  if (!rootOnly_) {
    Mpi::mpi.barrier(comm_);
  }
}
void BinaryFile::writeDistributed(const void* data, std::size_t size) {
  if (rootOnly_) {
    logError() << "Binary writer error: distributed data was written to a file that rank 0 writes "
                  "alone.";
  }
  const auto placement = place(size);
  writeDistributedAt(data, placement, sharedSize());
}
BinaryFile::Placement BinaryFile::place(std::size_t size) const {
  // one collective for all of it: how much every rank writes
  const auto sizes = Mpi::mpi.allgather(size, comm_);
  Placement placement{};
  placement.size = size;
  for (std::size_t rank = 0; rank < sizes.size(); ++rank) {
    if (std::cmp_less(rank, rank_)) {
      placement.before += sizes[rank];
    }
    placement.total += sizes[rank];
    placement.rounds = std::max(placement.rounds, (sizes[rank] + maxPiece_ - 1) / maxPiece_);
  }
  return placement;
}
void BinaryFile::writeDistributedAt(const void* data, const Placement& placement, std::size_t end) {
  if (rootOnly_) {
    logError() << "Binary writer error: distributed data was written to a file that rank 0 writes "
                  "alone.";
  }
  const auto offset = end + placement.before;
  const auto* bytes = static_cast<const char*>(data);

  // A rank writes its data in pieces of at most maxPiece_ bytes (see BinaryFile::MaxPieceBytes).
  // A collective write takes every rank through as many rounds as the rank with the most pieces,
  // with nothing once its own are written; an independent one only through its own.
  const auto rounds = collective_ ? placement.rounds : (placement.size + maxPiece_ - 1) / maxPiece_;
  for (std::size_t round = 0; round < rounds; ++round) {
    const auto start = std::min(placement.size, round * maxPiece_);
    const auto piece = std::min(placement.size - start, maxPiece_);
    const auto position = static_cast<MPI_Offset>(offset) + static_cast<MPI_Offset>(start);
    MPI_Status status{};
    const int code =
        collective_
            ? MPI_File_write_at_all(
                  file_, position, bytes + start, static_cast<int>(piece), MPI_BYTE, &status)
            : MPI_File_write_at(
                  file_, position, bytes + start, static_cast<int>(piece), MPI_BYTE, &status);
    Mpi::checkFileWrite(code, status, piece, name_);
  }
  // what comes next without an offset goes behind it; the end is known here, so the file need not
  // be asked for it
  const auto behind = end + placement.total;
  Mpi::checkFile(
      MPI_File_seek(file_, static_cast<MPI_Offset>(behind), MPI_SEEK_SET), "seek in", name_);
}
std::size_t BinaryFile::size() const {
  MPI_Offset filesize = 0;
  Mpi::checkFile(MPI_File_get_size(file_, &filesize), "read the size of", name_);
  return static_cast<std::size_t>(filesize);
}
std::size_t BinaryFile::sharedSize() const {
  if (rootOnly_) {
    return size();
  }
  // Writing independently, the ranks do not wait for each other: a rank may ask the file while
  // another one still writes, or after another one wrote its part of the next write already. So
  // rank 0 asks once all ranks are through with what they wrote before, and no rank writes on
  // before it has the answer.
  Mpi::mpi.barrier(comm_);
  std::size_t end = rank_ == 0 ? size() : 0;
  Mpi::mpi.broadcast(&end, 0, comm_);
  return end;
}
void BinaryFile::align(std::size_t alignment) {
  if (rootOnly_ && rank_ != 0) {
    return;
  }
  MPI_Offset position = 0;
  Mpi::checkFile(MPI_File_get_position(file_, &position), "find the position in", name_);

  const auto alignedPosition = ((position + alignment - 1) / alignment) * alignment;
  Mpi::checkFile(MPI_File_seek(file_, alignedPosition, MPI_SEEK_SET), "seek in", name_);
}
void BinaryFile::closeFile() {
  if (rootOnly_ && rank_ != 0) {
    return;
  }
  Mpi::checkFile(MPI_File_close(&file_), "close", name_);
}

BinaryWriter::BinaryWriter(MPI_Comm comm, RunFiles* runFiles, std::optional<bool> collective)
    : comm_(comm), runFiles_(runFiles), collective_(collective) {}

std::optional<bool> BinaryWriter::collective() const { return collective_; }

void BinaryWriter::chooseCollective(const std::vector<const instructions::BinaryWrite*>& writes) {
  if (collective_.has_value()) {
    return;
  }
  const auto distributed = std::ranges::find_if(
      writes, [](const auto* write) { return write->dataSource->distributed(); });
  if (distributed == writes.end()) {
    return;
  }
  // rank 0 looks at the file system, for all ranks: they have to write the same way
  const auto& filename = (*distributed)->filename;
  auto directory = std::filesystem::path(filename).parent_path().string();
  if (directory.empty()) {
    directory = ".";
  }
  const bool root = Mpi::rankOf(comm_) == 0;
  int onNfs = root && outputOnNfs(directory) ? 1 : 0;
  Mpi::mpi.broadcast(&onNfs, 0, comm_);
  collective_ = onNfs == 0;
  // once, from whichever rank this is: the rank that shows the log need not write the output
  if (root) {
    logInfo(true) << "Binary output" << filename
                  << (onNfs != 0 ? "and others lie on NFS, so every rank writes its part by itself"
                                 : "and others: the ranks write together")
                  << "(SEISSOL_IO_BINARY_COLLECTIVE=auto).";
  }
}

BinaryFile& BinaryWriter::openFor(const instructions::BinaryWrite& write) {
  auto& file = openFiles_[write.filename];
  if (file != nullptr) {
    return *file;
  }
  const bool rootOnly = !distributedFiles_.contains(write.filename);
  // a plan without distributed data before the first with it leaves auto undecided; it does not
  // write distributed data, so either way is right for it
  file = std::make_unique<BinaryFile>(
      comm_, rootOnly, BinaryFile::MaxPieceBytes, collective_.value_or(true));
  // as for HDF5: the first write of a resuming run keeps what an earlier run left as a backup
  const bool first = runFiles_ != nullptr && runFiles_->firstWrite(write.filename);
  file->openFile(write.filename, write.append, first ? runFiles_->backup() : std::nullopt);
  if (!write.append) {
    // a file begun anew holds nothing, and its data may be laid out anew
    ends_[write.filename] = 0;
    placements_.erase(write.filename);
  }
  return *file;
}

void BinaryWriter::beginWrite(const async::ExecInfo& info,
                              const std::vector<const instructions::BinaryWrite*>& writes) {
  // A binary file that takes no distributed data in the plan only takes what every rank holds
  // alike, which rank 0 writes alone -- the XML of an Xdmf or PVD output. The others need not open
  // it at all; opening is collective otherwise, and costs every rank a file system operation.
  distributedFiles_.clear();
  for (const auto* write : writes) {
    if (write->dataSource->distributed()) {
      distributedFiles_.insert(write->filename);
    }
  }
  placementsMade_.clear();
  chooseCollective(writes);

  // The files of a fixed layout are opened, and the data without a place yet is laid out, before
  // any data goes out: in between the writes, every collective operation would wait for the
  // slowest rank that still writes. Every rank goes through the same plan, so the collectives
  // come in the same order on all of them.
  std::map<std::string, std::size_t> made;
  for (const auto* write : writes) {
    if (!write->dataSource->distributed() || !write->fixedLayout || write->offset.has_value()) {
      continue;
    }
    auto& index = made[write->filename];
    if (index == 0 && !write->append) {
      // a file of a fixed layout that a plan begins anew is laid out anew, too
      const auto open = openFiles_.find(write->filename);
      if (open != openFiles_.end()) {
        open->second->closeFile();
        openFiles_.erase(open);
      }
    }
    const auto& file = openFor(*write);
    fixedFiles_.insert(write->filename);
    // the writes to a file come in the same order in every plan, the first one placing each
    auto& placements = placements_[write->filename];
    if (index == placements.size()) {
      placements.push_back(
          file.place(write->dataSource->count(info) * write->dataSource->datatype()->size()));
    }
    ++index;
  }
}

void BinaryWriter::write(const async::ExecInfo& info, const instructions::BinaryWrite& write) {
  written_.insert(write.filename);
  auto& file = openFor(write);

  const void* dataPointer = write.dataSource->getPointer(info);

  // TODO: add dimensions
  const auto dataSize = write.dataSource->count(info) * write.dataSource->datatype()->size();

  if (write.alignment > 0) {
    file.align(write.alignment);
  }

  if (write.offset.has_value()) {
    if (write.dataSource->distributed()) {
      logError() << "Binary writer error: distributed data cannot be written to an offset in"
                 << write.filename;
    }
    ends_.erase(write.filename);
    file.writeGlobalAt(dataPointer, dataSize, write.offset.value());
  } else if (write.dataSource->distributed() && write.fixedLayout) {
    writeFixed(write.filename, dataPointer, dataSize);
  } else if (write.dataSource->distributed()) {
    // laid out anew, behind the end of the file, where every rank knows the file to end then
    const auto placement = file.place(dataSize);
    const auto end = endOf(write.filename, file);
    file.writeDistributedAt(dataPointer, placement, end);
    ends_[write.filename] = end + placement.total;
  } else {
    ends_.erase(write.filename);
    file.writeGlobal(dataPointer, dataSize);
  }
}

void BinaryWriter::writeFixed(const std::string& filename, const void* data, std::size_t size) {
  auto& file = *openFiles_.at(filename);
  auto& placements = placements_[filename];
  const auto index = placementsMade_[filename]++;
  if (index == placements.size()) {
    // the first plan with this write: the ranks agree on where their data goes, once
    placements.push_back(file.place(size));
  } else if (placements[index].size != size) {
    logError() << "Binary writer error: a rank wrote" << size << "bytes to" << filename
               << "where an earlier step wrote" << placements[index].size
               << "bytes; the data of a fixed layout has to keep its size.";
  }
  const auto& placement = placements[index];

  const auto end = endOf(filename, file);
  file.writeDistributedAt(data, placement, end);
  ends_[filename] = end + placement.total;
}

std::size_t BinaryWriter::endOf(const std::string& filename, const BinaryFile& file) const {
  // Every rank knows where the file ends as long as only distributed data went into it.
  // Otherwise the file is asked, for all ranks alike.
  const auto known = ends_.find(filename);
  return known != ends_.end() ? known->second : file.sharedSize();
}

void BinaryWriter::endWrite() {
  for (auto entry = openFiles_.begin(); entry != openFiles_.end();) {
    const auto& name = entry->first;
    if (fixedFiles_.contains(name) || (written_.contains(name) && writtenBefore_.contains(name))) {
      ++entry;
    } else {
      entry->second->closeFile();
      entry = openFiles_.erase(entry);
    }
  }
  writtenBefore_ = std::move(written_);
  written_.clear();
}

void BinaryWriter::finalize() {
  for (auto& [_, file] : openFiles_) {
    file->closeFile();
  }
  openFiles_.clear();
  fixedFiles_.clear();
  written_.clear();
  writtenBefore_.clear();
  placements_.clear();
  placementsMade_.clear();
  ends_.clear();
}

} // namespace seissol::io::writer::file

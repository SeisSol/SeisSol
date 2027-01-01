// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_FILE_BINARYWRITER_H_
#define SEISSOL_SRC_CORE_IO_WRITER_FILE_BINARYWRITER_H_
#include "Core/IO/Writer/File/FileProperties.h"
#include "Core/IO/Writer/File/RunFiles.h"
#include "Core/IO/Writer/Instructions/Binary.h"
#include "Core/IO/Writer/Instructions/Data.h"

#include <cstddef>
#include <hdf5.h>
#include <map>
#include <memory>
#include <mpi.h>
#include <optional>
#include <set>
#include <stack>
#include <string>
#include <vector>

namespace seissol::io::writer::file {

/// A file that the ranks of a communicator, or rank 0 alone, write bytes to with MPI-IO. Only
/// closeFile() closes it.
class BinaryFile {
  public:
  /**
   * @brief The most bytes one MPI-IO call writes by default.
   *
   * MPI counts bytes in an int, so a larger write goes in pieces; a gigabyte keeps them well below
   * that limit.
   */
  static constexpr std::size_t MaxPieceBytes = std::size_t{1} << 30;

  /**
   * @brief Where the data a rank adds to a file goes, behind what the file holds.
   *
   * All ranks of the file agree on it: the data of the ranks follows one another, in rank order.
   */
  struct Placement {
    //! The bytes of this rank.
    std::size_t size{0};
    //! The bytes of the ranks before it, which go in front of its own.
    std::size_t before{0};
    //! The bytes of all ranks together.
    std::size_t total{0};
    //! The most pieces a rank writes its bytes in.
    std::size_t rounds{0};
  };

  /**
   * @brief A file of all ranks of @p comm , or with @p rootOnly , of its rank 0 alone.
   *
   * A file that only takes data every rank holds alike -- the XML of an Xdmf or PVD output -- is
   * written by rank 0, and the others need not open it: on them, the operations do nothing.
   * A write of more than @p maxPiece bytes goes in pieces of at most that many. With
   * @p collective , the ranks write distributed data together (MPI_File_write_at_all), otherwise
   * each its own (MPI_File_write_at); see outputCollectiveBinary().
   */
  BinaryFile(MPI_Comm comm,
             bool rootOnly,
             std::size_t maxPiece = MaxPieceBytes,
             bool collective = true);
  /**
   * @brief Opens @p name for writing; unless @p append , from its start.
   *
   * With a @p backupStamp , an existing file is kept first, under a backup name with that time.
   */
  void openFile(const std::string& name,
                bool append,
                const std::optional<std::string>& backupStamp = std::nullopt);
  /// Writes data that every rank holds alike, by rank 0, behind the last write without an offset.
  /// Collective, unless rank 0 has the file alone.
  void writeGlobal(const void* data, std::size_t size);
  /// As writeGlobal(), but at `offset` bytes from the start of the file; the next write without an
  /// offset goes where it would have gone before.
  void writeGlobalAt(const void* data, std::size_t size, std::size_t offset);
  //! Adds the @p size bytes of every rank behind what the file holds, in rank order.
  void writeDistributed(const void* data, std::size_t size);
  /**
   * @brief Where the @p size bytes of this rank go when every rank adds its own.
   *
   * Collective: it takes what all ranks write.
   */
  [[nodiscard]] Placement place(std::size_t size) const;
  /**
   * @brief Writes the bytes of this rank as @p placement has it, behind the first @p end bytes of
   * the file.
   *
   * Collective if the file writes collectively; then every rank has to call it with the same
   * @p end and a placement of the same place() call.
   */
  void writeDistributedAt(const void* data, const Placement& placement, std::size_t end);
  //! The size of the file, as this rank sees it.
  [[nodiscard]] std::size_t size() const;
  /**
   * @brief The size of the file, the same on all ranks.
   *
   * Collective. When the ranks write independently, what a rank sees by itself may lack the data
   * of a rank that still writes, or hold some of a rank that went on to its next write already:
   * rank 0 asks the file, once all ranks are through with what they wrote before, for all of them.
   */
  [[nodiscard]] std::size_t sharedSize() const;
  /// Moves to the next multiple of `alignment` bytes, for writeGlobal(); distributed data goes
  /// behind the end of the file all the same.
  void align(std::size_t alignment);
  void closeFile();
  [[nodiscard]] bool rootOnly() const;

  private:
  MPI_Comm comm_{MPI_COMM_NULL};
  MPI_File file_{MPI_FILE_NULL};
  //! The name of the open file, for the messages of its errors
  std::string name_;
  bool rootOnly_{false};
  int rank_{0};
  std::size_t maxPiece_{MaxPieceBytes};
  bool collective_{true};
};

/// Carries out the binary writes of the plans of one output, one plan after the other.
/// WriteInstance holds it.
class BinaryWriter {
  public:
  /**
   * @brief A writer for the write plans of one output; @p runFiles as for Hdf5Writer.
   *
   * @p collective says how the ranks write distributed data, see BinaryFile; empty, the first
   * plan with distributed data chooses by the file system of its first such file: independently
   * on NFS, together elsewhere (see outputCollectiveBinary()).
   */
  explicit BinaryWriter(MPI_Comm comm,
                        RunFiles* runFiles = nullptr,
                        std::optional<bool> collective = outputCollectiveBinary());

  /**
   * @brief How the ranks write distributed data: together, or each its own; empty while the
   * choice is still to be made.
   */
  [[nodiscard]] std::optional<bool> collective() const;

  /**
   * @brief Starts the writes of one plan, @p writes being its binary writes in the order of the
   * plan.
   *
   * A file that takes no distributed data is opened by rank 0 alone (see BinaryFile). The files
   * that take data of a fixed layout are opened here, and the data that lacks a place yet is laid
   * out: before any data goes out, so that no rank waits in these collectives for one that still
   * writes. After the first plan, the writes of a fixed layout then take no collective operation
   * unless they write collectively (see outputCollectiveBinary()).
   */
  void beginWrite(const async::ExecInfo& info,
                  const std::vector<const instructions::BinaryWrite*>& writes);

  void write(const async::ExecInfo& info, const instructions::BinaryWrite& write);

  /**
   * @brief Ends the writes of one plan, keeping the files open that every plan writes (cf.
   * Hdf5Writer), and those of a fixed layout until finalize().
   */
  void endWrite();

  //! Closes every file that is still open.
  void finalize();

  private:
  /**
   * @brief Chooses how the ranks write distributed data, if that is still open, by the first
   * file of @p writes that takes such data. Collective: every rank has to write the same way.
   */
  void chooseCollective(const std::vector<const instructions::BinaryWrite*>& writes);

  //! The open file of @p write , which it opens first if it is not open yet.
  BinaryFile& openFor(const instructions::BinaryWrite& write);

  //! Writes distributed data whose layout the first plan fixed; see instructions::BinaryWrite.
  void writeFixed(const std::string& filename, const void* data, std::size_t size);

  /**
   * @brief Where @p filename ends: from ends_ where it is known there, from @p file otherwise.
   *
   * Collective where it asks the file; every rank keeps the same ends_, so all ranks ask, or none.
   */
  [[nodiscard]] std::size_t endOf(const std::string& filename, const BinaryFile& file) const;

  //! By name, so that every rank closes them in the same order: closing is collective.
  std::map<std::string, std::unique_ptr<BinaryFile>> openFiles_;
  std::set<std::string> distributedFiles_;
  /**
   * The files that took data of a fixed layout. They stay open until finalize(): closing and
   * opening them again would make every rank wait for the slowest one that still writes.
   */
  std::set<std::string> fixedFiles_;
  //! The files the current plan wrote, and those the plan before wrote.
  std::set<std::string> written_;
  std::set<std::string> writtenBefore_;
  /**
   * By file, where the data of the writes with a fixed layout goes, in the order a plan makes
   * them; the first plan fixes it. Every rank keeps the same, as every rank carries out the same
   * plans.
   */
  std::map<std::string, std::vector<BinaryFile::Placement>> placements_;
  //! By file, how many of these writes the current plan made so far.
  std::map<std::string, std::size_t> placementsMade_;
  /**
   * By file, its size, as far as the writes of this writer tell it without asking the file:
   * known from creating the file on as long as only distributed data went into it, which every
   * rank knows the size of after the write. A file stays in it when it is closed, for when a later
   * plan appends to it again.
   */
  std::map<std::string, std::size_t> ends_;
  MPI_Comm comm_{MPI_COMM_NULL};
  RunFiles* runFiles_{nullptr};
  std::optional<bool> collective_;
};
} // namespace seissol::io::writer::file

#endif // SEISSOL_SRC_CORE_IO_WRITER_FILE_BINARYWRITER_H_

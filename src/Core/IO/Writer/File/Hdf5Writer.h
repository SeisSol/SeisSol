// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_FILE_HDF5WRITER_H_
#define SEISSOL_SRC_CORE_IO_WRITER_FILE_HDF5WRITER_H_
#include "Core/IO/Writer/File/RunFiles.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"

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

/// An HDF5 file open for writing, by all ranks of a communicator together. Copies refer to the same
/// file, which only closeFile() closes. Writes go to the group or dataset opened last; openGroup()
/// creates a group that does not exist.
class Hdf5File {
  public:
  explicit Hdf5File(MPI_Comm comm);
  /**
   * @brief Opens @p name, or creates it if it does not exist yet.
   *
   * With @p fresh , the file is created in any case, replacing what is there; with a
   * @p backupStamp as well, what is there is kept first, under a backup name with that time.
   */
  void openFile(const std::string& name,
                bool fresh = false,
                const std::optional<std::string>& backupStamp = std::nullopt);
  void openGroup(const std::string& name);
  void openDataset(const std::string& name);
  void writeAttribute(const async::ExecInfo& info,
                      const std::string& name,
                      const std::shared_ptr<DataSource>& source);
  void writeData(const async::ExecInfo& info,
                 const std::string& name,
                 const std::shared_ptr<DataSource>& source,
                 const std::shared_ptr<datatype::Datatype>& targetType,
                 int compress);
  void writeLinkExternal(const std::string& name,
                         const std::string& targetFile,
                         const std::string& targetPath);
  void closeDataset();
  void closeGroup();
  //! Writes out what HDF5 holds of the file, so that it is complete on disk while it stays open.
  void flushFile() const;
  void closeFile();

  private:
  hid_t file_{-1};
  std::stack<hid_t> handles_; // TODO: have something more sophisticated than a single stack
  MPI_Comm comm_{MPI_COMM_NULL};
};

/// Carries out the HDF5 instructions of the plans of one output, one plan after the other.
/// WriteInstance holds it.
class Hdf5Writer {
  public:
  /**
   * @brief A writer for the write plans of one output, one after the other.
   *
   * @p runFiles is what the run has written so far, and is updated by the writes of the plans.
   * Without it, every file that exists is opened and appended to.
   */
  explicit Hdf5Writer(MPI_Comm comm, RunFiles* runFiles = nullptr);

  void writeAttribute(const async::ExecInfo& info, const instructions::Hdf5AttributeWrite& write);

  void writeData(const async::ExecInfo& info, const instructions::Hdf5DataWrite& write);

  void writeLinkExternal(const async::ExecInfo& info,
                         const instructions::Hdf5LinkExternalWrite& write);

  /**
   * @brief Ends the writes of one plan.
   *
   * A file this plan and the one before both wrote is one every plan writes (a time series, the
   * metadata of the steps): it stays open for the next plan, flushed. Opening it again for every
   * step is collective, and leaves each rank to read the metadata of the file once more. Any
   * other file is closed, as one a plan writes once (a snapshot, a checkpoint) has to be complete
   * once the plan is done.
   */
  void endWrite();

  //! Closes every file that is still open.
  void finalize();

  private:
  //! The file @p name , opened on first use.
  Hdf5File file(const std::string& name);

  //! By name, so that every rank closes them in the same order: closing is collective.
  std::map<std::string, Hdf5File> openFiles_;
  //! The files the current plan wrote, and those the plan before wrote.
  std::set<std::string> written_;
  std::set<std::string> writtenBefore_;
  MPI_Comm comm_{MPI_COMM_NULL};
  RunFiles* runFiles_{nullptr};
};
} // namespace seissol::io::writer::file

#endif // SEISSOL_SRC_CORE_IO_WRITER_FILE_HDF5WRITER_H_

// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_MANAGER_H_
#define SEISSOL_SRC_CORE_IO_MANAGER_H_

#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/IO/OutputContext.h"
#include "Core/IO/Writer/Writer.h"
#include "Core/Modules/Module.h"
#include "Core/Modules/Modules.h"
#include "Writer/Module/WriterModule.h"

#include <memory>
#include <vector>

namespace seissol::io {

/// The outputs of a run that go through the IO module, each a writer::module::WriterModule, and its
/// checkpoints. RunContext holds it.
class OutputManager : public seissol::Module {
  public:
  explicit OutputManager(OutputContext context);

  /// Starts an output, which writes at its interval until the run ends. Collective, and only before
  /// the simulation starts.
  void addOutput(const writer::ScheduledWriter& writer);

  // TODO: de-couple checkpoint loading/writing (forward the CheckpointManager)

  /// See instance::checkpoint::CheckpointManager::loadCheckpoint().
  double loadCheckpoint(const std::string& path);

  /// Starts to write checkpoints, every `interval` s of simulated time, of what is registered at
  /// the checkpoint manager by now. Collective, as addOutput().
  void setupCheckpoint(double interval);

  instance::checkpoint::CheckpointManager& getCheckpointManager();

  private:
  instance::checkpoint::CheckpointManager checkpointManager_;
  std::vector<std::unique_ptr<seissol::io::writer::module::WriterModule>> modules_;
  OutputContext context_;
};

} // namespace seissol::io

#endif // SEISSOL_SRC_CORE_IO_MANAGER_H_

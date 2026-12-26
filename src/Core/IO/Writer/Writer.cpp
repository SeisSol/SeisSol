// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Writer.h"

#include "Core/IO/Writer/File/AppendWriter.h"
#include "Core/IO/Writer/File/BinaryWriter.h"
#include "Core/IO/Writer/File/Hdf5Writer.h"
#include "Core/IO/Writer/File/RunFiles.h"
#include "Core/IO/Writer/Instructions/Binary.h"
#include "Core/IO/Writer/Instructions/FileAppend.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"
#include "Instructions/Instruction.h"

#include <algorithm>
#include <async/ExecInfo.h>
#include <cstddef>
#include <map>
#include <memory>
#include <mpi.h>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol::io::writer {

namespace {
//! @brief The HDF5 file that @p instruction writes to, if it does.
std::optional<std::string> hdf5File(const instructions::WriteInstruction& instruction) {
  if (const auto* data = dynamic_cast<const instructions::Hdf5DataWrite*>(&instruction)) {
    return data->location.file();
  }
  if (const auto* attribute = dynamic_cast<const instructions::Hdf5AttributeWrite*>(&instruction)) {
    return attribute->location.file();
  }
  if (const auto* link = dynamic_cast<const instructions::Hdf5LinkExternalWrite*>(&instruction)) {
    return link->location.file();
  }
  return std::nullopt;
}
} // namespace

WriteInstance::WriteInstance(MPI_Comm comm, file::RunFiles* runFiles)
    : hdf5_(comm, runFiles), binary_(comm, runFiles) {}

void WriteInstance::write(
    const async::ExecInfo& info,
    const std::vector<std::shared_ptr<instructions::WriteInstruction>>& plan) {
  // the binary writer sees all of its writes first: which files rank 0 writes alone, and what it
  // can open and lay out before any data goes out
  std::vector<const instructions::BinaryWrite*> binaryWrites;
  for (const auto& instruction : plan) {
    if (const auto* binary = dynamic_cast<const instructions::BinaryWrite*>(instruction.get());
        binary != nullptr) {
      binaryWrites.push_back(binary);
    }
  }
  binary_.beginWrite(info, binaryWrites);
  for (const auto& instruction : plan) {
    write(info, instruction);
  }
  hdf5_.endWrite();
  binary_.endWrite();
}

void WriteInstance::write(const async::ExecInfo& info,
                          const std::shared_ptr<instructions::WriteInstruction>& instruction) {
  if (dynamic_cast<instructions::Hdf5DataWrite*>(instruction.get()) != nullptr) {
    hdf5_.writeData(info, *dynamic_cast<instructions::Hdf5DataWrite*>(instruction.get()));
  }
  if (dynamic_cast<instructions::Hdf5AttributeWrite*>(instruction.get()) != nullptr) {
    hdf5_.writeAttribute(info, *dynamic_cast<instructions::Hdf5AttributeWrite*>(instruction.get()));
  }
  if (dynamic_cast<instructions::Hdf5LinkExternalWrite*>(instruction.get()) != nullptr) {
    hdf5_.writeLinkExternal(info,
                            *dynamic_cast<instructions::Hdf5LinkExternalWrite*>(instruction.get()));
  }
  if (dynamic_cast<instructions::BinaryWrite*>(instruction.get()) != nullptr) {
    binary_.write(info, *dynamic_cast<instructions::BinaryWrite*>(instruction.get()));
  }
  if (const auto* append = dynamic_cast<instructions::FileAppendWrite*>(instruction.get());
      append != nullptr) {
    file::AppendWriter::write(info, *append);
  }
}

void WriteInstance::close() {
  hdf5_.finalize();
  binary_.finalize();
}

Writer::Writer() = default;

Writer::Writer(const std::string& data) {
  const YAML::Node plan = YAML::Load(data);
  for (const YAML::Node& instruction : plan) {
    instructions_.push_back(instructions::WriteInstruction::deserialize(instruction));
  }
}

void Writer::addInstruction(const std::shared_ptr<instructions::WriteInstruction>& instruction) {
  instructions_.push_back(instruction);
}

std::string Writer::serialize() {
  std::stringstream sstr;
  {
    YAML::Emitter output(sstr);
    output << YAML::BeginSeq;
    for (const auto& instruction : instructions_) {
      output << instruction->serialize();
    }
    output << YAML::EndSeq;
  }
  return sstr.str();
}

void Writer::write(const async::ExecInfo& info, WriteInstance& instance) const {
  instance.write(info, instructions_);
}

const std::vector<std::shared_ptr<instructions::WriteInstruction>>&
    Writer::getInstructions() const {
  return instructions_;
}

std::vector<std::string> Writer::hdf5Files() const {
  std::vector<std::string> files;
  std::set<std::string> seen;
  for (const auto& instruction : instructions_) {
    const auto file = hdf5File(*instruction);
    if (file.has_value() && seen.insert(file.value()).second) {
      files.push_back(file.value());
    }
  }
  return files;
}

std::vector<PlannedFile> Writer::files() const {
  std::vector<PlannedFile> files;
  std::map<std::string, std::size_t> places;
  const auto add = [&](const std::string& name) -> PlannedFile& {
    const auto [place, isNew] = places.try_emplace(name, files.size());
    if (isNew) {
      files.push_back(PlannedFile{.name = name, .datasets = {}});
    }
    return files[place->second];
  };
  for (const auto& instruction : instructions_) {
    if (const auto* binary = dynamic_cast<const instructions::BinaryWrite*>(instruction.get());
        binary != nullptr) {
      auto& datasets = add(binary->filename).datasets;
      if (!binary->dataset.empty() &&
          std::ranges::find(datasets, binary->dataset) == datasets.end()) {
        datasets.push_back(binary->dataset);
      }
    } else if (const auto file = hdf5File(*instruction); file.has_value()) {
      add(file.value());
    }
  }
  return files;
}

} // namespace seissol::io::writer

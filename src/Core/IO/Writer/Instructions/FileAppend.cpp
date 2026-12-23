// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "FileAppend.h"

#include "Data.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <memory>
#include <string_view>
#include <utility>
#include <utils/logger.h>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol::io::writer {

namespace {
// a record is the length of the file name, the name, the length of the data, and the data
using Length = std::uint64_t;

// enough for the records of a few receivers, so that the memory need not grow at first
constexpr std::size_t InitialCapacity = 4096;

void appendLength(std::vector<char>& bytes, std::size_t length) {
  const auto value = static_cast<Length>(length);
  const auto* raw = reinterpret_cast<const char*>(&value);
  bytes.insert(bytes.end(), raw, raw + sizeof(Length));
}

// the next piece of a record, of a length that precedes it; fails if the records end before it
std::string_view takePiece(const char* data, std::size_t size, std::size_t& position) {
  Length length = 0;
  if (size - position < sizeof(Length)) {
    logError() << "The records to append to files are cut off at byte" << position << "of" << size
               << ".";
  }
  std::memcpy(&length, data + position, sizeof(Length));
  position += sizeof(Length);
  if (size - position < length) {
    logError() << "The records to append to files are cut off at byte" << position << "of" << size
               << ", in a piece of" << length << "bytes.";
  }
  const std::string_view piece(data + position, static_cast<std::size_t>(length));
  position += static_cast<std::size_t>(length);
  return piece;
}
} // namespace

FileRecords::FileRecords() { bytes_.reserve(InitialCapacity); }

void FileRecords::add(std::string_view file, std::string_view data) {
  appendLength(bytes_, file.size());
  bytes_.insert(bytes_.end(), file.begin(), file.end());
  appendLength(bytes_, data.size());
  bytes_.insert(bytes_.end(), data.begin(), data.end());
}

void FileRecords::clear() { bytes_.clear(); }

const char* FileRecords::data() const { return bytes_.data(); }

std::size_t FileRecords::size() const { return bytes_.size(); }

void FileRecords::forEach(const char* data,
                          std::size_t size,
                          const std::function<void(std::string_view, std::string_view)>& visit) {
  std::size_t position = 0;
  while (position < size) {
    const auto file = takePiece(data, size, position);
    const auto content = takePiece(data, size, position);
    std::invoke(visit, file, content);
  }
}

namespace instructions {

YAML::Node FileAppendWrite::serialize() {
  YAML::Node node;
  node["source"] = dataSource->serialize();
  node["writer"] = "file-append";
  return node;
}

FileAppendWrite::FileAppendWrite(std::shared_ptr<writer::DataSource> dataSource)
    : dataSource(std::move(dataSource)) {}

FileAppendWrite::FileAppendWrite(YAML::Node node)
    : dataSource(writer::DataSource::deserialize(node["source"])) {}

std::vector<std::shared_ptr<DataSource>> FileAppendWrite::dataSources() { return {dataSource}; }

std::shared_ptr<FileAppendWrite> FileAppendWrite::create(const FileRecords& records) {
  return std::make_shared<FileAppendWrite>(WriteBuffer::create(records.data(), records.size()));
}

} // namespace instructions

} // namespace seissol::io::writer

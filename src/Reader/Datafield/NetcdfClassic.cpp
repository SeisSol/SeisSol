// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "NetcdfClassic.h"

#include "GridFile.h"
#include "Interpolation.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <ios>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace seissol::reader::datafield {
namespace {

/// The types of the numbers in a file, by the codes of the format; from UByte on in version 5 only.
enum class Type : std::uint8_t {
  Byte = 1,
  Char = 2,
  Short = 3,
  Int = 4,
  Float = 5,
  Double = 6,
  UByte = 7,
  UShort = 8,
  UInt = 9,
  Int64 = 10,
  UInt64 = 11,
};

/// The bytes of a number of the type.
std::size_t sizeOf(Type type) {
  switch (type) {
  case Type::Byte:
  case Type::Char:
  case Type::UByte:
    return 1;
  case Type::Short:
  case Type::UShort:
    return 2;
  case Type::Int:
  case Type::UInt:
  case Type::Float:
    return 4;
  case Type::Double:
  case Type::Int64:
  case Type::UInt64:
    return 8;
  }
  throw std::runtime_error("the file has a type that the format does not know");
}

/// The sum and the product of sizes that a file claims to have.
std::uint64_t plus(std::uint64_t a, std::uint64_t b) {
  if (b > std::numeric_limits<std::uint64_t>::max() - a) {
    throw std::runtime_error("the file has a variable larger than any file");
  }
  return a + b;
}
std::uint64_t times(std::uint64_t a, std::uint64_t b) {
  if (a != 0 && b > std::numeric_limits<std::uint64_t>::max() / a) {
    throw std::runtime_error("the file has a variable larger than any file");
  }
  return a * b;
}

/// The number of type T whose bytes, big endian, start at `bytes` (without std::bit_cast, which
/// NVHPC 24 does not have).
template <typename T>
T numberAt(const char* bytes) {
  using Bits = std::conditional_t<
      sizeof(T) == 8,
      std::uint64_t,
      std::conditional_t<sizeof(T) == 4,
                         std::uint32_t,
                         std::conditional_t<sizeof(T) == 2, std::uint16_t, std::uint8_t>>>;
  std::uint64_t bits = 0;
  for (std::size_t i = 0; i < sizeof(T); ++i) {
    bits = (bits << 8U) | static_cast<unsigned char>(bytes[i]);
  }
  const auto same = static_cast<Bits>(bits);
  T number{};
  std::memcpy(&number, &same, sizeof(T));
  return number;
}

/// Gives the `count` numbers at `values`, big endian as the file has them, the order of the
/// machine.
template <typename T>
void toMachineOrder(T* values, std::size_t count) {
  if constexpr (std::endian::native != std::endian::big) {
    for (std::size_t i = 0; i < count; ++i) {
      values[i] = numberAt<T>(reinterpret_cast<const char*>(values + i));
    }
  }
}

/// The `count` numbers of type T whose bytes, as the file has them, start at `bytes`.
template <typename T>
std::vector<double> toDoubles(const char* bytes, std::size_t count) {
  std::vector<double> numbers(count);
  for (std::size_t i = 0; i < count; ++i) {
    numbers[i] = static_cast<double>(numberAt<T>(bytes + i * sizeof(T)));
  }
  return numbers;
}

/// A file, read from its start on, or anywhere.
class Input {
  public:
  explicit Input(const std::string& path) : stream_(path, std::ios::binary | std::ios::ate) {
    if (!stream_) {
      throw std::runtime_error("the file cannot be read");
    }
    size_ = static_cast<std::uint64_t>(stream_.tellg());
    stream_.seekg(0);
  }

  [[nodiscard]] std::uint64_t size() const { return size_; }

  /// The next `count` bytes into `bytes`.
  void next(char* bytes, std::uint64_t count) {
    if (count > size_ - at_ || !stream_.read(bytes, static_cast<std::streamsize>(count))) {
      throw std::runtime_error("the file ends in the middle of its header");
    }
    at_ += count;
  }

  /// Leaves out the next `count` bytes.
  void skip(std::uint64_t count) {
    if (count > size_ - at_) {
      throw std::runtime_error("the file ends in the middle of its header");
    }
    at_ += count;
    stream_.seekg(static_cast<std::streamoff>(at_));
  }

  /// Reads the `count` bytes from `from` on into `bytes`; whether the file has them.
  bool read(std::uint64_t from, std::uint64_t count, char* bytes) {
    stream_.clear();
    stream_.seekg(static_cast<std::streamoff>(from));
    stream_.read(bytes, static_cast<std::streamsize>(count));
    return stream_.good();
  }

  private:
  std::ifstream stream_;
  std::uint64_t size_{0};
  std::uint64_t at_{0};
};

struct Dimension {
  std::string name;
  std::uint64_t length{0};
};

struct Variable {
  std::string name;
  /// the positions of its dimensions among those of the file, the slowest first
  std::vector<std::size_t> dimensions;
  /// the texts that describe it (Texts)
  std::map<std::string, std::string> texts;
  Type type{Type::Byte};
  /// where its values start
  std::uint64_t begin{0};
  /// whether its first dimension is that of the records
  bool inRecords{false};
  /// the bytes of its values at a node of its first dimension
  std::uint64_t nodeSize{0};
};

/// The attributes that a grid file is asked for.
constexpr std::array<std::string_view, 3> Texts = {"units", "positive", "standard_name"};

struct Header {
  std::vector<Dimension> dimensions;
  std::vector<Variable> variables;
  /// how far the values of a variable are apart from one record to the next, in bytes
  std::uint64_t recordSize{0};
};

/// Reads the header, whose sizes have 32 bits, or 64 in version 5.
class HeaderReader {
  public:
  explicit HeaderReader(Input& input) : input_(input) {}

  Header read() {
    std::array<char, 4> magic{};
    input_.next(magic.data(), magic.size());
    version_ = static_cast<unsigned char>(magic[3]);
    const std::uint64_t records = size();
    // as many as fit into the file, for one that was written as a stream
    const bool streamed = records == (version_ == 5 ? ~std::uint64_t{0} : 0xffffffffULL);

    Header header;
    std::optional<std::size_t> recordDimension;
    for (std::uint64_t left = list(10); left > 0; --left) {
      Dimension dimension;
      dimension.name = name();
      dimension.length = size();
      if (dimension.length == 0) {
        if (recordDimension.has_value()) {
          throw std::runtime_error("the file has two unlimited dimensions");
        }
        recordDimension = header.dimensions.size();
      }
      header.dimensions.push_back(std::move(dimension));
    }
    attributes(nullptr);
    for (std::uint64_t left = list(11); left > 0; --left) {
      header.variables.push_back(variable(header.dimensions, recordDimension));
    }
    layOut(header, recordDimension, streamed ? std::nullopt : std::optional(records));
    return header;
  }

  private:
  template <typename T>
  T number() {
    std::array<char, sizeof(T)> bytes{};
    input_.next(bytes.data(), bytes.size());
    return numberAt<T>(bytes.data());
  }

  std::uint64_t size() { return version_ == 5 ? number<std::uint64_t>() : number<std::uint32_t>(); }

  /// The number of entries of a list, whose tag is `tag`; it has no tag if it is empty.
  std::uint64_t list(std::uint32_t tag) {
    const auto found = number<std::uint32_t>();
    const std::uint64_t entries = size();
    if (found != tag && (found != 0 || entries != 0)) {
      throw std::runtime_error("the file has a header that is not of the format");
    }
    return entries;
  }

  /// Leaves out what fills `count` bytes up to a multiple of four.
  void fill(std::uint64_t count) { input_.skip((4 - count % 4) % 4); }

  std::string text(std::uint64_t count) {
    // far more than a name or a unit has, so that a broken file does not ask for all memory
    if (count > 65536) {
      throw std::runtime_error("the file has a header that is not of the format");
    }
    std::string found(static_cast<std::size_t>(count), '\0');
    input_.next(found.data(), count);
    fill(count);
    return found;
  }

  std::string name() { return text(size()); }

  Type type() {
    const auto code = number<std::uint32_t>();
    if (code < static_cast<std::uint32_t>(Type::Byte) ||
        code > static_cast<std::uint32_t>(Type::UInt64)) {
      throw std::runtime_error("the file has a type that the format does not know");
    }
    return static_cast<Type>(code);
  }

  /// The attributes of the file or of a variable, of which `texts` gets those of Texts.
  void attributes(std::map<std::string, std::string>* texts) {
    for (std::uint64_t left = list(12); left > 0; --left) {
      const std::string attribute = name();
      const Type kind = type();
      const std::uint64_t count = size();
      if (texts != nullptr && kind == Type::Char &&
          std::ranges::find(Texts, attribute) != Texts.end()) {
        // up to the zero that some programs end a text with
        const std::string value = text(count);
        (*texts)[attribute] = value.substr(0, value.find('\0'));
      } else {
        const std::uint64_t bytes = times(count, sizeOf(kind));
        input_.skip(bytes);
        fill(bytes);
      }
    }
  }

  Variable variable(const std::vector<Dimension>& dimensions,
                    const std::optional<std::size_t>& recordDimension) {
    Variable found;
    found.name = name();
    for (std::uint64_t left = size(); left > 0; --left) {
      const std::uint64_t dimension = size();
      const bool records = recordDimension == dimension;
      if (dimension >= dimensions.size() || (records && !found.dimensions.empty())) {
        throw std::runtime_error("the file has a header that is not of the format");
      }
      found.inRecords = found.inRecords || records;
      found.dimensions.push_back(static_cast<std::size_t>(dimension));
    }
    attributes(&found.texts);
    found.type = type();
    // the size that follows does not hold for a large variable of versions 1 and 2
    static_cast<void>(size());
    found.begin = version_ == 1 ? number<std::uint32_t>() : number<std::uint64_t>();
    found.nodeSize = sizeOf(found.type);
    for (std::size_t d = 1; d < found.dimensions.size(); ++d) {
      found.nodeSize = times(found.nodeSize, dimensions[found.dimensions[d]].length);
    }
    return found;
  }

  /// The size of a record of `header`, and the number of records: `records`, or, without, those
  /// that fit into the file.
  void layOut(Header& header,
              const std::optional<std::size_t>& recordDimension,
              const std::optional<std::uint64_t>& records) const {
    if (!recordDimension.has_value()) {
      return;
    }
    // each variable fills its part up to a multiple of four bytes, unless it is the only one
    std::uint64_t first = input_.size();
    std::uint64_t last = 0;
    std::uint64_t lastSize = 0;
    for (const auto& variable : header.variables) {
      if (variable.inRecords) {
        lastSize = variable.nodeSize;
        last = times((lastSize - 1) / 4 + 1, 4);
        header.recordSize = plus(header.recordSize, last);
        first = std::min(first, variable.begin);
      }
    }
    if (header.recordSize == last) {
      header.recordSize = lastSize;
    }
    header.dimensions[*recordDimension].length =
        records.value_or(header.recordSize == 0 ? 0 : (input_.size() - first) / header.recordSize);
  }

  Input& input_;
  unsigned version_{0};
};

class ClassicVariable final : public GridVariable {
  public:
  ClassicVariable(std::unique_ptr<Input> input, Header header, std::size_t index)
      : input_(std::move(input)), header_(std::move(header)), index_(index) {
    const Variable& variable = header_.variables[index_];
    std::vector<std::size_t> shape;
    shape.reserve(variable.dimensions.size());
    for (const std::size_t dimension : variable.dimensions) {
      shape.push_back(static_cast<std::size_t>(header_.dimensions[dimension].length));
    }
    std::optional<ElementType> element;
    if (variable.type == Type::Float) {
      element = ElementType::Float;
    } else if (variable.type == Type::Double) {
      element = ElementType::Double;
    }
    describe(std::move(shape), element, {});
    if (!complete(variable)) {
      throw std::runtime_error("the file ends before the values of the variable " + variable.name +
                               " do");
    }
  }

  // every dimension has a name, whatever the name of the variable
  [[nodiscard]] bool isScale() const override { return false; }

  [[nodiscard]] FileDimension dimension(std::size_t index) const override {
    const std::size_t id = header_.variables[index_].dimensions[index];
    FileDimension found;
    found.scaled = true;
    found.info.dimension = header_.dimensions[id].name;
    const auto coordinates = std::ranges::find_if(header_.variables, [&](const Variable& variable) {
      return variable.name == found.info.dimension &&
             variable.dimensions == std::vector<std::size_t>{id};
    });
    if (coordinates == header_.variables.end()) {
      return found;
    }
    const auto textOf = [&](const std::string& name) {
      const auto text = coordinates->texts.find(name);
      return text == coordinates->texts.end() ? std::string() : text->second;
    };
    found.info.units = textOf("units");
    found.info.positive = textOf("positive");
    found.info.standardName = textOf("standard_name");
    auto numbers = numbersOf(*coordinates);
    found.unreadable = !numbers.has_value();
    found.coordinates = std::move(numbers).value_or(std::vector<double>());
    return found;
  }

  [[nodiscard]] bool read(std::size_t first, std::size_t count, void* values) const override {
    const Variable& variable = header_.variables[index_];
    if (!bytesOf(variable, first, count, static_cast<char*>(values))) {
      return false;
    }
    const auto numbers =
        static_cast<std::size_t>(count * variable.nodeSize / sizeOf(variable.type));
    if (elementType() == ElementType::Float) {
      toMachineOrder(static_cast<float*>(values), numbers);
    } else {
      toMachineOrder(static_cast<double*>(values), numbers);
    }
    return true;
  }

  private:
  /// The number of nodes along the first dimension of a variable; one for a single value.
  [[nodiscard]] std::uint64_t nodesOf(const Variable& variable) const {
    return variable.dimensions.empty() ? 1 : header_.dimensions[variable.dimensions.front()].length;
  }

  /// Whether the file has all values of the variable.
  [[nodiscard]] bool complete(const Variable& variable) const {
    const std::uint64_t nodes = nodesOf(variable);
    if (nodes == 0) {
      return true;
    }
    const std::uint64_t step = variable.inRecords ? header_.recordSize : variable.nodeSize;
    if (variable.begin > input_->size() || variable.nodeSize > input_->size() - variable.begin) {
      return false;
    }
    // from the first node to the last one
    const std::uint64_t left = input_->size() - variable.begin - variable.nodeSize;
    return nodes - 1 <= left / step;
  }

  /// The values of the nodes [first, first + count) of the first dimension of `variable`, as the
  /// file has them, into `bytes`; whether it has them.
  [[nodiscard]] bool bytesOf(const Variable& variable,
                             std::uint64_t first,
                             std::uint64_t count,
                             char* bytes) const {
    if (!complete(variable) || first + count > nodesOf(variable)) {
      return false;
    }
    if (!variable.inRecords) {
      return input_->read(
          variable.begin + first * variable.nodeSize, count * variable.nodeSize, bytes);
    }
    for (std::uint64_t k = 0; k < count; ++k) {
      if (!input_->read(variable.begin + (first + k) * header_.recordSize,
                        variable.nodeSize,
                        bytes + k * variable.nodeSize)) {
        return false;
      }
    }
    return true;
  }

  /// The values of `variable`; nothing for a text.
  [[nodiscard]] std::optional<std::vector<double>> numbersOf(const Variable& variable) const {
    if (!complete(variable)) {
      return std::nullopt;
    }
    const auto nodes = static_cast<std::size_t>(nodesOf(variable));
    std::vector<char> bytes(nodes * static_cast<std::size_t>(variable.nodeSize));
    if (!bytesOf(variable, 0, nodes, bytes.data())) {
      return std::nullopt;
    }
    switch (variable.type) {
    case Type::Char:
      return std::nullopt;
    case Type::Byte:
      return toDoubles<std::int8_t>(bytes.data(), nodes);
    case Type::UByte:
      return toDoubles<std::uint8_t>(bytes.data(), nodes);
    case Type::Short:
      return toDoubles<std::int16_t>(bytes.data(), nodes);
    case Type::UShort:
      return toDoubles<std::uint16_t>(bytes.data(), nodes);
    case Type::Int:
      return toDoubles<std::int32_t>(bytes.data(), nodes);
    case Type::UInt:
      return toDoubles<std::uint32_t>(bytes.data(), nodes);
    case Type::Int64:
      return toDoubles<std::int64_t>(bytes.data(), nodes);
    case Type::UInt64:
      return toDoubles<std::uint64_t>(bytes.data(), nodes);
    case Type::Float:
      return toDoubles<float>(bytes.data(), nodes);
    case Type::Double:
      return toDoubles<double>(bytes.data(), nodes);
    }
    return std::nullopt;
  }

  // read at any place, which moves the position in the file
  std::unique_ptr<Input> input_;
  Header header_;
  std::size_t index_;
};

} // namespace

bool isClassicNetcdf(std::string_view start) {
  return start.size() > 3 && start.starts_with("CDF") &&
         (start[3] == 1 || start[3] == 2 || start[3] == 5);
}

std::unique_ptr<GridVariable> openClassicNetcdf(const std::string& path, const std::string& name) {
  auto input = std::make_unique<Input>(path);
  auto header = HeaderReader(*input).read();
  const auto variable = std::ranges::find(header.variables, name, &Variable::name);
  if (variable == header.variables.end()) {
    throw std::runtime_error("the file has no variable " + name);
  }
  const auto index = static_cast<std::size_t>(variable - header.variables.begin());
  return std::make_unique<ClassicVariable>(std::move(input), std::move(header), index);
}

} // namespace seissol::reader::datafield

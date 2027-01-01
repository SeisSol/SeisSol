// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_DATATYPE_DATATYPE_H_
#define SEISSOL_SRC_CORE_IO_DATATYPE_DATATYPE_H_

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol::io::datatype {

class Datatype;

/// What Datatype::unwrap() splits a type into: the type of an element, and the extents of the array
/// of them (none for a type that is no array).
class Array {
  public:
  Array(std::shared_ptr<Datatype> type, const std::vector<std::size_t>& dimensions);

  private:
  std::shared_ptr<Datatype> type_;
  std::vector<std::size_t> dimensions_;
};

/// The type of values to write or read, known at run time: its size in bytes, its description in
/// YAML, which takes it to the executor with the write plan, and a value as text, for XML and CSV
/// files. inferDatatype() makes it from a C++ type; convertToHdf5() and convertToMPI() give its
/// counterparts.
class Datatype : public std::enable_shared_from_this<Datatype> {
  public:
  virtual ~Datatype();
  [[nodiscard]] virtual std::size_t size() const = 0;
  [[nodiscard]] virtual YAML::Node serialize() const = 0;
  virtual Array unwrap(std::size_t maxDimensions);
  /// The value at `data`, which need not be aligned, as text; empty for arrays and structs.
  virtual std::string toStringRaw(const void* data) const = 0;
  /// The bytes of the value that `str` reads as; nothing for arrays and structs. Text that does not
  /// fit the type goes unnoticed.
  [[nodiscard]] virtual std::optional<std::vector<uint8_t>>
      fromStringRaw(const std::string& str) const = 0;

  template <typename T>
  std::string toString(const T& data) const {
    return toStringRaw(&data);
  }
  template <typename T>
  std::optional<T> fromString(const std::string& str) const {
    const auto result = fromStringRaw(str);
    if (result.has_value()) {
      const auto* dataRaw = result.value().data();
      const T* data = reinterpret_cast<const T*>(dataRaw);
      return std::make_optional<T>(*data);
    } else {
      return std::optional<T>();
    }
  }
  static std::shared_ptr<Datatype> deserialize(YAML::Node node);
};

/// Bytes whose meaning is not known: what inferDatatype() makes of a C++ type it has no rule for.
/// As text, they are digits of Base64 that start with the lowest bits of three bytes, not with the
/// highest as in RFC 4648.
class OpaqueDatatype : public Datatype {
  public:
  explicit OpaqueDatatype(std::size_t size);

  explicit OpaqueDatatype(YAML::Node node);

  [[nodiscard]] std::size_t size() const override;

  [[nodiscard]] YAML::Node serialize() const override;

  std::string toStringRaw(const void* data) const override;
  [[nodiscard]] std::optional<std::vector<uint8_t>>
      fromStringRaw(const std::string& str) const override;

  private:
  std::size_t sizeP_;
};

/// Text in a field of a fixed number of bytes; a shorter one is padded with zeros, which are not
/// part of it.
class StringDatatype : public Datatype {
  public:
  explicit StringDatatype(std::size_t size);

  explicit StringDatatype(YAML::Node node);

  [[nodiscard]] std::size_t size() const override;

  [[nodiscard]] YAML::Node serialize() const override;

  std::string toStringRaw(const void* data) const override;
  [[nodiscard]] std::optional<std::vector<uint8_t>>
      fromStringRaw(const std::string& str) const override;

  private:
  std::size_t sizeP_;
};

/// A number in IEEE single precision; as text, it has the digits it takes to read the same value
/// back.
class F32Datatype : public Datatype {
  public:
  [[nodiscard]] std::size_t size() const override;

  [[nodiscard]] YAML::Node serialize() const override;

  std::string toStringRaw(const void* data) const override;
  [[nodiscard]] std::optional<std::vector<uint8_t>>
      fromStringRaw(const std::string& str) const override;
};

/// A number in IEEE double precision; as text, it has the digits it takes to read the same value
/// back.
class F64Datatype : public Datatype {
  public:
  [[nodiscard]] std::size_t size() const override;

  [[nodiscard]] YAML::Node serialize() const override;

  std::string toStringRaw(const void* data) const override;
  [[nodiscard]] std::optional<std::vector<uint8_t>>
      fromStringRaw(const std::string& str) const override;
};

/// A number in the extended precision of the x87. inferDatatype() makes it of `long double`, which
/// has that precision on x86 only; size() counts the ten bytes of the number, not the padding
/// behind them.
class F80Datatype : public Datatype {
  public:
  [[nodiscard]] std::size_t size() const override;

  [[nodiscard]] YAML::Node serialize() const override;

  std::string toStringRaw(const void* data) const override;
  [[nodiscard]] std::optional<std::vector<uint8_t>>
      fromStringRaw(const std::string& str) const override;
};

/// An integer of a given number of bytes, with or without a sign. As text, one of a single byte is
/// written as a character.
class IntegerDatatype : public Datatype {
  public:
  IntegerDatatype(std::size_t size, bool sign);

  explicit IntegerDatatype(YAML::Node node);

  [[nodiscard]] std::size_t size() const override;

  [[nodiscard]] bool sign() const;

  [[nodiscard]] YAML::Node serialize() const override;

  std::string toStringRaw(const void* data) const override;
  [[nodiscard]] std::optional<std::vector<uint8_t>>
      fromStringRaw(const std::string& str) const override;

  private:
  std::size_t sizeP_;
  bool signP_;
};

/// A fixed number of values of one type per entry, such as what a cell holds of a variable in a
/// checkpoint. The dimensions start with the outermost; the last one runs fastest.
class ArrayDatatype : public Datatype {
  public:
  ArrayDatatype(std::shared_ptr<Datatype> base, const std::vector<std::size_t>& dimensions);

  explicit ArrayDatatype(YAML::Node node);

  [[nodiscard]] std::size_t size() const override;

  Array unwrap(std::size_t maxDimensions) override;

  [[nodiscard]] const std::vector<std::size_t>& dimensions() const;

  [[nodiscard]] std::shared_ptr<Datatype> base() const;

  [[nodiscard]] YAML::Node serialize() const override;

  std::string toStringRaw(const void* data) const override;
  [[nodiscard]] std::optional<std::vector<uint8_t>>
      fromStringRaw(const std::string& str) const override;

  private:
  std::shared_ptr<Datatype> baseP_;
  std::vector<std::size_t> dimensionsP_;
};

/// Named values of any types at fixed places of an entry: the members of a C++ struct, or the
/// columns of a row. Bytes between and behind them may belong to none.
class StructDatatype : public Datatype {
  public:
  /// A member: its name, which is also the one in the file, its distance from the start of the
  /// entry in bytes, and its type.
  struct MemberInfo {
    std::string name;
    std::size_t offset{};
    std::shared_ptr<Datatype> datatype;
  };

  explicit StructDatatype(const std::vector<MemberInfo>& members);

  StructDatatype(const std::vector<MemberInfo>& members, std::size_t size);

  explicit StructDatatype(YAML::Node node);

  [[nodiscard]] std::size_t size() const override;

  [[nodiscard]] const std::vector<MemberInfo>& members() const;

  [[nodiscard]] YAML::Node serialize() const override;

  std::string toStringRaw(const void* data) const override;
  [[nodiscard]] std::optional<std::vector<uint8_t>>
      fromStringRaw(const std::string& str) const override;

  private:
  static std::size_t minSize(const std::vector<MemberInfo>& members);

  std::size_t sizeP_;
  std::vector<MemberInfo> membersP_;
};

} // namespace seissol::io::datatype

#endif // SEISSOL_SRC_CORE_IO_DATATYPE_DATATYPE_H_

// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Datatype.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace {
std::vector<seissol::io::datatype::StructDatatype::MemberInfo>
    deserializeMemberInfo(const YAML::Node& members) {
  std::vector<seissol::io::datatype::StructDatatype::MemberInfo> memberInfo;
  for (YAML::Node member : members) {
    seissol::io::datatype::StructDatatype::MemberInfo info;
    info.name = member["name"].as<std::string>();
    info.offset = member["offset"].as<std::size_t>();
    info.datatype = seissol::io::datatype::Datatype::deserialize(member["datatype"]);
    memberInfo.push_back(info);
  }
  return memberInfo;
}

const std::string Base64 = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
const std::string Base64Pad = "=";

/*
computed by

inv = [0] * 256
for i,c in enumerate("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"):
    inv[ord(c)] = i

*/

const std::array<int, 256> FromBase64 = {
    0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
    0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  62, 0,  0,  0,  63,
    52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 0,  0,  0,  0,  0,  0,  0,  0,  1,  2,  3,  4,  5,  6,
    7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 0,  0,  0,  0,  0,
    0,  26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48,
    49, 50, 51, 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
    0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
    0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
    0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
    0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
    0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0};

template <int32_t Count>
void base64Convert(std::ostringstream& sstr,
                   uint32_t dataPtr1,
                   uint32_t dataPtr2,
                   uint32_t dataPtr3) {
  const uint32_t data = dataPtr1 | (dataPtr2 << 8U) | (dataPtr3 << 16U);
  if constexpr (Count > 0) {
    const auto data1 = data & 0x3fU;
    sstr << Base64[data1];
  }
  if constexpr (Count > 1) {
    const auto data2 = (data >> 6U) & 0x3fU;
    sstr << Base64[data2];
  }
  if constexpr (Count > 2) {
    const auto data3 = (data >> 12U) & 0x3fU;
    sstr << Base64[data3];
  }
  if constexpr (Count > 3) {
    const auto data4 = (data >> 18U) & 0x3fU;
    sstr << Base64[data4];
  }
}

template <int Count>
void base64Revert(const std::string& idata, std::size_t ipos, uint8_t* odata, std::size_t opos) {
  const uint32_t idata1 = FromBase64[idata[ipos]];
  const uint32_t idata2 = FromBase64[idata[ipos + 1]];
  const uint32_t idata3 = FromBase64[idata[ipos + 2]];
  const uint32_t idata4 = FromBase64[idata[ipos + 3]];
  const uint32_t idataNumber = idata1 | (idata2 << 6U) | (idata3 << 12U) | (idata4 << 18U);
  if constexpr (Count > 0) {
    const auto data = idataNumber & 0xffU;
    odata[opos] = data;
  }
  if constexpr (Count > 1) {
    const auto data = (idataNumber >> 8U) & 0xffU;
    odata[opos + 1] = data;
  }
  if constexpr (Count > 2) {
    const auto data = (idataNumber >> 16U) & 0xffU;
    odata[opos + 2] = data;
  }
}

/**
 * @brief The value of type T at @p data , which need not be aligned to T: the members of a record
 * of a compound type lie packed.
 */
template <typename T>
T loadUnaligned(const void* data) {
  T value{};
  std::memcpy(&value, data, sizeof(T));
  return value;
}

template <typename T>
std::string toStringRawPrimitive(const void* data, int precision) {
  const auto value = loadUnaligned<T>(data);
  std::ostringstream sstr;
  sstr << std::setprecision(precision) << value;
  return sstr.str();
}

/**
 * @brief A floating-point value as the shortest of the usual widths that reads back as the same
 * value: digits10 significant digits where they suffice, which keeps 0.1 as "0.1", and
 * max_digits10 otherwise.
 */
template <typename T>
std::string toStringRawExact(const void* data) {
  const auto value = loadUnaligned<T>(data);
  std::ostringstream shortForm;
  shortForm << std::setprecision(std::numeric_limits<T>::digits10) << value;
  std::istringstream readBack(shortForm.str());
  T parsed{};
  readBack >> parsed;
  if (!readBack.fail() && parsed == value) {
    return shortForm.str();
  }
  std::ostringstream longForm;
  longForm << std::setprecision(std::numeric_limits<T>::max_digits10) << value;
  return longForm.str();
}

template <typename T>
std::optional<std::vector<uint8_t>> fromStringRawPrimitive(const std::string& str) {
  std::istringstream sstr(str);
  T value;
  sstr >> value;
  std::vector<uint8_t> data(sizeof(T));
  const auto* valuePtr = reinterpret_cast<const uint8_t*>(&value);
  std::copy_n(valuePtr, sizeof(T), data.begin());
  return std::make_optional(data);
}
} // namespace

namespace seissol::io::datatype {

Datatype::~Datatype() = default;

Array::Array(std::shared_ptr<Datatype> type, const std::vector<std::size_t>& dimensions)
    : type_(std::move(type)), dimensions_(dimensions) {}

Array Datatype::unwrap(std::size_t /*maxDimensions*/) { return Array(shared_from_this(), {}); }

OpaqueDatatype::OpaqueDatatype(std::size_t size) : sizeP_(size) {}

std::size_t OpaqueDatatype::size() const { return sizeP_; }

YAML::Node OpaqueDatatype::serialize() const {
  YAML::Node node;
  node["type"] = "opaque";
  node["size"] = sizeP_;
  return node;
}

OpaqueDatatype::OpaqueDatatype(YAML::Node node) : sizeP_(node["size"].as<size_t>()) {}

std::string OpaqueDatatype::toStringRaw(const void* data) const {
  std::ostringstream sstr;
  const auto* dataPtr = reinterpret_cast<const uint8_t*>(data);
  for (std::size_t i = 0; i < (sizeP_ / 3) * 3; i += 3) {
    base64Convert<4>(sstr, dataPtr[i], dataPtr[i + 1], dataPtr[i + 2]);
  }
  if (sizeP_ % 3 == 1) {
    base64Convert<2>(sstr, dataPtr[sizeP_ - 1], 0, 0);
    sstr << Base64Pad << Base64Pad;
  }
  if (sizeP_ % 3 == 2) {
    base64Convert<3>(sstr, dataPtr[sizeP_ - 2], dataPtr[sizeP_ - 1], 0);
    sstr << Base64Pad;
  }

  return sstr.str();
}

std::optional<std::vector<uint8_t>> OpaqueDatatype::fromStringRaw(const std::string& str) const {
  std::vector<uint8_t> data(sizeP_);
  for (std::size_t i = 0; i < sizeP_ / 3; ++i) {
    base64Revert<3>(str, 4 * i, data.data(), 3 * i);
  }
  // the last block, which is padded; four characters stand for three bytes
  const auto rest = (sizeP_ / 3) * 4;
  if (sizeP_ % 3 == 1) {
    base64Revert<1>(str, rest, data.data(), (sizeP_ / 3) * 3);
  }
  if (sizeP_ % 3 == 2) {
    base64Revert<2>(str, rest, data.data(), (sizeP_ / 3) * 3);
  }
  return std::make_optional(data);
}

StringDatatype::StringDatatype(std::size_t size) : sizeP_(size) {}

std::size_t StringDatatype::size() const { return sizeP_; }

YAML::Node StringDatatype::serialize() const {
  YAML::Node node;
  node["type"] = "string";
  node["size"] = sizeP_;
  return node;
}

StringDatatype::StringDatatype(YAML::Node node) : sizeP_(node["size"].as<size_t>()) {}

std::string StringDatatype::toStringRaw(const void* data) const {
  const auto* dataPtr = reinterpret_cast<const uint8_t*>(data);
  // a text shorter than the field is padded with zeros, which are not part of it
  const auto* end = std::find(dataPtr, dataPtr + sizeP_, 0);
  return std::string(dataPtr, end);
}
std::optional<std::vector<uint8_t>> StringDatatype::fromStringRaw(const std::string& str) const {
  return std::make_optional(std::vector<uint8_t>(str.begin(), str.end()));
}

std::size_t F32Datatype::size() const { return 4; }

YAML::Node F32Datatype::serialize() const {
  YAML::Node node;
  node["type"] = "f32";
  return node;
}

std::string F32Datatype::toStringRaw(const void* data) const {
  return toStringRawExact<float>(data);
}
std::optional<std::vector<uint8_t>> F32Datatype::fromStringRaw(const std::string& str) const {
  return fromStringRawPrimitive<float>(str);
}

std::size_t F64Datatype::size() const { return 8; }

YAML::Node F64Datatype::serialize() const {
  YAML::Node node;
  node["type"] = "f64";
  return node;
}

std::string F64Datatype::toStringRaw(const void* data) const {
  return toStringRawExact<double>(data);
}
std::optional<std::vector<uint8_t>> F64Datatype::fromStringRaw(const std::string& str) const {
  return fromStringRawPrimitive<double>(str);
}

std::size_t F80Datatype::size() const { return 10; }

YAML::Node F80Datatype::serialize() const {
  YAML::Node node;
  node["type"] = "f80";
  return node;
}

std::string F80Datatype::toStringRaw(const void* data) const {
  return toStringRawExact<long double>(data);
}
std::optional<std::vector<uint8_t>> F80Datatype::fromStringRaw(const std::string& str) const {
  return fromStringRawPrimitive<long double>(str);
}

IntegerDatatype::IntegerDatatype(std::size_t size, bool sign) : sizeP_(size), signP_(sign) {
  assert(size > 0);
}

IntegerDatatype::IntegerDatatype(YAML::Node node)
    : sizeP_(node["size"].as<std::size_t>()), signP_(node["sign"].as<bool>()) {}

std::size_t IntegerDatatype::size() const { return sizeP_; }

bool IntegerDatatype::sign() const { return signP_; }

YAML::Node IntegerDatatype::serialize() const {
  YAML::Node node;
  node["type"] = "int";
  node["sign"] = signP_;
  node["size"] = sizeP_;
  return node;
}

std::string IntegerDatatype::toStringRaw(const void* data) const {
  // for now
  if (sizeP_ == 1) {
    if (signP_) {
      return toStringRawPrimitive<int8_t>(data, 0);
    } else {
      return toStringRawPrimitive<uint8_t>(data, 0);
    }
  }
  if (sizeP_ == 2) {
    if (signP_) {
      return toStringRawPrimitive<int16_t>(data, 0);
    } else {
      return toStringRawPrimitive<uint16_t>(data, 0);
    }
  }
  if (sizeP_ == 4) {
    if (signP_) {
      return toStringRawPrimitive<int32_t>(data, 0);
    } else {
      return toStringRawPrimitive<uint32_t>(data, 0);
    }
  }
  if (sizeP_ == 8) {
    if (signP_) {
      return toStringRawPrimitive<int64_t>(data, 0);
    } else {
      return toStringRawPrimitive<uint64_t>(data, 0);
    }
  }

  // error
  return toStringRawPrimitive<long long>(data, 0);
}
std::optional<std::vector<uint8_t>> IntegerDatatype::fromStringRaw(const std::string& str) const {
  // for now
  if (sizeP_ == 1) {
    if (signP_) {
      return fromStringRawPrimitive<int8_t>(str);
    } else {
      return fromStringRawPrimitive<uint8_t>(str);
    }
  }
  if (sizeP_ == 2) {
    if (signP_) {
      return fromStringRawPrimitive<int16_t>(str);
    } else {
      return fromStringRawPrimitive<uint16_t>(str);
    }
  }
  if (sizeP_ == 4) {
    if (signP_) {
      return fromStringRawPrimitive<int32_t>(str);
    } else {
      return fromStringRawPrimitive<uint32_t>(str);
    }
  }
  if (sizeP_ == 8) {
    if (signP_) {
      return fromStringRawPrimitive<int64_t>(str);
    } else {
      return fromStringRawPrimitive<uint64_t>(str);
    }
  }

  // error
  return fromStringRawPrimitive<long long>(str);
}

ArrayDatatype::ArrayDatatype(std::shared_ptr<Datatype> base,
                             const std::vector<std::size_t>& dimensions)
    : baseP_(std::move(base)), dimensionsP_(dimensions) {}

ArrayDatatype::ArrayDatatype(YAML::Node node)
    : baseP_(Datatype::deserialize(node["base"])),
      dimensionsP_(node["shape"].as<std::vector<std::size_t>>()) {}

std::size_t ArrayDatatype::size() const {
  std::size_t totalSize = baseP_->size();
  for (const auto& dim : dimensionsP_) {
    totalSize *= dim;
  }
  return totalSize;
}

Array ArrayDatatype::unwrap(std::size_t /*maxDimensions*/) { return Array(baseP_, dimensionsP_); }

const std::vector<std::size_t>& ArrayDatatype::dimensions() const { return dimensionsP_; }

std::shared_ptr<Datatype> ArrayDatatype::base() const { return baseP_; }

YAML::Node ArrayDatatype::serialize() const {
  YAML::Node node;
  node["type"] = "array";
  node["base"] = baseP_->serialize();
  node["shape"] = dimensionsP_;
  return node;
}

std::string ArrayDatatype::toStringRaw(const void* /*data*/) const { return ""; }
std::optional<std::vector<uint8_t>> ArrayDatatype::fromStringRaw(const std::string& /*str*/) const {
  return std::optional<std::vector<uint8_t>>();
}

StructDatatype::StructDatatype(const std::vector<MemberInfo>& members)
    : StructDatatype(members, minSize(members)) {}

StructDatatype::StructDatatype(const std::vector<MemberInfo>& members, std::size_t size)
    : sizeP_(size), membersP_(members) {
  assert(size >= minSize(members));
}

StructDatatype::StructDatatype(YAML::Node node)
    : sizeP_(node["size"].as<std::size_t>()), membersP_(deserializeMemberInfo(node["members"])) {}

std::size_t StructDatatype::size() const { return sizeP_; }

const std::vector<StructDatatype::MemberInfo>& StructDatatype::members() const { return membersP_; }

YAML::Node StructDatatype::serialize() const {
  YAML::Node node;
  node["type"] = "struct";
  node["size"] = sizeP_;
  std::vector<YAML::Node> members;
  for (const auto& member : membersP_) {
    YAML::Node membernode;
    membernode["name"] = member.name;
    membernode["offset"] = member.offset;
    membernode["datatype"] = member.datatype->serialize();
    members.push_back(membernode);
  }
  node["members"] = members;
  return node;
}

std::string StructDatatype::toStringRaw(const void* /*data*/) const { return ""; }
std::optional<std::vector<uint8_t>>
    StructDatatype::fromStringRaw(const std::string& /*str*/) const {
  return std::optional<std::vector<uint8_t>>();
}

std::size_t StructDatatype::minSize(const std::vector<MemberInfo>& members) {
  std::size_t size = 0;
  for (const auto& member : members) {
    size = std::max(size, member.offset + member.datatype->size());
  }
  return size;
}

std::shared_ptr<Datatype> Datatype::deserialize(YAML::Node node) {
  const auto type = node["type"].as<std::string>();
  if (type == "f32") {
    return std::make_shared<F32Datatype>();
  }
  if (type == "f64") {
    return std::make_shared<F64Datatype>();
  }
  if (type == "f80") {
    return std::make_shared<F80Datatype>();
  }
  if (type == "opaque") {
    return std::make_shared<OpaqueDatatype>(node);
  }
  if (type == "string") {
    return std::make_shared<StringDatatype>(node);
  }
  if (type == "int") {
    return std::make_shared<IntegerDatatype>(node);
  }
  if (type == "array") {
    return std::make_shared<ArrayDatatype>(node);
  }
  if (type == "struct") {
    return std::make_shared<StructDatatype>(node);
  }
  // error
  return std::make_shared<OpaqueDatatype>(0);
}

} // namespace seissol::io::datatype

// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_INSTANCE_METADATA_XML_H_
#define SEISSOL_SRC_CORE_IO_INSTANCE_METADATA_XML_H_

#include "Core/IO/Writer/Instructions/Binary.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Instructions/Instruction.h"

#include <iomanip>
#include <memory>
#include <sstream>
#include <string>

namespace seissol::io::instance::metadata {

/**
 * @brief A double as text that reads back as the same double, e.g. an output time.
 *
 * Fifteen significant digits where they suffice, which keeps 0.1 as "0.1", and seventeen where
 * they do not.
 */
inline std::string formatExact(double value) {
  std::ostringstream shortForm;
  shortForm << std::setprecision(15) << value;
  if (std::stod(shortForm.str()) == value) {
    return shortForm.str();
  }
  std::ostringstream longForm;
  longForm << std::setprecision(17) << value;
  return longForm.str();
}

class XmlInstructor {
  public:
  explicit XmlInstructor(const std::string& file);

  void addText(const std::string& text);

  void newLine();

  void indentLeft();
  void indentRight();

  void addBuffer(const std::shared_ptr<writer::DataSource>& dataSource);

  void flush();

  std::vector<std::shared_ptr<writer::instructions::WriteInstruction>> instructions();

  private:
  bool written_{false};
  int indent_{0};
  std::string file_;
  std::ostringstream cache_;
  std::vector<std::shared_ptr<writer::instructions::WriteInstruction>> instructionList_;
};

class XmlAttribute {
  public:
  explicit XmlAttribute(const std::string& name);

  template <typename T>
  void setImmediate(const T& data) {
    this->data_ = writer::WriteInline::create(data);
  }

  template <typename T>
  T getImmediate() const {
    const auto* data = this->data_->getLocalPointer();
    const auto* dataConv = reinterpret_cast<const T*>(data);
    return *dataConv;
  }

  static XmlAttribute create(const std::string& name, const std::string& value);

  void write(XmlInstructor& instructor) const;

  private:
  std::string name_;
  std::shared_ptr<writer::DataSource> data_;
};

template <>
inline void XmlAttribute::setImmediate<std::string>(const std::string& data) {
  this->data_ = writer::WriteInline::createString(data);
}

template <>
inline std::string XmlAttribute::getImmediate<std::string>() const {
  const auto* data = this->data_->getLocalPointer();
  const auto* dataConv = reinterpret_cast<const char*>(data);

  // createString stores the text without a null terminator
  return std::string(dataConv, dataConv + this->data_->getLocalSize());
}

inline XmlAttribute XmlAttribute::create(const std::string& name, const std::string& value) {
  auto attribute = XmlAttribute(name);
  attribute.setImmediate(value);
  return attribute;
}

class XmlEntry {
  public:
  virtual ~XmlEntry() = default;
  explicit XmlEntry(const std::string& name);

  XmlEntry& addAttribute(const XmlAttribute& attribute);

  void write(XmlInstructor& instructor) const;

  protected:
  virtual void innerWrite(XmlInstructor& instructor) const = 0;
  [[nodiscard]] virtual bool isEmpty() const = 0;

  private:
  std::string name_;
  std::vector<XmlAttribute> attributes_;
};

class XmlNode : public XmlEntry {
  public:
  ~XmlNode() override = default;
  explicit XmlNode(const std::string& name);

  void addNode(const std::shared_ptr<XmlEntry>& entry);

  protected:
  void innerWrite(XmlInstructor& instructor) const override;
  [[nodiscard]] bool isEmpty() const override;

  private:
  std::vector<std::shared_ptr<XmlEntry>> entries_;
};

class XmlData : public XmlEntry {
  public:
  ~XmlData() override = default;
  explicit XmlData(const std::string& name);

  template <typename T>
  void setImmediate(const T& data) {
    this->data_ = writer::WriteInline::create(data);
  }

  template <typename T>
  T getImmediate() const {
    const auto* data = this->data_->getLocalPointer();
    const auto* dataConv = reinterpret_cast<const T*>(data);
    return *dataConv;
  }

  void setDataSource(const std::shared_ptr<writer::DataSource>& dataSource);

  [[nodiscard]] const std::shared_ptr<writer::DataSource>& getDataSource() const;

  protected:
  void innerWrite(XmlInstructor& instructor) const override;
  [[nodiscard]] bool isEmpty() const override;

  private:
  std::shared_ptr<writer::DataSource> data_;
};

template <>
inline void XmlData::setImmediate<std::string>(const std::string& data) {
  this->data_ = writer::WriteInline::createString(data);
}

template <>
inline std::string XmlData::getImmediate<std::string>() const {
  const auto* data = this->data_->getLocalPointer();
  const auto* dataConv = reinterpret_cast<const char*>(data);

  // createString stores the text without a null terminator
  return std::string(dataConv, dataConv + this->data_->getLocalSize());
}

class XmlFile {
  private:
  std::shared_ptr<XmlEntry> root_;

  public:
  std::shared_ptr<XmlEntry> getRoot();

  void setRoot(std::shared_ptr<XmlEntry> entry);

  [[nodiscard]] std::vector<std::shared_ptr<writer::instructions::WriteInstruction>>
      instructions(const std::string& file) const;
};

} // namespace seissol::io::instance::metadata

#endif // SEISSOL_SRC_CORE_IO_INSTANCE_METADATA_XML_H_

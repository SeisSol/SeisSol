// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_INSTANCE_POINT_TABLEWRITER_H_
#define SEISSOL_SRC_CORE_IO_INSTANCE_POINT_TABLEWRITER_H_

#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/Inference.h"
#include "Core/IO/Writer/Writer.h"

#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace seissol::io::instance::point {

/// A column of a table, or a quantity that a point records (see Grouping): its name and the type of
/// its values.
struct TableQuantity {
  std::string name;
  std::shared_ptr<datatype::Datatype> datatype;
};

/// A table whose rows a rank collects in memory: its columns are declared first, then its cells are
/// added row by row. The derived classes write it to a file.
class TableWriter {
  public:
  virtual ~TableWriter() = default;
  explicit TableWriter(std::string name);

  //! @brief What the file this writes is named after.
  [[nodiscard]] const std::string& name() const;

  void addQuantity(const TableQuantity& quantity);

  //! @brief Declares a column holding a value of type @p T.
  template <typename T>
  void addColumn(const std::string& name) {
    addQuantity(TableQuantity{name, datatype::inferDatatype<T>()});
  }

  /**
   * @brief Declares a column holding text, of at most @p maxLength bytes.
   *
   * A row has the same size wherever it is written, so text is held in a field of its own length
   * rather than one that follows the value.
   */
  void addTextColumn(const std::string& name, std::size_t maxLength);

  void addCellRaw(const void* data, std::size_t size);

  /// Adds the next cell of the row, which ends with the last column. `T` has to be exactly the type
  /// of the column, which nothing checks.
  template <typename T>
  void addCell(const T& data) {
    addCellRaw(&data, sizeof(T));
  }

  //! @brief Adds the next cell as text, cut or padded to the length its column was declared with.
  void addText(const std::string& value);

  [[nodiscard]] std::shared_ptr<datatype::Datatype> getRowDatatype() const;

  void resetStorage();

  virtual std::function<writer::Writer(const std::string&, std::size_t, double)> makeWriter() = 0;

  protected:
  /**
   * @brief Whether the plan being built is the first of this run, which starts the file; only the
   * first call says so.
   *
   * A run resuming from a checkpoint starts a file of its own as well, so this is not the same as
   * the output counter being zero.
   */
  bool startsFile() {
    const bool first = !started_;
    started_ = true;
    return first;
  }

  std::string name_;
  std::vector<TableQuantity> quantities_;
  std::vector<char> rowstorage_;
  std::size_t rowCount_{0};
  std::size_t inrowPos_{0};
  bool started_{false};
};

} // namespace seissol::io::instance::point

#endif // SEISSOL_SRC_CORE_IO_INSTANCE_POINT_TABLEWRITER_H_

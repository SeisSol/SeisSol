// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_INSTANCE_MESH_XDMF_H_
#define SEISSOL_SRC_CORE_IO_INSTANCE_MESH_XDMF_H_

#include "Core/IO/Instance/Geometry/Typedefs.h"
#include "Core/IO/Instance/Mesh/VtkHdf.h"
#include "Core/IO/Writer/Instructions/Instruction.h"
#include "Core/IO/Writer/Writer.h"

#include <cstddef>
#include <functional>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace seissol::io::instance::mesh {

/// A mesh output in the Xdmf format: one .xdmf file that lists all steps, and their data in one
/// flat binary file per dataset (`binary`) or in one HDF5 file. A step is appended to them; the
/// data that does not change is written once. Cells have degree one at most. Creating it and adding
/// data are collective.
class XdmfWriter {
  public:
  /// A dataset of a step: the instruction that writes it, and what the .xdmf file says of it.
  /// `type` is `Topology`, `Geometry`, `AttributeCell` or `AttributeNode`; `offset` is empty for
  /// data that does not change; `location` is relative to the .xdmf file.
  struct WriteResult {
    std::string name;
    std::string type;
    std::shared_ptr<datatype::Datatype> datatype;
    std::string format;
    std::vector<std::size_t> offset;
    std::vector<std::size_t> dimensions;
    std::string location;
    std::shared_ptr<writer::instructions::WriteInstruction> instruction;
  };

  XdmfWriter(const std::string& name,
             std::size_t localElementCount,
             geometry::Shape shape,
             std::size_t targetDegree,
             bool binary,
             int32_t compress,
             std::optional<VertexMap> vertexMap = {});

  /**
   * @brief The shape of a payload dataset.
   *
   * Data that changes is kept in a single dataset with a leading dimension per step, so that a
   * step can be sliced out of it; data that does not is written once and referenced from every
   * step.
   */
  [[nodiscard]] static std::vector<writer::Dimension>
      payloadDimensions(const std::vector<std::size_t>& shape, bool isConst) {
    std::vector<writer::Dimension> result;
    if (!isConst) {
      result.push_back(writer::Dimension::appended(1));
    }
    result.push_back(writer::Dimension::distributed());
    for (const auto size : shape) {
      result.push_back(writer::Dimension::replicated(size));
    }
    return result;
  }

  /**
   * @brief Adds a dataset, with a name of its own.
   *
   * The dataset is a file (binary) or an HDF5 dataset that bears the name of the data, or "connect"
   * and "geometry" for the mesh, as in a mesh file. All characters but letters, digits, "-" and "_"
   * become "_" there. If two names of an output would be the same then, or differ in upper and
   * lower case only, the later one gets a suffix; otherwise, both would write into the same file.
   */
  void addData(const std::string& name,
               const std::string& type,
               bool isConst,
               std::size_t localCount,
               const std::shared_ptr<writer::DataSource>& data);

  /**
   * @brief Installs the source of the point coordinates.
   *
   * Without a vertex map the projector is called once per cell and fills its corners; with one it
   * is called once per point and fills that point.
   */
  template <typename F>
  void addPointProjector(F&& projector) {
    const auto data =
        writer::GeneratedBuffer::createElementwiseShaped<double>(pointSourceCount_,
                                                                 pointsPerSource_,
                                                                 payloadDimensions({3}, true),
                                                                 std::forward<F>(projector));

    addData("XYZ", "Geometry", true, localPointCount_, data);
  }

  template <typename T, typename F>
  void addPointData(const std::string& name,
                    const std::vector<std::size_t>& dimensions,
                    bool isConst,
                    F&& pointMapper) {
    const auto data =
        writer::GeneratedBuffer::createElementwiseShaped<T>(localElementCount_,
                                                            pointsPerElement_,
                                                            payloadDimensions(dimensions, isConst),
                                                            std::forward<F>(pointMapper));
    addData(name, "AttributeNode", isConst, localPointCount_, data);
  }

  template <typename T, typename F>
  void addCellData(const std::string& name,
                   const std::vector<std::size_t>& dimensions,
                   bool isConst,
                   F&& cellMapper) {
    const auto data = writer::GeneratedBuffer::createElementwiseShaped<T>(
        localElementCount_, 1, payloadDimensions(dimensions, isConst), std::forward<F>(cellMapper));
    addData(name, "AttributeCell", isConst, localElementCount_, data);
  }

  void addHook(const std::function<void(std::size_t, double)>& hook);

  std::function<writer::Writer(const std::string&, std::size_t, double)> makeWriter();

  private:
  std::string name_;
  std::string type_;
  bool binary_{false};
  int32_t compress_{0};
  std::size_t localElementCount_;
  std::size_t globalElementCount_;
  std::size_t elementOffset_{0};
  std::size_t localPointCount_;
  std::size_t globalPointCount_;
  std::size_t pointOffset_;
  std::size_t pointsPerElement_;
  //! How the point projector is called; see addPointProjector.
  std::size_t pointSourceCount_{0};
  std::size_t pointsPerSource_{0};
  //! The names of the attributes so far, and what tells the datasets so far from each other.
  std::set<std::string> attributeNames_;
  std::set<std::string> datasetKeys_;
  std::vector<std::function<void(std::size_t, double)>> hooks_;
  std::vector<std::function<WriteResult(const std::string&, std::size_t)>> instructionsConst_;
  std::vector<std::function<WriteResult(const std::string&, std::size_t)>> instructions_;
};

} // namespace seissol::io::instance::mesh

#endif // SEISSOL_SRC_CORE_IO_INSTANCE_MESH_XDMF_H_

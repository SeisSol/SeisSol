// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Xdmf.h"

#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Instance/Geometry/Typedefs.h"
#include "Core/IO/Instance/Mesh/VtkHdf.h"
#include "Core/IO/Instance/Metadata/Xml.h"
#include "Core/IO/Writer/File/FileProperties.h"
#include "Core/IO/Writer/Instructions/Binary.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"
#include "Core/IO/Writer/Writer.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <mpi.h>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::io::instance::mesh {

namespace {
using namespace seissol::io::instance::metadata;

struct XdmfDataset {
  std::string name;
  std::string type;

  std::shared_ptr<datatype::Datatype> datatype;
  std::string format;
  std::vector<std::size_t> offset;
  std::vector<std::size_t> dimensions;
  std::string location;

  explicit XdmfDataset(const instance::mesh::XdmfWriter::WriteResult& result)
      : name(result.name), type(result.type), datatype(result.datatype), format(result.format),
        offset(result.offset), dimensions(result.dimensions), location(result.location) {}

  [[nodiscard]] std::shared_ptr<XmlEntry> dataItem(const std::string& numberType,
                                                   int precision,
                                                   const std::string& format,
                                                   const std::vector<std::size_t>& dimensions,
                                                   const std::string& payload) const {
    std::ostringstream dimensionStream;
    dimensionStream << dimensions[0];
    for (std::size_t i = 1; i < dimensions.size(); ++i) {
      dimensionStream << " " << dimensions[i];
    }

    auto data = std::make_shared<XmlData>("DataItem");
    data->addAttribute(XmlAttribute::create("NumberType", numberType))
        .addAttribute(XmlAttribute::create("Precision", std::to_string(precision)))
        .addAttribute(XmlAttribute::create("Format", format))
        .addAttribute(XmlAttribute::create("Dimensions", dimensionStream.str()));
    data->setDataSource(writer::WriteInline::createString(payload));
    return data;
  }

  [[nodiscard]] std::shared_ptr<XmlEntry>
      dataItem(const std::shared_ptr<datatype::Datatype>& datatype,
               const std::string& format,
               const std::vector<std::size_t>& dimensions,
               const std::string& payload) const {

    std::string itemType = "invalid";
    if (const auto* integer = dynamic_cast<datatype::IntegerDatatype*>(datatype.get());
        integer != nullptr) {
      // XDMF reads an Int of any precision as at least four bytes wide; a single byte is a Char
      if (integer->size() == 1) {
        itemType = integer->sign() ? "Char" : "UChar";
      } else {
        itemType = "Int";
      }
    } else if (dynamic_cast<datatype::F32Datatype*>(datatype.get()) != nullptr) {
      itemType = "Float";
    } else if (dynamic_cast<datatype::F64Datatype*>(datatype.get()) != nullptr) {
      itemType = "Float";
    } else {
      logError() << "Internal error while writing an Xdmf file.";
    }

    return dataItem(itemType, datatype->size(), format, dimensions, payload);
  }

  [[nodiscard]] std::shared_ptr<XmlNode>
      hyperslab(const std::shared_ptr<datatype::Datatype>& datatype,
                const std::string& format,
                const std::vector<std::size_t>& offset,
                const std::vector<std::size_t>& dimensions,
                const std::string& payload) const {
    auto hyperslab = std::make_shared<XmlNode>("DataItem");
    std::ostringstream dimensionStream;
    // offset
    dimensionStream << offset[0];
    for (std::size_t i = 1; i < offset.size(); ++i) {
      dimensionStream << " " << offset[i];
    }
    // stride (always uniform)
    for (std::size_t _ = 0; _ < dimensions.size(); ++_) {
      dimensionStream << " 1";
    }
    // dimensions
    for (const auto dimension : dimensions) {
      dimensionStream << " " << dimension;
    }
    hyperslab->addAttribute(XmlAttribute::create("ItemType", "HyperSlab"))
        .addAttribute(XmlAttribute::create("Dimensions", std::to_string(dimensions[1])));
    hyperslab->addNode(dataItem("UInt", 8, "XML", {3, dimensions.size()}, dimensionStream.str()));
    hyperslab->addNode(dataItem(datatype, format, dimensions, payload));
    return hyperslab;
  }

  [[nodiscard]] std::shared_ptr<XmlNode> makeNode() const {
    std::shared_ptr<XmlNode> node(nullptr);

    if (type == "Topology") {
      node = std::make_shared<XmlNode>("Topology");
      node->addAttribute(XmlAttribute::create("TopologyType", name))
          .addAttribute(XmlAttribute::create("NumberOfElements", std::to_string(dimensions[0])));
    } else if (type == "Geometry") {
      node = std::make_shared<XmlNode>("Geometry");
      node->addAttribute(XmlAttribute::create("GeometryType", name))
          .addAttribute(XmlAttribute::create("NumberOfElements", std::to_string(dimensions[0])));
    } else if (type == "AttributeCell") {
      node = std::make_shared<XmlNode>("Attribute");
      node->addAttribute(XmlAttribute::create("Name", name))
          .addAttribute(XmlAttribute::create("Center", "Cell"));
    } else if (type == "AttributeNode") {
      node = std::make_shared<XmlNode>("Attribute");
      node->addAttribute(XmlAttribute::create("Name", name))
          .addAttribute(XmlAttribute::create("Center", "Node"));
    }

    if (offset.empty()) {
      node->addNode(dataItem(datatype, format, dimensions, location));
    } else {
      node->addNode(hyperslab(datatype, format, offset, dimensions, location));
    }

    return node;
  }
};
struct XdmfGrid {
  std::vector<XdmfDataset> datasets;
  std::string name;
  double time{0};
};

struct XdmfMeta {
  //! The file, holding @p grids as the steps of the time series.
  static XmlFile document(const std::vector<std::shared_ptr<XmlEntry>>& grids) {

    const auto root = std::make_shared<XmlNode>("Xdmf");
    root->addAttribute(XmlAttribute::create("Version", "2.0"));

    const auto root2 = std::make_shared<XmlNode>("Domain");
    root->addNode(root2);

    const auto root3 = std::make_shared<XmlNode>("Grid");
    root3->addAttribute(XmlAttribute::create("Name", "TimeSeries"))
        .addAttribute(XmlAttribute::create("GridType", "Collection"))
        .addAttribute(XmlAttribute::create("CollectionType", "Temporal"));
    root2->addNode(root3);

    for (const auto& grid : grids) {
      root3->addNode(grid);
    }

    XmlFile file;
    file.setRoot(root);

    return file;
  }

  [[nodiscard]] std::shared_ptr<XmlEntry> grid(const XdmfGrid& entry) const {
    auto grid = std::make_shared<XmlNode>("Grid");
    grid->addAttribute(XmlAttribute::create("Name", entry.name))
        .addAttribute(XmlAttribute::create("GridType", "Uniform"));

    // add the time node here already
    const auto gridTime = std::make_shared<XmlNode>("Time");
    gridTime->addAttribute(XmlAttribute::create("Value", metadata::formatExact(entry.time)));
    grid->addNode(gridTime);

    for (const auto& datasetEntry : entriesConst) {
      grid->addNode(datasetEntry.makeNode());
    }
    for (const auto& datasetEntry : entry.datasets) {
      grid->addNode(datasetEntry.makeNode());
    }
    return grid;
  }

  std::vector<XdmfDataset> entriesConst;
};

/// `name` with everything but letters, digits, "-" and "_" replaced by "_": in the name of a file
/// or an HDF5 dataset, or in the path to it in an Xdmf file, the rest may have a meaning of its
/// own. An HDF5 dataset cannot do without a name, so an empty one becomes "_", too.
std::string portableName(std::string name) {
  if (name.empty()) {
    return "_";
  }
  std::ranges::replace_if(
      name,
      [](char c) {
        const bool letter = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');
        const bool digit = c >= '0' && c <= '9';
        return !letter && !digit && c != '-' && c != '_';
      },
      '_');
  return name;
}

/// What tells the dataset with the portable name `name` from the others. Upper and lower case do
/// not: the file systems of macOS and Windows take them for the same. Neither does "_Type" at the
/// end: in an HDF5 file, this is the name of the datatype that belongs to the dataset without it.
std::string datasetKey(std::string name) {
  std::ranges::transform(name, name.begin(), [](char c) {
    return (c >= 'A' && c <= 'Z') ? static_cast<char>(c - 'A' + 'a') : c;
  });
  constexpr std::string_view TypeSuffix = "_type";
  while (name.ends_with(TypeSuffix)) {
    name.resize(name.size() - TypeSuffix.size());
  }
  return name;
}

/// `name`, with the first of the suffixes ".2", ".3", and so on that sets `key(result)` apart from
/// everything in `taken`, if it needs one. The key is added to `taken`.
template <typename F>
std::string distinctName(const std::string& name, std::set<std::string>& taken, const F& key) {
  auto result = name;
  for (std::size_t i = 2; !taken.insert(std::invoke(key, result)).second; ++i) {
    result = name + "." + std::to_string(i);
  }
  return result;
}

} // namespace

XdmfWriter::XdmfWriter(const std::string& name,
                       std::size_t localElementCount,
                       geometry::Shape shape,
                       std::size_t targetDegree,
                       bool binary,
                       int32_t compress,
                       std::optional<VertexMap> vertexMap)
    : name_(name), type_(geometry::xdmfType(shape, targetDegree)), binary_(binary),
      compress_(compress), localElementCount_(localElementCount),
      globalElementCount_(seissol::Mpi::mpi.allreduce(localElementCount, MPI_SUM)),
      elementOffset_(seissol::Mpi::mpi.scan(localElementCount, MPI_SUM, false)),
      pointsPerElement_(
          geometry::numPoints(std::max(targetDegree, static_cast<std::size_t>(1)), shape)) {
  localPointCount_ =
      vertexMap.has_value() ? vertexMap->localPointCount : localElementCount * pointsPerElement_;
  if (vertexMap.has_value()) {
    // shared points, so how many this rank has is no longer a multiple of the cell count
    pointOffset_ = seissol::Mpi::mpi.scan(localPointCount_, MPI_SUM, false);
    pointSourceCount_ = localPointCount_;
    pointsPerSource_ = 1;
  } else {
    pointOffset_ = elementOffset_ * pointsPerElement_;
    pointSourceCount_ = localElementCount;
    pointsPerSource_ = pointsPerElement_;
  }
  globalPointCount_ = globalElementCount_ * pointsPerElement_;

  if (binary_ && compress_ > 0) {
    logWarning() << "Compression was requested for the" << name
                 << "output, but its payload is written as a flat binary file, which has no place "
                    "to put a compressed stream. The output will be written uncompressed; switch "
                    "the backend to hdf5 to compress it.";
  }

  const auto selfPointOffset = pointOffset_;
  const auto selfPointsPerElement = pointsPerElement_;

  addData(
      type_,
      "Topology",
      true,
      localElementCount,
      vertexMap.has_value()
          ? writer::GeneratedBuffer::createElementwiseShaped<int64_t>(
                localElementCount,
                1,
                payloadDimensions({pointsPerElement_}, true),
                [=, map = std::move(vertexMap->connectivity)](int64_t* target, std::size_t index) {
                  for (std::size_t i = 0; i < selfPointsPerElement; ++i) {
                    target[i] = static_cast<int64_t>(map[index * selfPointsPerElement + i] +
                                                     selfPointOffset);
                  }
                })
          : writer::GeneratedBuffer::createElementwiseShaped<int64_t>(
                localElementCount,
                1,
                payloadDimensions({pointsPerElement_}, true),
                [=](int64_t* target, std::size_t index) {
                  for (std::size_t i = 0; i < selfPointsPerElement; ++i) {
                    target[i] =
                        static_cast<int64_t>(selfPointsPerElement * index + i + selfPointOffset);
                  }
                }));
}

void XdmfWriter::addData(const std::string& name,
                         const std::string& type,
                         bool isConst,
                         std::size_t localCount,
                         const std::shared_ptr<writer::DataSource>& data) {
  auto& instrarray = isConst ? instructionsConst_ : instructions_;

  const bool isMesh = type == "Topology" || type == "Geometry";
  auto shownName = name;
  auto wantedName = name;
  if (isMesh) {
    wantedName = type == "Topology" ? "connect" : "geometry";
  } else {
    // a reader finds only one of several attributes with the same name
    shownName = distinctName(name, attributeNames_, std::identity());
    if (shownName != name) {
      logWarning() << "The output" << name_ << "has several fields with the name" << name
                   << ". One of them is written as" << shownName << "instead.";
    }
  }
  const auto datasetName = distinctName(portableName(wantedName), datasetKeys_, datasetKey);
  // for the list of the files of the run: a field goes by the name that the Xdmf file gives it
  const auto contentName = isMesh ? wantedName : shownName;

  const auto binary{this->binary_};
  const auto compress{this->compress_};

  const std::size_t globalCount = seissol::Mpi::mpi.allreduce(localCount, MPI_SUM);

  const auto alignment = writer::file::outputAlignment();

  instrarray.emplace_back([=](const std::string& preFilename, std::size_t step) {
    WriteResult result{};
    result.name = shownName;
    result.type = type;
    result.datatype = data->datatype();
    result.format = binary ? "Binary" : "HDF";

    // (the separators of the platform are understood here; e.g. also backslashes on Windows)
    const auto filename = std::filesystem::path(preFilename).filename().string();

    // for both binary and HDF5: append to the same dataset (add a dummy dimension)

    if (!isConst) {
      // write into a single file
      result.offset.emplace_back(step);

      result.offset.emplace_back(0);
      for (std::size_t _ = 0; _ < data->shape().size(); ++_) {
        result.offset.emplace_back(0);
      }

      result.dimensions.emplace_back(1);
    }

    if (binary) {
      const auto suffix = "-" + datasetName + ".bin";
      result.format = "Binary";
      result.location = filename + suffix;
      // a step holds the same cells as any other, so every rank writes as much in every step
      const auto write = std::make_shared<writer::instructions::BinaryWrite>(
          preFilename + suffix, data, alignment, step > 0, std::nullopt, true);
      write->dataset = contentName;
      result.instruction = write;
    } else {
      result.format = "HDF";
      result.location = filename + ".h5:/" + datasetName;
      result.instruction = std::make_shared<writer::instructions::Hdf5DataWrite>(
          writer::instructions::Hdf5Location(preFilename + ".h5", {}),
          datasetName,
          data,
          data->datatype(),
          compress);
    }

    result.dimensions.emplace_back(globalCount);
    result.dimensions.insert(result.dimensions.end(), data->shape().begin(), data->shape().end());

    return result;
  });
}

void XdmfWriter::addHook(const std::function<void(std::size_t, double)>& hook) {
  hooks_.push_back(hook);
}

std::function<writer::Writer(const std::string&, std::size_t, double)> XdmfWriter::makeWriter() {
  logInfo() << "Adding Xdmf writer" << name_;
  const auto self = *this;
  // a step adds its grid to the file, rather than writing all of them anew
  auto file = GrowingXmlFile(XdmfMeta::document);
  return
      [self, meta = XdmfMeta(), file, firstCounter = std::optional<std::size_t>()](
          const std::string& prefix, std::size_t counter, double time) mutable -> writer::Writer {
        for (const auto& hook : self.hooks_) {
          hook(counter, time);
        }

        // The files of this output are written anew by every run, including one that resumes from a
        // checkpoint at a later counter, so where a step lies in them counts from the first step of
        // the run, and that step writes the mesh.
        if (!firstCounter.has_value()) {
          firstCounter = counter;
        }
        const auto step = counter - firstCounter.value();

        auto writer = writer::Writer();

        const auto filenameMeta = prefix + "-" + self.name_ + ".xdmf";
        const auto foldernameData = prefix + "-" + self.name_ + "-data";

        auto grid = XdmfGrid{};
        grid.name = "step-" + std::to_string(counter);
        grid.time = time;
        if (step == 0) {
          for (const auto& instruction : self.instructionsConst_) {
            const auto invoked = instruction(foldernameData, step);
            writer.addInstruction(invoked.instruction);
            meta.entriesConst.emplace_back(invoked);
          }
        }
        for (const auto& instruction : self.instructions_) {
          const auto invoked = instruction(foldernameData, step);
          writer.addInstruction(invoked.instruction);
          grid.datasets.emplace_back(invoked);
        }

        writer.addInstructions(file.add(filenameMeta, {meta.grid(grid)}));
        return writer;
      };
}

} // namespace seissol::io::instance::mesh

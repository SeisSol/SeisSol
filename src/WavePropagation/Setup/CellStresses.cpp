// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "CellStresses.h"

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/Inference.h"
#include "Core/IO/Datatype/MPIType.h"
#include "Core/IO/Reader/Distribution.h"
#include "Core/IO/Reader/File/Hdf5Reader.h"
#include "Core/IO/Writer/File/SharedHdf5File.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Parallel/MPI.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <mpi.h>
#include <numeric>
#include <string>
#include <system_error>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

constexpr std::size_t CornerValues = Cell::NumVertices * Cell::Dim;

std::array<Eigen::Vector3d, Cell::NumVertices> cornersOf(const std::vector<double>& corners,
                                                         std::size_t cell) {
  std::array<Eigen::Vector3d, Cell::NumVertices> vertices{};
  for (std::size_t i = 0; i < vertices.size(); ++i) {
    vertices[i] = Eigen::Vector3d(&corners[cell * CornerValues + i * Cell::Dim]);
  }
  return vertices;
}

/// The basis functions of the cell `cell` of `stresses` at the point `place` in it.
basis_function::SampledBasisFunctions<double>
    basisAt(const CellStresses& stresses, std::size_t cell, const Eigen::Vector3d& place) {
  const geometry::AffineTransform transform(cornersOf(stresses.corners, cell));
  const auto reference = transform.spaceToRef(place);
  return {static_cast<std::uint32_t>(stresses.order), reference(0), reference(1), reference(2)};
}

/// The numbers from `first` on, `count` of them.
std::vector<std::size_t> numbersFrom(std::size_t first, std::size_t count) {
  std::vector<std::size_t> numbers(count);
  std::iota(numbers.begin(), numbers.end(), first);
  return numbers;
}

/// Sends rows of `rowSize` values each, one per cell that this rank has, to the `count` cells that
/// it needs.
std::vector<double> distributeRows(io::reader::Distributor& distributor,
                                   const std::vector<double>& rows,
                                   std::size_t rowSize,
                                   std::size_t count) {
  std::vector<double> received(count * rowSize);
  MPI_Datatype row = io::datatype::convertToMPI(std::make_shared<io::datatype::ArrayDatatype>(
      io::datatype::inferDatatype<double>(), std::vector<std::size_t>{rowSize}));
  distributor.distribute(received.data(), rows.data(), row).complete();
  return received;
}

} // namespace

std::array<double, CellStresses::Components> CellStresses::at(std::size_t cell,
                                                              const Eigen::Vector3d& place) const {
  const auto basis = basisAt(*this, cell, place);
  std::array<double, Components> stress{};
  for (std::size_t i = 0; i < Components; ++i) {
    stress[i] = basis.evalWithCoeffs(&coefficients[(cell * Components + i) * functions()]);
  }
  return stress;
}

double CellStresses::pressureAt(std::size_t cell, const Eigen::Vector3d& place) const {
  return effective ? basisAt(*this, cell, place).evalWithCoeffs(&pressure[cell * functions()]) : 0;
}

void writeCellStresses(const std::string& file,
                       const CellStresses& stresses,
                       const RestState& rest,
                       bool single,
                       MPI_Comm comm) {
  // every rank writes an even part of the rows
  const auto cells = Mpi::mpi.allreduce<std::uint64_t>(stresses.ids.size(), MPI_SUM, comm);
  const auto firstOf = [&](std::uint64_t rank) { return cells * rank / Mpi::sizeOf(comm); };
  const auto first = firstOf(Mpi::rankOf(comm));
  const auto rows = numbersFrom(first, firstOf(Mpi::rankOf(comm) + 1) - first);
  io::reader::Distributor distributor(comm);
  distributor.setup(stresses.ids, rows);

  const auto stored =
      single ? io::datatype::inferDatatype<float>() : io::datatype::inferDatatype<double>();
  const auto functions = stresses.functions();
  io::writer::file::SharedHdf5File written(file, "the stress in equilibrium", comm);
  const auto write = [&](const std::string& dataset,
                         const std::vector<double>& values,
                         std::size_t rowSize,
                         const std::shared_ptr<io::datatype::Datatype>& type) {
    written.writeRows(
        dataset, distributeRows(distributor, values, rowSize, rows.size()), rowSize, type);
  };
  write("corners", stresses.corners, CornerValues, io::datatype::inferDatatype<double>());
  write("stress", stresses.coefficients, CellStresses::Components * functions, stored);
  if (stresses.effective) {
    write("pressure", stresses.pressure, functions, stored);
  }
  written.writeAttribute("order", static_cast<std::uint64_t>(stresses.order));
  written.writeAttribute("atRest", static_cast<std::int32_t>(rest.atRest ? 1 : 0));
  written.writeAttribute("time", rest.time);
  written.writeAttribute("remaining", rest.remaining);
}

namespace {

/// Opens the file `file` of stresses, and reads what holds for all cells.
CellStresses openStresses(io::reader::file::Hdf5Reader& reader, const std::string& file) {
  std::error_code error;
  if (!std::filesystem::is_regular_file(file, error)) {
    logError() << "There is no file" << file << "for the initial stress of the rock. The pre-run"
               << "for the equilibrium (seissol --equilibrium) writes it.";
  }
  reader.openFile(file);
  for (const auto* entry : {"corners", "stress"}) {
    if (!reader.hasEntry(entry)) {
      logError() << "The file" << file << "has no dataset" << entry
                 << ": it is not one that the pre-run for the equilibrium (seissol --equilibrium)"
                    " wrote.";
    }
  }
  CellStresses stresses;
  stresses.order = reader.readAttributeScalar<std::uint64_t>("order");
  stresses.effective = reader.hasEntry("pressure");
  if (reader.readAttributeScalar<std::int32_t>("atRest") == 0) {
    logError() << "The stress in" << file << "was not at rest when the pre-run for the equilibrium"
               << "ended, after" << reader.readAttributeScalar<double>("time")
               << "s: it may lack up to" << reader.readAttributeScalar<double>("remaining")
               << "Pa of what carries the weight. Give the pre-run more time"
               << "(equilibrium.maximumtime).";
  }
  return stresses;
}

/// Ends the program with a message if the file `file` with the stress of `cells` cells cannot have
/// the one with the id `largest`.
void checkCellCount(const std::string& file, std::uint64_t cells, std::uint64_t largest) {
  if (largest >= cells) {
    logError() << "The file" << file << "holds the stress of" << cells
               << "cells, but the mesh has more: it belongs to another mesh.";
  }
}

std::uint64_t largestOf(const std::vector<std::size_t>& ids) {
  return ids.empty() ? 0 : *std::ranges::max_element(ids);
}

/// Ends the program with a message if the cells of `stresses` do not have the centers `centers`.
void checkCenters(const std::string& file,
                  const CellStresses& stresses,
                  const std::vector<Eigen::Vector3d>& centers) {
  for (std::size_t cell = 0; cell < centers.size(); ++cell) {
    const auto vertices = cornersOf(stresses.corners, cell);
    const Eigen::Vector3d center = (vertices[0] + vertices[1] + vertices[2] + vertices[3]) / 4;
    const double size = (vertices[1] - vertices[0]).norm();
    if ((center - centers[cell]).norm() > 1e-3 * size) {
      logError() << "The cell" << stresses.ids[cell] << "of the mesh is at" << centers[cell](0)
                 << centers[cell](1) << centers[cell](2) << ", but the one in" << file << "is at"
                 << center(0) << center(1) << center(2) << ": the file belongs to another mesh.";
    }
  }
}

} // namespace

CellStresses readCellStresses(const std::string& file,
                              const std::vector<std::size_t>& ids,
                              const std::vector<Eigen::Vector3d>& centers,
                              MPI_Comm comm) {
  io::reader::file::Hdf5Reader reader(comm);
  auto stresses = openStresses(reader, file);
  stresses.ids = ids;
  // every rank reads a part of the file, and sends the cells to those that asked for them
  const auto ownRows = reader.dataCount("corners");
  checkCellCount(file,
                 Mpi::mpi.allreduce<std::uint64_t>(ownRows, MPI_SUM, comm),
                 Mpi::mpi.allreduce(largestOf(ids), MPI_MAX, comm));
  const auto first = Mpi::mpi.scan<std::uint64_t>(ownRows, MPI_SUM, false, comm);
  io::reader::Distributor distributor(comm);
  distributor.setup(numbersFrom(first, ownRows), ids);
  const auto read = [&](const std::string& dataset) {
    return distributeRows(
        distributor, reader.readData<double>(dataset), reader.dataRowSize(dataset), ids.size());
  };
  stresses.corners = read("corners");
  stresses.coefficients = read("stress");
  if (stresses.effective) {
    stresses.pressure = read("pressure");
  }
  reader.closeFile();
  checkCenters(file, stresses, centers);
  return stresses;
}

CellStresses readCellStresses(const std::string& file,
                              const std::vector<std::size_t>& ids,
                              const std::vector<Eigen::Vector3d>& centers) {
  io::reader::file::Hdf5Reader reader;
  auto stresses = openStresses(reader, file);
  stresses.ids = ids;
  checkCellCount(file, reader.dataCount("corners"), largestOf(ids));
  stresses.corners = reader.readRows<double>("corners", ids);
  stresses.coefficients = reader.readRows<double>("stress", ids);
  if (stresses.effective) {
    stresses.pressure = reader.readRows<double>("pressure", ids);
  }
  reader.closeFile();
  checkCenters(file, stresses, centers);
  return stresses;
}

} // namespace seissol::initializer

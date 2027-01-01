// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "CellTransform.h"

#include "Core/Common/Constants.h"
#include "Core/Geometry/MeshReader.h"

#include <Eigen/Dense>
#include <Eigen/LU> // IWYU pragma: keep
#include <array>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::geometry {

CellTransform::~CellTransform() = default;

auto CellTransform::refToSpace(const VectorT& input) const -> VectorT {
  const auto outputEigen = refToSpace(VectorEigenT(input.data()));
  VectorT output{};
  for (std::size_t i = 0; i < Cell::Dim; ++i) {
    output[i] = outputEigen(i);
  }
  return output;
}

auto CellTransform::refToSpace(const std::vector<VectorT>& input) const -> std::vector<VectorT> {
  std::vector<VectorT> output(input.size());
  refToSpace(input.data(), output.data(), input.size());
  return output;
}

void CellTransform::refToSpace(const VectorT* input, VectorT* output, std::size_t count) const {
  for (std::size_t i = 0; i < count; ++i) {
    output[i] = refToSpace(input[i]);
  }
}

auto CellTransform::refToSpaceJacobianInverse(const VectorEigenT& input) const -> MatrixEigenT {
  return refToSpaceJacobian(input).inverse();
}

auto CellTransform::spaceToRefJacobian(const VectorEigenT& input) const -> MatrixEigenT {
  return refToSpaceJacobianInverse(spaceToRef(input));
}

auto CellTransform::spaceToRef(const VectorEigenT& input) const -> VectorEigenT {
  const auto found = findRef(input);
  if (!found.has_value()) {
    logError() << "The map of a cell does not reach the point" << input
               << "as far as Newton's method can tell.";
  }
  return found.value();
}

auto CellTransform::findRef(const VectorEigenT& input) const -> std::optional<VectorEigenT> {
  // in the general case... we need to invert a function. So... Newton.
  // we want: f(y) = x; or: f(y) - x = 0

  // The residual lives in space coordinates, hence the tolerance has to scale with them. It
  // scales with the round-off of the map, not more: a cell far away from the origin is small
  // compared to its coordinates, and a looser bound would leave the reference coordinate off by
  // that ratio.
  const double eps = 64 * std::numeric_limits<double>::epsilon() * (1.0 + input.norm());
  const auto iterateFrom = [&](VectorEigenT iterate) -> std::optional<VectorEigenT> {
    constexpr std::size_t Tries = 100;
    for (std::size_t i = 0; i < Tries && iterate.allFinite(); ++i) {
      const VectorEigenT residual = refToSpace(iterate) - input;
      if (residual.norm() < eps) {
        return iterate;
      }
      iterate -= refToSpaceJacobian(iterate).fullPivLu().solve(residual).eval();
    }
    return {};
  };

  // start at the barycenter of the reference cell, so that the first iterate is inside the cell
  const auto center = VectorEigenT(Cell::ReferenceBarycenter.data());
  auto found = iterateFrom(center);

  // The map of a cell that is curved a lot can lead the iteration to a point outside, or astray,
  // also where the cell has the point. Then a start closer to it, next to one of the vertices,
  // finds it.
  const auto inCell = [](const std::optional<VectorEigenT>& point) {
    constexpr double RoundOff = 1e-9;
    return point.has_value() && point->minCoeff() >= -RoundOff && point->sum() <= 1 + RoundOff;
  };
  constexpr double ToVertex = 0.6;
  for (std::size_t vertex = 0; vertex < Cell::NumVertices && !inCell(found); ++vertex) {
    VectorEigenT start = (1 - ToVertex) * center;
    if (vertex > 0) {
      start(static_cast<Eigen::Index>(vertex - 1)) += ToVertex;
    }
    const auto next = iterateFrom(start);
    if (inCell(next) || !found.has_value()) {
      found = next;
    }
  }
  return found;
}

void AffineTransform::setup(const std::array<VectorEigenT, Cell::NumVertices>& vertices) {
  offset_ = vertices[0];

  for (std::size_t i = 0; i < Cell::Dim; ++i) {
    const VectorEigenT v = vertices[i + 1] - offset_;
    for (std::size_t j = 0; j < Cell::Dim; ++j) {
      transform_(j, i) = v(j);
    }
  }

  determinant_ = transform_.determinant();
}

AffineTransform::AffineTransform(const std::array<CoordinateT, Cell::NumVertices>& vertices) {
  std::array<VectorEigenT, Cell::NumVertices> verticesEigen{};
  for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
    verticesEigen[i] = VectorEigenT(vertices[i].data());
  }
  setup(verticesEigen);
}

AffineTransform::AffineTransform(const std::array<VectorEigenT, Cell::NumVertices>& vertices) {
  setup(vertices);
}

auto AffineTransform::factorization() const -> const Eigen::PartialPivLU<MatrixEigenT>& {
  if (!factorization_.has_value()) {
    factorization_.emplace(transform_);
  }
  return factorization_.value();
}

auto AffineTransform::refToSpace(const VectorEigenT& input) const -> VectorEigenT {
  return transform_ * input + offset_;
}

auto AffineTransform::refToSpaceJacobian(const VectorEigenT& /*input*/) const -> MatrixEigenT {
  // since we're linear—no dependency on the input vector here
  return transform_;
}

auto AffineTransform::fromMeshCell(std::size_t id, const MeshReader& mesh) -> AffineTransform {
  const auto& vertexIndices = mesh.getElements()[id].vertices;
  std::array<CoordinateT, Cell::NumVertices> vertices{};
  for (std::size_t i = 0; i < vertexIndices.size(); ++i) {
    vertices[i] = mesh.getVertices()[vertexIndices[i]].coords;
  }
  return AffineTransform(vertices);
}

auto AffineTransform::findRef(const VectorEigenT& input) const -> std::optional<VectorEigenT> {
  // solving is both cheaper and more accurate than forming an explicit inverse
  return VectorEigenT(factorization().solve(input - offset_));
}

MovedTransform::MovedTransform(std::unique_ptr<CellTransform> cell,
                               const std::array<VectorEigenT, Cell::NumVertices>& moves)
    : cell_(std::move(cell)), moves_(moves) {}

auto MovedTransform::refToSpace(const VectorEigenT& input) const -> VectorEigenT {
  return cell_->refToSpace(input) + moves_.refToSpace(input);
}

auto MovedTransform::refToSpaceJacobian(const VectorEigenT& input) const -> MatrixEigenT {
  return cell_->refToSpaceJacobian(input) + moves_.jacobian();
}

} // namespace seissol::geometry

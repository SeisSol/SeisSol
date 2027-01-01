// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "StrengthCorrection.h"

#include "Core/Common/CompactOptional.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/DynamicRupture/Setup/FacePatch.h"
#include "Features/DynamicRupture/Setup/WeakSymmetryMatrices.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryFields.h"

#include <Eigen/Cholesky> // IWYU pragma: keep
#include <Eigen/Core>
#include <Eigen/Eigenvalues> // IWYU pragma: keep
#include <Eigen/Geometry>    // IWYU pragma: keep
#include <Eigen/LU>          // IWYU pragma: keep
#include <Eigen/QR>          // IWYU pragma: keep
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <limits>
#include <mutex>
#include <numeric>
#include <optional>
#include <utility>
#include <vector>

namespace seissol::dr {

namespace {

/// The components of a symmetric tensor in the order of the quantities, and those of the axial
/// vector of an antisymmetric one, W_ij = -W_ji.
constexpr std::array<std::array<Eigen::Index, 2>, 6> Symmetric{
    {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
constexpr std::array<std::array<Eigen::Index, 2>, 3> Antisymmetric{{{1, 2}, {2, 0}, {0, 1}}};

/// The weight of the amplitudes that no slip makes: what it takes off the others is of this size.
constexpr double AmplitudeWeight = 1e-3;

/// The corners of a side of the reference cell as columns.
Eigen::Matrix3d referenceSide(std::size_t side) {
  Eigen::Matrix3d corners = Eigen::Matrix3d::Zero();
  for (Eigen::Index i = 0; i < corners.cols(); ++i) {
    const auto node = MeshTools::FACE2NODES[side][i];
    if (node > 0) {
      corners(node - 1, i) = 1;
    }
  }
  return corners;
}

/// The normal of a triangle with the given corners, as long as twice its area; outward for
/// MeshTools::FACE2NODES.
Eigen::Vector3d normalOf(const Eigen::Matrix3d& corners) {
  const Eigen::Vector3d first = corners.col(1) - corners.col(0);
  const Eigen::Vector3d second = corners.col(2) - corners.col(0);
  return first.cross(second);
}

/// The corners of a side of a cell as columns.
Eigen::Matrix3d cornersOfSide(const PatchCell& cell, std::size_t side) {
  Eigen::Matrix3d corners;
  for (Eigen::Index i = 0; i < corners.cols(); ++i) {
    corners.col(i) = cell.corners.col(MeshTools::FACE2NODES[side][i]);
  }
  return corners;
}

/// Orthonormal columns that the matrix `conditions` maps to zero, as many as there are. Some of its
/// rows may follow from the others.
Eigen::MatrixXd nullSpaceOf(const Eigen::MatrixXd& conditions) {
  constexpr double Dependent = 1e-9;
  Eigen::ColPivHouseholderQR<Eigen::MatrixXd> decomposition;
  decomposition.setThreshold(Dependent);
  decomposition.compute(conditions.transpose());
  const Eigen::Index count = conditions.cols() - decomposition.rank();
  Eigen::MatrixXd space = Eigen::MatrixXd::Zero(conditions.cols(), count);
  space.bottomRows(count).setIdentity();
  space.applyOnTheLeft(decomposition.householderQ());
  return space;
}

/// The moments of the tractions of some stresses on a side with the normal `normal`, per component:
/// polynomials x stresses. The rows of `stresses` are the coefficients of all functions in one
/// component after the other: the six of a symmetric tensor, and the three of an antisymmetric one
/// if there are more. `moments` are those of the functions: polynomials x functions.
std::array<Eigen::MatrixXd, Cell::Dim> tractionsOf(const Eigen::MatrixXd& stresses,
                                                   const Eigen::MatrixXd& moments,
                                                   const Eigen::Vector3d& normal) {
  const auto functions = moments.cols();
  std::array<Eigen::MatrixXd, Cell::Dim> tractions;
  tractions.fill(Eigen::MatrixXd::Zero(moments.rows(), stresses.cols()));
  const auto components = static_cast<std::size_t>(stresses.rows() / functions);
  for (std::size_t component = 0; component < components; ++component) {
    const bool symmetric = component < Symmetric.size();
    const auto [i, j] =
        symmetric ? Symmetric[component] : Antisymmetric[component - Symmetric.size()];
    const Eigen::MatrixXd part =
        moments * stresses.middleRows(static_cast<Eigen::Index>(component) * functions, functions);
    tractions[i] += normal(j) * part;
    if (i != j) {
      tractions[j] += (symmetric ? normal(i) : -normal(i)) * part;
    }
  }
  return tractions;
}

} // namespace

StrengthCorrection::StrengthCorrection(Fields fields)
    : fields_(std::move(fields)), fieldCount_(fields_.within.front().cols()),
      cellFunctions_(basis_function::basisFunctionsForOrder(fields_.order)),
      faceFunctions_(static_cast<Eigen::Index>(fields_.order * (fields_.order + 1) / 2)) {
  const auto order = static_cast<std::uint32_t>(fields_.order);
  const Eigen::Index allFunctions = basis_function::basisFunctionsForOrder(order + 1);
  const Eigen::Index lowerFunctions = basis_function::basisFunctionsForOrder(order - 1);

  // the functions of a cell at the points of a rule that is exact for their products
  const std::size_t pointsPerAxis = fields_.order + 1;
  const auto [points, weights] = quadrature::simplexRule<Cell::Dim>(pointsPerAxis);
  const auto pointCount = static_cast<Eigen::Index>(points.size());
  const auto weight = Eigen::VectorXd::Map(weights.data(), pointCount);
  const auto functionsAt = [&](const auto& point) {
    const basis_function::SampledBasisFunctions<double> sampled(
        order + 1, point[0], point[1], point[2]);
    return Eigen::RowVectorXd(Eigen::RowVectorXd::Map(sampled.data().data(), allFunctions));
  };
  Eigen::MatrixXd values(pointCount, allFunctions);
  std::array<Eigen::MatrixXd, Cell::Dim> derivatives;
  derivatives.fill(Eigen::MatrixXd(pointCount, cellFunctions_));
  for (Eigen::Index p = 0; p < pointCount; ++p) {
    const auto& point = points[p];
    values.row(p) = functionsAt(point);
    const basis_function::SampledBasisFunctionDerivatives<double> sampled(
        order, point[0], point[1], point[2]);
    for (std::size_t axis = 0; axis < Cell::Dim; ++axis) {
      derivatives[axis].row(p) = Eigen::RowVectorXd::Map(
          sampled.data().data() + static_cast<Eigen::Index>(axis) * cellFunctions_, cellFunctions_);
    }
  }
  const Eigen::RowVectorXd norms =
      (weight.transpose() * values.cwiseAbs2()).cwiseSqrt().cwiseInverse();

  // the divergence of the symmetric stresses, in functions of a degree less
  Eigen::MatrixXd divergence =
      Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(Cell::Dim) * lowerFunctions,
                            static_cast<Eigen::Index>(Symmetric.size()) * cellFunctions_);
  const Eigen::MatrixXd tests = weight.asDiagonal() * values.leftCols(lowerFunctions) *
                                norms.head(lowerFunctions).asDiagonal();
  for (auto& derivative : derivatives) {
    derivative = (tests.transpose() * derivative * norms.head(cellFunctions_).asDiagonal()).eval();
  }
  for (std::size_t component = 0; component < Symmetric.size(); ++component) {
    const auto [i, j] = Symmetric[component];
    const auto column = static_cast<Eigen::Index>(component) * cellFunctions_;
    divergence.block(i * lowerFunctions, column, lowerFunctions, cellFunctions_) += derivatives[j];
    if (i != j) {
      divergence.block(j * lowerFunctions, column, lowerFunctions, cellFunctions_) +=
          derivatives[i];
    }
  }
  still_ = nullSpaceOf(divergence);

  // the polynomials on a face, also as its other cell sees them, and the functions of the cell
  // there
  const auto [facePoints, faceWeights] = quadrature::simplexRule<2>(pointsPerAxis);
  const auto facePointCount = static_cast<Eigen::Index>(facePoints.size());
  const auto faceWeight = Eigen::VectorXd::Map(faceWeights.data(), facePointCount);
  faceNorms_ = Eigen::RowVectorXd::Ones(faceFunctions_);
  Eigen::MatrixXd onFace(facePointCount, faceFunctions_);
  Eigen::MatrixXd onFaceSwapped(facePointCount, faceFunctions_);
  for (Eigen::Index p = 0; p < facePointCount; ++p) {
    const auto& [x, y] = facePoints[p];
    onFace.row(p) = polynomialsAt(Eigen::Vector2d(x, y));
    onFaceSwapped.row(p) = polynomialsAt(Eigen::Vector2d(y, x));
  }
  faceNorms_ = (faceWeight.transpose() * onFace.cwiseAbs2()).cwiseSqrt();
  const Eigen::MatrixXd faceTests =
      faceNorms_.cwiseInverse().asDiagonal() * onFace.transpose() * faceWeight.asDiagonal();
  swapped_ = faceTests * onFaceSwapped * faceNorms_.cwiseInverse().asDiagonal();
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const auto corners = referenceSide(side);
    Eigen::MatrixXd traces(facePointCount, allFunctions);
    for (Eigen::Index p = 0; p < facePointCount; ++p) {
      const auto& [x, y] = facePoints[p];
      traces.row(p) = functionsAt(Eigen::Vector3d(corners * Eigen::Vector3d(1 - x - y, x, y)));
    }
    moments_[side] = faceTests * traces * norms.asDiagonal();
  }
}

Eigen::RowVectorXd StrengthCorrection::polynomialsAt(const Eigen::Vector2d& point) const {
  Eigen::RowVectorXd values(faceFunctions_);
  basis_function::tri_dubiner::evaluatePolynomials(
      values.data(), point(0), point(1), static_cast<std::int32_t>(fields_.order) - 1);
  return values.cwiseQuotient(faceNorms_);
}

const StrengthCorrection::StressSpace&
    StrengthCorrection::spaceOf(std::optional<std::uint8_t> sideOfFields,
                                std::size_t freeSides) const {
  // (made when a cell of this kind turns up for the first time)
  const std::size_t place =
      (static_cast<std::size_t>(sideOfFields.value_or(Cell::NumFaces)) << Cell::NumFaces) +
      freeSides;
  std::call_once(made_[place], [&] { spaces_[place] = makeSpace(sideOfFields, freeSides); });
  return spaces_[place];
}

StrengthCorrection::StressSpace
    StrengthCorrection::makeSpace(std::optional<std::uint8_t> sideOfFields,
                                  std::size_t freeSides) const {
  // the stresses without a divergence, and one with each of the fields
  const Eigen::Index withFields = sideOfFields.has_value() ? fieldCount_ : 0;
  Eigen::MatrixXd within(still_.rows(), still_.cols() + withFields);
  within.leftCols(still_.cols()) = still_;
  if (sideOfFields.has_value()) {
    within.rightCols(withFields) = fields_.within[sideOfFields.value()];
  }

  const auto isFree = [&](std::size_t side) { return ((freeSides >> side) & 1) != 0; };
  const Eigen::Index rowsPerSide = static_cast<Eigen::Index>(Cell::Dim) * faceFunctions_;
  StressSpace space;
  Eigen::MatrixXd conditions(rowsPerSide * std::popcount(freeSides), within.cols());
  Eigen::Index row = 0;
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const Eigen::Vector3d normal = normalOf(referenceSide(side));
    space.tractions[side] = tractionsOf(within, moments_[side].leftCols(cellFunctions_), normal);
    if (sideOfFields.has_value()) {
      const auto above =
          tractionsOf(fields_.above[sideOfFields.value()],
                      moments_[side].rightCols(moments_[side].cols() - cellFunctions_),
                      normal);
      for (std::size_t component = 0; component < Cell::Dim; ++component) {
        space.tractions[side][component].rightCols(withFields) += above[component];
      }
    }
    if (isFree(side)) {
      for (const auto& traction : space.tractions[side]) {
        conditions.middleRows(row, faceFunctions_) = traction;
        row += faceFunctions_;
      }
    }
  }

  // of all these, the combinations without a traction on the free sides
  const Eigen::MatrixXd combinations = freeSides == 0
                                           ? Eigen::MatrixXd::Identity(within.cols(), within.cols())
                                           : nullSpaceOf(conditions);
  space.within = within * combinations;
  space.amplitudes = combinations.bottomRows(withFields);
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    for (auto& traction : space.tractions[side]) {
      if (isFree(side)) {
        traction.resize(0, 0);
      } else {
        traction = (traction * combinations).transpose().eval();
      }
    }
  }
  return space;
}

/// The elimination of the displacements of the faces in a patch. The unknowns are in blocks: the
/// displacement of each face between two cells, in the coordinates of its first cell; the slip of
/// each face that slips, along two tangents; and what is wanted of the solution, as unknowns that
/// nothing acts on: eliminating the others leaves the normal stress and the amplitudes that the
/// slips make next to the stiffness of these.
class StrengthCorrection::Elimination {
  public:
  Elimination(const StrengthCorrection& reference, const FacePatch& patch, double poissonsRatio);

  [[nodiscard]] std::optional<Eigen::MatrixXd> run() const;

  private:
  /// The symmetric matrix of some cells (its lower triangle) in the unknowns left of them, whose
  /// blocks are in ascending order.
  struct Front {
    std::vector<std::size_t> blocks;
    Eigen::MatrixXd matrix;
  };

  /// Finds the order in which the cells are put together: always the two parts next to each other
  /// with the smallest matrix.
  void plan();
  [[nodiscard]] Eigen::Index sizeOf(const std::vector<std::size_t>& blocks) const;
  [[nodiscard]] std::vector<std::size_t> blocksOf(std::size_t place) const;

  [[nodiscard]] Front frontOfCell(std::size_t place) const;
  /// Puts two parts together, and eliminates the displacements of the faces between them.
  [[nodiscard]] std::optional<Front> merge(const Front& first, const Front& second) const;
  /// The part `part` of the plan: a cell, or after these the result of a step.
  [[nodiscard]] std::optional<Front> frontOf(std::size_t part) const;

  [[nodiscard]] Eigen::Matrix3d jacobianOf(const PatchCell& cell) const;
  /// The energy of the fields of a cell beyond the degree N.
  [[nodiscard]] Eigen::MatrixXd energyOf(const PatchCell& cell) const;

  const StrengthCorrection& reference_;
  const FacePatch& patch_;
  /// of the material; the shear modulus is one
  Matrix6 compliance_;
  /// the size of the face in the middle, the unit of length
  double unit_;
  /// the normal of the face in the middle out of its first cell, and two tangents
  Eigen::Matrix3d frame_;
  std::size_t minusCell_;

  /// the block of the displacement of each side of a cell, if there is a cell behind it
  std::vector<std::array<OptionalSize, Cell::NumFaces>> faceBlocks_;
  /// the block of the slip of each face, by the block of its displacement
  std::vector<OptionalSize> slipBlocks_;
  std::size_t normalStressBlock_;
  std::array<std::size_t, 2> amplitudeBlocks_{};
  std::vector<Eigen::Index> blockSizes_;
  /// each step puts two parts together
  std::vector<std::array<std::size_t, 2>> steps_;
};

StrengthCorrection::Elimination::Elimination(const StrengthCorrection& reference,
                                             const FacePatch& patch,
                                             double poissonsRatio)
    : reference_(reference), patch_(patch) {
  // (shear stresses count twice)
  compliance_ = Eigen::Vector<double, 6>(1, 1, 1, 2, 2, 2).asDiagonal();
  compliance_.topLeftCorner<3, 3>().array() -= poissonsRatio / (1 + poissonsRatio);
  compliance_ /= 2;

  const auto& plus = patch.cells.front();
  minusCell_ = plus.neighbors[patch.side].value();
  const Eigen::Matrix3d middle = cornersOfSide(plus, patch.side);
  const Eigen::Vector3d normal = normalOf(middle);
  unit_ = std::sqrt(normal.norm());
  frame_.col(0) = normal.normalized();
  frame_.col(1) = (middle.col(1) - middle.col(0)).normalized();
  frame_.col(2) = frame_.col(0).cross(frame_.col(1));

  const Eigen::Index faceFunctions = reference.faceFunctions_;
  faceBlocks_.resize(patch.cells.size());
  for (std::size_t place = 0; place < patch.cells.size(); ++place) {
    const auto& cell = patch.cells[place];
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      if (!cell.neighbors[side].hasValue() || faceBlocks_[place][side].hasValue()) {
        continue;
      }
      const auto block = blockSizes_.size();
      faceBlocks_[place][side] = block;
      faceBlocks_[cell.neighbors[side].value()][cell.neighborSides[side]] = block;
      blockSizes_.push_back(static_cast<Eigen::Index>(Cell::Dim) * faceFunctions);
    }
  }

  // the face in the middle slips, and those of the fault that share an edge with it
  std::array<std::size_t, 3> middleVertices{};
  for (std::size_t i = 0; i < middleVertices.size(); ++i) {
    middleVertices[i] = plus.vertices[MeshTools::FACE2NODES[patch.side][i]];
  }
  slipBlocks_.resize(blockSizes_.size());
  for (std::size_t place = 0; place < patch.cells.size(); ++place) {
    const auto& cell = patch.cells[place];
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      if (!cell.onFault[side] || !faceBlocks_[place][side].hasValue()) {
        continue;
      }
      const auto shared = std::ranges::count_if(MeshTools::FACE2NODES[side], [&](int node) {
        return std::ranges::find(middleVertices, cell.vertices[node]) != middleVertices.end();
      });
      auto& slipBlock = slipBlocks_[faceBlocks_[place][side].value()];
      if (shared >= 2 && !slipBlock.hasValue()) {
        slipBlock = blockSizes_.size();
        blockSizes_.push_back(2 * faceFunctions);
      }
    }
  }
  normalStressBlock_ = blockSizes_.size();
  blockSizes_.push_back(faceFunctions);
  for (auto& block : amplitudeBlocks_) {
    block = blockSizes_.size();
    blockSizes_.push_back(reference.fieldCount_);
  }
  plan();
}

Eigen::Index StrengthCorrection::Elimination::sizeOf(const std::vector<std::size_t>& blocks) const {
  return std::transform_reduce(
      blocks.begin(), blocks.end(), Eigen::Index{0}, std::plus<>(), [&](std::size_t block) {
        return blockSizes_[block];
      });
}

std::vector<std::size_t> StrengthCorrection::Elimination::blocksOf(std::size_t place) const {
  const auto& cell = patch_.cells[place];
  std::vector<std::size_t> blocks;
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    if (!faceBlocks_[place][side].hasValue()) {
      continue;
    }
    const auto face = faceBlocks_[place][side].value();
    blocks.push_back(face);
    if (slipBlocks_[face].hasValue()) {
      blocks.push_back(slipBlocks_[face].value());
    }
  }
  const bool isPlus = place == 0;
  if (isPlus) {
    blocks.push_back(normalStressBlock_);
  }
  const auto& plus = patch_.cells.front();
  if (isPlus && cell.sideOfFields == patch_.side) {
    blocks.push_back(amplitudeBlocks_[0]);
  }
  if (place == minusCell_ && cell.sideOfFields == plus.neighborSides[patch_.side]) {
    blocks.push_back(amplitudeBlocks_[1]);
  }
  std::ranges::sort(blocks);
  return blocks;
}

void StrengthCorrection::Elimination::plan() {
  const auto cellCount = patch_.cells.size();
  // the blocks left of each part, and the two parts at each face
  std::vector<std::vector<std::size_t>> blocks(cellCount);
  const auto faceCount = slipBlocks_.size();
  std::vector<std::vector<std::size_t>> parts(faceCount);
  for (std::size_t place = 0; place < cellCount; ++place) {
    blocks[place] = blocksOf(place);
    for (const auto& face : faceBlocks_[place]) {
      if (face.hasValue()) {
        parts[face.value()].push_back(place);
      }
    }
  }
  const auto togetherOf = [&](std::size_t first, std::size_t second) {
    std::vector<std::size_t> together;
    std::ranges::set_union(blocks[first], blocks[second], std::back_inserter(together));
    return together;
  };
  while (steps_.size() + 1 < cellCount) {
    std::array<std::size_t, 2> best{};
    auto smallest = std::numeric_limits<Eigen::Index>::max();
    for (const auto& atFace : parts) {
      if (atFace.empty()) {
        continue;
      }
      const auto size = sizeOf(togetherOf(atFace[0], atFace[1]));
      if (size < smallest) {
        smallest = size;
        best = {atFace[0], atFace[1]};
      }
    }
    const auto merged = blocks.size();
    std::vector<std::size_t> left;
    for (const auto block : togetherOf(best[0], best[1])) {
      const bool between =
          block < faceCount &&
          std::ranges::all_of(
              parts[block], [&](std::size_t part) { return part == best[0] || part == best[1]; });
      if (!between) {
        left.push_back(block);
      }
    }
    for (auto& atFace : parts) {
      std::ranges::replace_if(
          atFace, [&](std::size_t part) { return part == best[0] || part == best[1]; }, merged);
      if (!atFace.empty() && atFace[0] == atFace[1]) {
        atFace.clear();
      }
    }
    blocks.push_back(std::move(left));
    steps_.push_back(best);
  }
}

Eigen::Matrix3d StrengthCorrection::Elimination::jacobianOf(const PatchCell& cell) const {
  Eigen::Matrix3d jacobian = cell.corners.rightCols<3>();
  jacobian.colwise() -= cell.corners.col(0);
  return jacobian / unit_;
}

Eigen::MatrixXd StrengthCorrection::Elimination::energyOf(const PatchCell& cell) const {
  const auto jacobian = jacobianOf(cell);
  return std::abs(jacobian.determinant()) *
         energyOfFields(
             reference_.fields_.above[cell.sideOfFields.value()], jacobian, compliance_, 1);
}

StrengthCorrection::Elimination::Front
    StrengthCorrection::Elimination::frontOfCell(std::size_t place) const {
  const auto& cell = patch_.cells[place];
  std::size_t freeSides = 0;
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    freeSides |= static_cast<std::size_t>(cell.neighbors[side].hasValue() ? 0 : 1) << side;
  }
  const auto& space = reference_.spaceOf(cell.sideOfFields, freeSides);
  const auto jacobian = jacobianOf(cell);
  const double volume = std::abs(jacobian.determinant());
  const double scale = scaleOfFields(jacobian);

  // the energy of the stresses, by a root of the one per volume
  const Matrix6 map = symmetricMap(jacobian) / scale;
  const Matrix6 root = (map.transpose() * compliance_ * map).llt().matrixL();
  const auto functions = reference_.cellFunctions_;
  Eigen::MatrixXd rooted = Eigen::MatrixXd::Zero(space.within.rows(), space.within.cols());
  for (Eigen::Index row = 0; row < root.rows(); ++row) {
    for (Eigen::Index column = row; column < root.cols(); ++column) {
      rooted.middleRows(row * functions, functions) +=
          root(column, row) * space.within.middleRows(column * functions, functions);
    }
  }
  const auto stresses = space.within.cols();
  Eigen::MatrixXd energy = Eigen::MatrixXd::Zero(stresses, stresses);
  energy.selfadjointView<Eigen::Lower>().rankUpdate(rooted.transpose(), volume);
  if (cell.sideOfFields.has_value()) {
    energy += space.amplitudes.transpose() * energyOf(cell) * space.amplitudes;
  }
  const Eigen::LLT<Eigen::Ref<Eigen::MatrixXd>> factor(energy);

  // what each unknown does to the stresses
  Front front{.blocks = blocksOf(place), .matrix = {}};
  const auto size = sizeOf(front.blocks);
  Eigen::MatrixXd loads = Eigen::MatrixXd::Zero(stresses, size);
  const auto columnsOf = [&](std::size_t block) {
    const auto before = std::ranges::find(front.blocks, block);
    const auto start = sizeOf(std::vector<std::size_t>(front.blocks.begin(), before));
    return loads.middleCols(start, blockSizes_[block]);
  };
  const Eigen::Matrix3d toSpace = volume / scale * jacobian;
  const auto faceFunctions = reference_.faceFunctions_;
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    if (!faceBlocks_[place][side].hasValue()) {
      continue;
    }
    const auto face = faceBlocks_[place][side].value();
    // (the face has the coordinates of the one of its cells that comes first)
    const bool isFirst = cell.neighbors[side].value() > place;
    Eigen::MatrixXd ofTraction(stresses, static_cast<Eigen::Index>(Cell::Dim) * faceFunctions);
    for (Eigen::Index component = 0; component < toSpace.rows(); ++component) {
      const auto& tractions = space.tractions[side];
      const Eigen::MatrixXd inSpace = toSpace(component, 0) * tractions[0] +
                                      toSpace(component, 1) * tractions[1] +
                                      toSpace(component, 2) * tractions[2];
      auto columns = ofTraction.middleCols(component * faceFunctions, faceFunctions);
      if (isFirst) {
        columns = inSpace;
      } else {
        columns.noalias() = inSpace * reference_.swapped_;
      }
    }
    columnsOf(face) = ofTraction;
    const auto along = [&](Eigen::Index direction) {
      Eigen::MatrixXd sum = Eigen::MatrixXd::Zero(stresses, faceFunctions);
      for (Eigen::Index component = 0; component < toSpace.rows(); ++component) {
        sum += frame_(component, direction) *
               ofTraction.middleCols(component * faceFunctions, faceFunctions);
      }
      return sum;
    };
    if (slipBlocks_[face].hasValue()) {
      // half of the slip on each side
      auto columns = columnsOf(slipBlocks_[face].value());
      const double half = isFirst ? 0.5 : -0.5;
      columns.leftCols(faceFunctions) = half * along(1);
      columns.rightCols(faceFunctions) = half * along(2);
    }
    if (place == 0 && side == patch_.side) {
      // (twice the area of the face in the middle is one)
      columnsOf(normalStressBlock_) = along(0);
    }
  }
  for (const auto block : amplitudeBlocks_) {
    if (std::ranges::binary_search(front.blocks, block)) {
      columnsOf(block) = space.amplitudes.transpose();
    }
  }

  factor.matrixL().solveInPlace(loads);
  front.matrix = Eigen::MatrixXd::Zero(size, size);
  front.matrix.selfadjointView<Eigen::Lower>().rankUpdate(loads.transpose());
  return front;
}

std::optional<StrengthCorrection::Elimination::Front>
    StrengthCorrection::Elimination::merge(const Front& first, const Front& second) const {
  // the displacements of the faces between both parts come first
  std::vector<std::size_t> blocks;
  std::ranges::set_intersection(first.blocks, second.blocks, std::back_inserter(blocks));
  std::erase_if(blocks, [&](std::size_t block) { return block >= slipBlocks_.size(); });
  const auto eliminated = sizeOf(blocks);
  std::vector<std::size_t> together;
  std::ranges::set_union(first.blocks, second.blocks, std::back_inserter(together));
  Front front;
  std::ranges::set_difference(together, blocks, std::back_inserter(front.blocks));
  blocks.insert(blocks.end(), front.blocks.begin(), front.blocks.end());

  std::vector<Eigen::Index> starts(blockSizes_.size(), -1);
  Eigen::Index size = 0;
  for (const auto block : blocks) {
    starts[block] = size;
    size += blockSizes_[block];
  }
  Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(size, size);
  for (const auto* part : {&first, &second}) {
    Eigen::Index column = 0;
    for (std::size_t j = 0; j < part->blocks.size(); ++j) {
      const auto columns = blockSizes_[part->blocks[j]];
      const auto toColumn = starts[part->blocks[j]];
      Eigen::Index row = column;
      for (std::size_t i = j; i < part->blocks.size(); ++i) {
        const auto rows = blockSizes_[part->blocks[i]];
        const auto toRow = starts[part->blocks[i]];
        const auto block = part->matrix.block(row, column, rows, columns);
        if (toRow >= toColumn) {
          matrix.block(toRow, toColumn, rows, columns) += block;
        } else {
          matrix.block(toColumn, toRow, columns, rows) += block.transpose();
        }
        row += rows;
      }
      column += columns;
    }
  }

  // Some displacements make no stress, so that the matrix is regular only after a small change;
  // these displacements do not touch the others.
  constexpr double Shift = 1e-12;
  auto leading = matrix.topLeftCorner(eliminated, eliminated);
  leading.diagonal().array() += Shift * leading.diagonal().mean();
  const Eigen::LLT<Eigen::Ref<Eigen::MatrixXd>> factor(leading);
  if (factor.info() != Eigen::Success) {
    return std::nullopt;
  }
  const auto left = size - eliminated;
  const auto coupling = matrix.bottomLeftCorner(left, eliminated);
  factor.matrixL().transpose().solveInPlace<Eigen::OnTheRight>(coupling);
  front.matrix = matrix.bottomRightCorner(left, left);
  front.matrix.selfadjointView<Eigen::Lower>().rankUpdate(coupling, -1);
  return front;
}

std::optional<StrengthCorrection::Elimination::Front>
    StrengthCorrection::Elimination::frontOf(std::size_t part) const {
  const auto cellCount = patch_.cells.size();
  if (part < cellCount) {
    return frontOfCell(part);
  }
  const auto& [first, second] = steps_[part - cellCount];
  const auto ofFirst = frontOf(first);
  const auto ofSecond = frontOf(second);
  if (!ofFirst.has_value() || !ofSecond.has_value()) {
    return std::nullopt;
  }
  return merge(*ofFirst, *ofSecond);
}

std::optional<Eigen::MatrixXd> StrengthCorrection::Elimination::run() const {
  const auto front = frontOf(patch_.cells.size() + steps_.size() - 1);
  if (!front.has_value()) {
    return std::nullopt;
  }

  // the slips come first, then the normal stress and the amplitudes
  const auto faceFunctions = reference_.faceFunctions_;
  const auto fieldCount = reference_.fieldCount_;
  Eigen::Index slips = 0;
  Eigen::MatrixXd normalStress;
  Eigen::MatrixXd amplitudes;
  Eigen::Index start = 0;
  for (const auto block : front->blocks) {
    if (block < normalStressBlock_) {
      slips += blockSizes_[block];
    } else if (block == normalStressBlock_) {
      normalStress = front->matrix.block(start, 0, faceFunctions, slips).transpose();
      amplitudes = Eigen::MatrixXd::Zero(slips, 2 * fieldCount);
    } else {
      amplitudes.middleCols(block == amplitudeBlocks_[0] ? 0 : fieldCount, fieldCount) =
          front->matrix.block(start, 0, fieldCount, slips).transpose();
    }
    start += blockSizes_[block];
  }

  // All patterns of the slip whose energy is one. Those that cost none have no stress, such as the
  // one in which both halves of the patch move past each other as a whole: they stay out.
  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> patterns(
      front->matrix.topLeftCorner(slips, slips));
  if (patterns.info() != Eigen::Success) {
    return std::nullopt;
  }
  constexpr double SmallestEnergy = 1e-9;
  const auto& energies = patterns.eigenvalues();
  const auto count = (energies.array() > SmallestEnergy * energies.maxCoeff()).count();
  const Eigen::MatrixXd withUnitEnergy =
      patterns.eigenvectors().rightCols(count) *
      energies.tail(count).cwiseSqrt().cwiseInverse().asDiagonal();
  normalStress = (withUnitEnergy.transpose() * normalStress).eval();
  amplitudes = (withUnitEnergy.transpose() * amplitudes).eval();

  Eigen::MatrixXd gram = Eigen::MatrixXd::Identity(2 * fieldCount, 2 * fieldCount);
  const auto& plus = patch_.cells.front();
  const std::array<std::size_t, 2> cells{0, minusCell_};
  const std::array<std::size_t, 2> sides{patch_.side,
                                         static_cast<std::size_t>(plus.neighborSides[patch_.side])};
  for (std::size_t i = 0; i < cells.size(); ++i) {
    const auto& cell = patch_.cells[cells[i]];
    if (cell.sideOfFields == sides[i]) {
      const auto at = static_cast<Eigen::Index>(i) * fieldCount;
      gram.block(at, at, fieldCount, fieldCount) =
          energyOf(cell).llt().solve(Eigen::MatrixXd::Identity(fieldCount, fieldCount));
    }
  }
  gram = (AmplitudeWeight * gram + amplitudes.transpose() * amplitudes).eval();
  const Eigen::LLT<Eigen::MatrixXd> factor(gram);
  Eigen::MatrixXd matrix = factor.solve(amplitudes.transpose() * normalStress).transpose();
  matrix.row(0).setZero();
  if (factor.info() != Eigen::Success || !matrix.allFinite()) {
    return std::nullopt;
  }
  return matrix;
}

std::optional<Eigen::MatrixXd> StrengthCorrection::matrix(const FacePatch& patch,
                                                          double poissonsRatio) const {
  return Elimination(*this, patch, poissonsRatio).run();
}

} // namespace seissol::dr

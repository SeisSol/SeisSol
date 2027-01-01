// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_NUMERICAL_PROJECTION_H_
#define SEISSOL_SRC_NUMERICAL_PROJECTION_H_

#include "Memory/MemoryAllocator.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <memory>
#include <optional>
#include <vector>

namespace seissol::numerical {

/**
 * @brief An affine map from the @c From -dimensional reference simplex into @c To -dimensional
 * space, i.e. @f$ y = o + M x @f$ .
 *
 * Used both for cell subdivision (From == To) and for embedding a face into the volume
 * (From == 2, To == 3).
 */
template <std::size_t From, std::size_t To = From>
struct AffineMap {
  std::array<double, To> offset{};
  //! matrix[i][j] = dy_i / dx_j
  std::array<std::array<double, From>, To> matrix{};

  static AffineMap identity() {
    static_assert(From == To, "The identity map requires From == To.");
    AffineMap map;
    for (std::size_t i = 0; i < To; ++i) {
      map.matrix[i][i] = 1;
    }
    return map;
  }

  /**
   * @brief Reconstructs the map from the images of the reference simplex vertices,
   * i.e. from @f$ f(0), f(e_1), \dots, f(e_{From}) @f$ .
   */
  static AffineMap fromVertices(const std::vector<std::array<double, To>>& vertices) {
    assert(vertices.size() == From + 1);
    AffineMap map;
    map.offset = vertices[0];
    for (std::size_t i = 0; i < To; ++i) {
      for (std::size_t j = 0; j < From; ++j) {
        map.matrix[i][j] = vertices[j + 1][i] - vertices[0][i];
      }
    }
    return map;
  }

  [[nodiscard]] std::array<double, To> operator()(const std::array<double, From>& point) const {
    std::array<double, To> result = offset;
    for (std::size_t i = 0; i < To; ++i) {
      for (std::size_t j = 0; j < From; ++j) {
        result[i] += matrix[i][j] * point[j];
      }
    }
    return result;
  }

  //! @brief Returns this ∘ inner.
  template <std::size_t Inner>
  [[nodiscard]] AffineMap<Inner, To> compose(const AffineMap<Inner, From>& inner) const {
    AffineMap<Inner, To> result;
    result.offset = (*this)(inner.offset);
    for (std::size_t i = 0; i < To; ++i) {
      for (std::size_t j = 0; j < Inner; ++j) {
        double sum = 0;
        for (std::size_t k = 0; k < From; ++k) {
          sum += matrix[i][k] * inner.matrix[k][j];
        }
        result.matrix[i][j] = sum;
      }
    }
    return result;
  }

  [[nodiscard]] std::vector<std::array<double, To>>
      apply(const std::vector<std::array<double, From>>& points) const {
    std::vector<std::array<double, To>> result;
    result.reserve(points.size());
    for (const auto& point : points) {
      result.emplace_back((*this)(point));
    }
    return result;
  }
};

/**
 * @brief A minimal dense row-major matrix, for setup code only.
 */
class DenseMatrix {
  public:
  DenseMatrix() = default;
  DenseMatrix(std::size_t rows, std::size_t cols) : rows_(rows), cols_(cols), data_(rows * cols) {}

  double& operator()(std::size_t row, std::size_t col) { return data_[row * cols_ + col]; }
  [[nodiscard]] double operator()(std::size_t row, std::size_t col) const {
    return data_[row * cols_ + col];
  }

  [[nodiscard]] std::size_t rows() const { return rows_; }
  [[nodiscard]] std::size_t cols() const { return cols_; }
  [[nodiscard]] const std::vector<double>& data() const { return data_; }

  //! @brief Returns this * other.
  [[nodiscard]] DenseMatrix multiply(const DenseMatrix& other) const;

  private:
  std::size_t rows_{};
  std::size_t cols_{};
  std::vector<double> data_;
};

namespace projection {

//! @brief How the source function is transferred onto the target points.
enum class Target {
  //! Evaluate the source function at the target points.
  Interpolate,
  //! L2-project the source function onto the Lagrange space spanned by the target points.
  Project
};

//! @brief Number of Dubiner basis functions of convergence order @p order .
constexpr std::size_t modalSize(std::size_t dim, std::size_t order) {
  std::size_t count = order;
  for (std::size_t i = 1; i < dim; ++i) {
    count *= order + i;
    count /= i + 1;
  }
  return count;
}

/**
 * @brief Enumerates the Dubiner multi-indices of convergence order @p order .
 *
 * The enumeration is by total degree; within one degree the last coordinate varies slowest and
 * the first coordinate takes up the remainder. This matches
 * basis_function::SampledBasisFunctions (Dim == 3) and basis_function::tri_dubiner (Dim == 2), and
 * therefore also the modal index order of the generated V2mTo2n / MV2nTo2m / v / vInv matrices.
 */
template <std::size_t Dim>
std::vector<std::array<unsigned, Dim>> modalIndices(std::size_t order);

struct Spec {
  //! Convergence order of the source representation.
  std::size_t order{1};
  Target target{Target::Interpolate};
  //! If set, the source is not given by its Dubiner (modal) coefficients, but by its values at
  //! nodes, and this is the matrix from them to the coefficients, i.e. the generated vInv resp.
  //! MV2nTo2m; shape: [modalSize][nodes].
  std::shared_ptr<const DenseMatrix> nodalToModal;
  //! If set, the derivative direction (in the coordinates of the source reference cell).
  std::optional<std::size_t> derivative;
};

/**
 * @brief Builds a single projection matrix, laid out row-major as [targetPoint][sourceCoefficient].
 *
 * @param referenceTargetPoints The target points on the @c From -dimensional reference simplex,
 *        i.e. the output of io::instance::geometry::points* for @p targetDegree .
 * @param targetDegree The polynomial degree of the target (Lagrange) space; only relevant for
 *        Target::Project.
 * @param map Maps the reference simplex of the target onto the source reference cell. For volume
 *        output this is the subcell map; for face output the subcell map composed with the
 *        face embedding.
 *
 * The number of columns is projection::modalSize(To, order), or the number of nodes if the source
 * is given by its values there, i.e. the nodal-to-modal transform is folded into the matrix.
 */
template <std::size_t From, std::size_t To>
DenseMatrix build(const std::vector<std::array<double, From>>& referenceTargetPoints,
                  std::size_t targetDegree,
                  const AffineMap<From, To>& map,
                  const Spec& spec);

/**
 * @brief The projection matrices for all subcells, stored in the memory layout expected by the
 * generated (Yateto) kernels, in reals of type `RealT`.
 *
 * The generated tensors are declared as [points][coefficients] with an aligned stride on the point
 * dimension; i.e. the address of entry (p, c) is p + c * leadingDimension .
 */
template <std::size_t From, std::size_t To, typename RealT>
class Table {
  public:
  Table() = default;

  /**
   * @param subcells One map per subcell (cf. io::instance::geometry::subdivideMaps).
   * @param leadingDimension The padded point count of the target tensor; obtain it from the
   *        generated metadata as tensor::X::size(...) / tensor::X::Shape[...][1] .
   */
  Table(const std::vector<AffineMap<From, To>>& subcells,
        const std::vector<std::array<double, From>>& referenceTargetPoints,
        std::size_t targetDegree,
        std::size_t leadingDimension,
        const Spec& spec);

  //! @brief The matrix for the given subcell.
  [[nodiscard]] const RealT* operator()(std::size_t subcell) const {
    assert(subcell < subcellCount_);
    return storage_.data() + subcell * subcellStride_;
  }

  [[nodiscard]] std::size_t subcellCount() const { return subcellCount_; }
  [[nodiscard]] std::size_t leadingDimension() const { return leadingDimension_; }
  //! @brief Total number of stored reals; mostly for diagnostics and tests.
  [[nodiscard]] std::size_t size() const { return storage_.size(); }

  private:
  std::size_t subcellCount_{};
  std::size_t leadingDimension_{};
  std::size_t subcellStride_{};
  memory::MemkindArray<RealT> storage_{memory::Memkind::Standard};
};

} // namespace projection

} // namespace seissol::numerical

#endif // SEISSOL_SRC_NUMERICAL_PROJECTION_H_

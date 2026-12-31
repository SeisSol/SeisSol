// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_FLUXNUMBERS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_FLUXNUMBERS_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <tuple>

namespace seissol::initializer {

/**
 * The numbers of the waves at the faces of a cell that a kernel of the device takes the flux of its
 * faces from, instead of from a matrix per face (FactoredFlux; kernels/waveflux.py in the
 * generator says which numbers those are, and what the flux makes of them).
 *
 * They are read off the matrices that the setup has formed (LocalIntegrationData::nApNm1), whatever
 * has gone into those: the material of the neighbor or a boundary condition. The flux is linear in
 * the numbers of a face, so the ones that come closest to a matrix are the solution of a small
 * linear system. Where they do not make up the matrix -- the flux is a Rusanov flux, or a condition
 * folds a map of its own into it --, the cell has no such numbers, and goes through the kernel with
 * the matrices.
 */
template <typename Cfg>
class FluxNumbers {
  public:
  using real = Real<Cfg>;
  static constexpr std::size_t FaceNumbers = FluxNumbersPerFace<Cfg>;
  static constexpr std::size_t CellNumbers = FluxNumbersPerCell<Cfg>;
  static constexpr std::size_t Quantities = tensor::AplusT<Cfg>::Shape[0];
  static constexpr std::size_t Lifted = tensor::AplusT<Cfg>::Shape[1];
  static_assert(tensor::faceFluxNumbers<Cfg>::size(0) == FaceNumbers);

  /// What the corrector of a face makes of the jump of the traces: a row for every quantity it
  /// reads, a column for every one it writes.
  using Operator = Eigen::Matrix<double, Quantities, Lifted>;

  /// The numbers of the medium of a cell: its Lame parameters lambda and mu, the speed of its
  /// shear waves, and by how much its pressure waves are faster.
  using Medium = std::array<double, 4>;

  /// The numbers a, b, da and db of a face, see kernels/waveflux.py.
  using Waves = std::array<double, 4>;

  static Medium mediumOf(const model::MaterialOf<Cfg>& material) {
    const double lambda = material.getLambdaBar();
    const double mu = material.getMuBar();
    const double shearSpeed = std::sqrt(mu / material.getDensity());
    const double pressureSpeed = std::sqrt((lambda + 2 * mu) / material.getDensity());
    return {lambda, mu, shearSpeed, pressureSpeed - shearSpeed};
  }

  /// The operator that the numbers of a face stand for.
  static Operator
      operatorOf(const Eigen::Vector3d& normal, const Medium& medium, const Waves& waves) {
    const auto [lambda, mu, shearSpeed, difference] = medium;
    const auto [shearTraction, shearVelocity, normalTraction, normalVelocity] = waves;
    Operator result = Operator::Zero();
    for (std::size_t q = 0; q < Quantities; ++q) {
      Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
      Eigen::Vector3d velocity = Eigen::Vector3d::Zero();
      if (q < VelocityOffset) {
        const auto [i, j] = Voigt[q];
        stress(i, j) = stress(j, i) = 1;
      } else {
        velocity(q - VelocityOffset) = 1;
      }
      const Eigen::Vector3d traction = stress * normal;
      const double extra =
          normalTraction * normal.dot(traction) + normalVelocity * normal.dot(velocity);
      const Eigen::Vector3d change =
          shearTraction * traction + shearVelocity * velocity + extra * normal;
      const double along = normal.dot(change);
      const Eigen::Matrix3d strain =
          (normal * change.transpose() + change * normal.transpose()) / 2;
      const Eigen::Matrix3d rate = lambda * along * Eigen::Matrix3d::Identity() + 2 * mu * strain;
      for (std::size_t p = 0; p < Voigt.size(); ++p) {
        const auto [i, j] = Voigt[p];
        result(q, p) = rate(i, j);
        for (std::size_t memory = MemoryOffset; memory < Lifted; memory += Voigt.size()) {
          result(q, memory + p) = strain(i, j);
        }
      }
      result.template block<1, Cell::Dim>(q, VelocityOffset) =
          shearSpeed * change + difference * along * normal;
    }
    return result;
  }

  /// Sets the numbers of a cell of the given material for the operators `data.nApNm1` of its faces,
  /// whose unit normals are `normals`. Returns whether they stand for these operators: a cell for
  /// which they do not has to keep the matrices.
  static bool set(const std::array<CoordinateT, Cell::NumFaces>& normals,
                  const model::MaterialOf<Cfg>& material,
                  LocalIntegrationData<Cfg>& data) {
    const Medium medium = mediumOf(material);
    static_assert(std::tuple_size_v<Medium> == CellNumbers);
    std::copy(medium.begin(), medium.end(), std::begin(data.cellFluxNumbers));
    const double impedance =
        std::sqrt(material.getDensity() * (material.getLambdaBar() + 2 * material.getMuBar()));
    bool holds = true;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const Operator matrix = operatorOfFace(data, face);
      const Operator sizes = sizesOf(matrix, impedance);
      auto* numbers = data.faceFluxNumbers[face];
      std::fill_n(numbers, FaceNumbers, real{0});
      const Eigen::Vector3d normal(normals[face].data());
      const auto waves = wavesOf(matrix, sizes, normal, medium);
      std::copy_n(normal.data(), Cell::Dim, numbers);
      std::copy(waves.begin(), waves.end(), numbers + Cell::Dim);
      // (rounded, as the kernels read them)
      Waves stored{};
      std::copy_n(numbers + Cell::Dim, stored.size(), stored.begin());
      holds = agree(operatorOf(normal, medium, stored), matrix, sizes) && holds;
    }
    return holds;
  }

  /// The operator of a face as the setup has formed it.
  static Operator operatorOfFace(LocalIntegrationData<Cfg>& data, std::size_t face) {
    const auto view = init::AplusT<Cfg>::view::create(data.nApNm1[face]);
    Operator result = Operator::Zero();
    for (std::size_t q = 0; q < Quantities; ++q) {
      for (std::size_t p = 0; p < Lifted; ++p) {
        if (view.isInRange(q, p)) {
          result(q, p) = view(q, p);
        }
      }
    }
    return result;
  }

  private:
  static constexpr std::array<std::array<std::size_t, 2>, 6> Voigt{
      {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
  static constexpr std::size_t VelocityOffset = Voigt.size();
  static constexpr std::size_t MemoryOffset = VelocityOffset + Cell::Dim;

  /// What the entries of the operator of a face are to be measured by: the largest one that makes
  /// something of the same unit. A velocity counts as the stress it goes with in a pressure wave of
  /// the cell, whose impedance is given. (A condition can leave nothing of the velocities, or of
  /// the stresses, but the rounding of what it has taken off.)
  static Operator sizesOf(const Operator& matrix, double impedance) {
    constexpr std::array<std::size_t, 4> Columns{0, VelocityOffset, MemoryOffset, Lifted};
    Operator result = Operator::Zero();
    for (std::size_t part = 0; part + 1 < Columns.size(); ++part) {
      const auto first = Columns[part];
      const auto count = Columns[part + 1] - first;
      if (count > 0) {
        const auto columns = matrix.middleCols(first, count).cwiseAbs();
        const double size =
            std::max(columns.topRows(VelocityOffset).maxCoeff(),
                     columns.bottomRows(Quantities - VelocityOffset).maxCoeff() / impedance);
        result.middleCols(first, count).topRows(VelocityOffset).setConstant(size);
        result.middleCols(first, count)
            .bottomRows(Quantities - VelocityOffset)
            .setConstant(size * impedance);
      }
    }
    return result;
  }

  /// Whether two operators are the same but for the rounding of the setup. Another flux differs by
  /// some percent at least.
  static bool agree(const Operator& a, const Operator& b, const Operator& sizes) {
    const double tolerance = std::sqrt(static_cast<double>(std::numeric_limits<real>::epsilon()));
    return ((a - b).cwiseAbs().array() <= tolerance * sizes.array()).all();
  }

  /// The numbers of a face that come closest to an operator, with its entries in
  /// relation to their sizes (sizesOf). In an elastic medium without shear waves, only the sums
  /// a + da and b + db count, and they are shared out evenly: but for the rounding, either number
  /// does the same. (Told apart by that, they would come out as two large ones that cancel, of
  /// which a kernel in single precision keeps nothing.)
  static Waves wavesOf(const Operator& matrix,
                       const Operator& sizes,
                       const Eigen::Vector3d& normal,
                       const Medium& medium) {
    const Operator scale =
        sizes.unaryExpr([](double size) -> double { return size > 0 ? 1 / size : 0; });
    // a and da take the stresses, b and db the velocities: two systems of two unknowns
    Waves result{};
    for (std::size_t input = 0; input < 2; ++input) {
      Eigen::Matrix<double, Quantities * Lifted, 2> columns;
      for (std::size_t wave = 0; wave < 2; ++wave) {
        Waves unit{};
        unit[input + 2 * wave] = 1;
        const Operator part = operatorOf(normal, medium, unit).cwiseProduct(scale);
        columns.col(wave) = Eigen::Map<const Eigen::VectorXd>(part.data(), part.size());
      }
      // (what the other quantities make is not among these columns)
      Operator scaled = matrix.cwiseProduct(scale);
      if (input == 0) {
        scaled.bottomRows(Quantities - VelocityOffset).setZero();
      } else {
        scaled.topRows(VelocityOffset).setZero();
      }
      Eigen::CompleteOrthogonalDecomposition<decltype(columns)> system;
      system.setThreshold(10 * static_cast<double>(std::numeric_limits<real>::epsilon()));
      system.compute(columns);
      const Eigen::Vector2d solution =
          system.solve(Eigen::Map<const Eigen::VectorXd>(scaled.data(), scaled.size()));
      result[input] = solution(0);
      result[input + 2] = solution(1);
    }
    return result;
  }
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_FLUXNUMBERS_H_

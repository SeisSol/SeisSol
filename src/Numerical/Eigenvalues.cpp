// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Eigenvalues.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

namespace seissol::eigenvalues {

namespace {

template <typename MatrixT>
MatrixT rightSingularVectorsOf(const MatrixT& m) {
  return Eigen::JacobiSVD<MatrixT>(m, Eigen::ComputeFullV).matrixV();
}

template <typename MatrixT>
MatrixT orthonormalBasisOf(const MatrixT& spanning) {
  return Eigen::HouseholderQR<MatrixT>(spanning).householderQ() *
         MatrixT::Identity(spanning.rows(), spanning.cols());
}

} // namespace

Decomposition decompose(const Eigen::MatrixXcd& m) {
  const Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solver(m);
  return {.values = solver.eigenvalues(), .vectors = solver.eigenvectors()};
}

Eigen::MatrixXd rightSingularVectors(const Eigen::MatrixXd& m) { return rightSingularVectorsOf(m); }

Eigen::MatrixXcd rightSingularVectors(const Eigen::MatrixXcd& m) {
  return rightSingularVectorsOf(m);
}

Eigen::MatrixXd orthonormalBasis(const Eigen::MatrixXd& spanning) {
  return orthonormalBasisOf(spanning);
}

Eigen::MatrixXcd orthonormalBasis(const Eigen::MatrixXcd& spanning) {
  return orthonormalBasisOf(spanning);
}

} // namespace seissol::eigenvalues

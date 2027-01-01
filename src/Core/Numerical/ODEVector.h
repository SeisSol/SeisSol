// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_NUMERICAL_ODEVECTOR_H_
#define SEISSOL_SRC_CORE_NUMERICAL_ODEVECTOR_H_

#include <cstddef>
#include <utility>
#include <vector>

namespace seissol::ode {

/**
 * A simple vector, patched together from multiple smaller vectors.
 * Can be used as data type for different ODE solvers.
 * It does not allocate but rather uses pre-allocated storages.
 * For examples, see unit test ODEInt.t.h.
 * @tparam RealT the type of the entries
 */
template <typename RealT>
class ODEVector {
  std::vector<RealT*> storages_;
  std::vector<std::size_t> sizes_;
  std::vector<std::size_t> offsets_;

  [[nodiscard]] std::pair<std::size_t, std::size_t> index(std::size_t idx) const;

  public:
  ODEVector() = default;

  /**
   *
   * @param storages a vector of pointers to arrays of RealT which are used as storage
   * @param sizes a vector of size_t that gives the size of the storages
   */
  ODEVector(std::vector<RealT*> storages, std::vector<std::size_t> sizes);

  /**
   * Updates storages and sizes
   * @param newStorages
   * @param newSizes
   */
  void updateStoragesAndSizes(std::vector<RealT*> newStorages, std::vector<std::size_t> newSizes);

  /**
   * @param storageIdx an index of the subarray
   * @return pair of storage pointer and size
   */
  std::pair<RealT*, size_t> getSubvector(size_t storageIdx);

  /**
   * @param idx an array index (of combined vector)
   * @return reference to entry at index idx (considering all storages)
   */
  RealT& operator[](std::size_t idx);

  /**
   * @param idx an array index (of combined vector)
   * @return const reference to entry at index idx (considering all storages)
   */
  const RealT& operator[](std::size_t idx) const;

  /**
   * Computes this += rhs in-place.
   * @param rhs a vector with storages of the same sizes
   * @return reference to this
   */
  ODEVector& operator+=(ODEVector& rhs);

  /**
   * Computes this *= scalar in-place.
   * @param scalar a real scaling factor
   * @return reference to this
   */
  ODEVector& operator*=(RealT scalar);

  /**
   * Copies the values from the given ODEVector
   * @param other a vector with storages of the same sizes
   * @return reference to this
   */
  ODEVector& copyFrom(const ODEVector& other);

  //
  /**
   * Computes this += weight * rhs inplace
   * @param weight a scalar factor
   * @param rhs a reference to another ODEVector
   */
  void weightedAddInplace(RealT weight, const ODEVector& rhs);

  /**
   *
   * @param other
   * @param useLInfNorm
   * @return returns either the L2 difference between this and other
   * or the LInf difference if useLInfNorm is true
   */
  RealT normDifferenceTo(ODEVector& other, bool useLInfNorm = true);

  /**
   * @return the L2 norm of this
   */
  RealT l2Norm();

  /**
   * Prints out entries of this. For debugging.
   */
  void print();
};

} // namespace seissol::ode

#endif // SEISSOL_SRC_CORE_NUMERICAL_ODEVECTOR_H_

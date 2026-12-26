// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_KERNELS_OPERANDOF_H_
#define SEISSOL_SRC_CORE_KERNELS_OPERANDOF_H_

#include <type_traits>
#include <yateto/KernelOperand.h>

namespace seissol::kernels {

/**
 * The operands of the generated kernels that are one of the tensors `TensorT` of the configuration
 * `Cfg`. A record of a storage says with it where it holds them, in functions `at`:
 *
 *   const auto& at(kernels::OperandOf<Cfg, tensor::star>, std::size_t dim) const {
 *     return starMatrices[dim];
 *   }
 *
 * The index of an operand in its family comes last; before it, a record may ask for another one,
 * e.g. for the face that the operand belongs to (see heldBy in Operands.h). A tensor that the
 * configuration does not have (`void`) is the operand of no kernel.
 */
template <typename Cfg, template <typename> class... TensorT>
struct OperandOf {
  template <typename OperandT, yateto::Access Use>
    requires(std::is_same_v<OperandT, TensorT<Cfg>> || ...)
  // (a kernel names an operand by the tensor and by how it uses it, which is all the same here)
  // NOLINTNEXTLINE(misc-explicit-constructor)
  constexpr OperandOf(yateto::KernelOperand<OperandT, Use> /*operand*/) {}
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_CORE_KERNELS_OPERANDOF_H_

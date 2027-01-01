// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_VARIANTS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_VARIANTS_H_

#include <algorithm>
#include <cstddef>

namespace seissol::geometry {
class MeshReader;
} // namespace seissol::geometry

namespace seissol::initializer::parameters {
struct RunConfigs;
} // namespace seissol::initializer::parameters

namespace seissol::initializer {

/**
 * The highest order g of the map of a curved cell in which a scheme of the order `order` keeps a
 * constant stress constant to round-off.
 *
 * On such a cell, the normals of the faces and the cofactor matrix have the degree 2 (g - 1). The
 * flux of a constant stress through a face, against a function of the basis, has that degree and
 * order - 1 more; the volume term, against the derivative of one, a degree less than the flux. The
 * rules integrate a degree of 2 (order - 1) exactly, the one of a face at least a degree of 4 (see
 * codegen/kernels/facerule.py). In a cell of a higher order, a constant stress makes an error of
 * the order of the scheme (see docs/curvilinear-elements.rst).
 */
constexpr auto exactGeometryOrder(std::size_t order) -> std::size_t {
  return std::max<std::size_t>((order + 1) / 2, 2);
}

/**
 * The variants the cells of the partitioned mesh compute in (Element::variant, see
 * OperatorVariant), from what each needs itself, which was decided with its time step:
 *
 * - a cell next to one whose material varies inside it takes at least the nodal variant: the flux
 *   of their common face is formed at the points of the face on both sides, from the material of
 *   both sides there, and only a nodal cell forms it so; where its own material does not vary, its
 *   samples agree, and the face it shares with a cell of the base forms the flux the base forms;
 * - the two sides of a fault face take the higher of their variants, since a face of a fault does
 *   not lie between two variants of one configuration (dr::FaultConvertible); so does a cell next
 *   to one of its own configuration for which the run chose a companion (RunConfigs).
 *
 * And with those, in the configurations `runConfigs` of the run, which cells are weight-adjusted
 * (Element::weightAdjusted): the ones whose material asked for it with their time step, every cell
 * of a companion that lifts its fluxes in no other way (kernels::alwaysWeightAdjusted), and a cell
 * of a companion with a face towards a medium of another kind, whose corrector does not either
 * (kernels::weightAdjustedTowards).
 *
 * Exchanges both with the neighbouring ranks as it goes (the ghost metadata of the mesh), and
 * leaves the ghost cells with their final ones.
 */
void closeVariants(geometry::MeshReader& meshReader, const parameters::RunConfigs& runConfigs);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_VARIANTS_H_

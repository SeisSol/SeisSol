// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_LAYERDECAY_H_
#define SEISSOL_SRC_CORE_GEOMETRY_LAYERDECAY_H_

#include "Core/Geometry/AbsorbingLayer.h"

#include <vector>

namespace seissol::geometry {

class MeshReader;

/**
 * How fast the waves decay in the layers at the absorbing boundary (see AbsorbingLayer::decay()),
 * at the vertices of the cells of this rank, four for each cell: zero outside of the layers.
 *
 * In the cells that SeisSol has put in front of the boundary (see extrude()), the depth of a vertex
 * is that of its cell in the layer. In a layer without such cells, it goes by the distance of the
 * vertex from the closest face with the layer, also if the face is on another rank: from 0 at the
 * thickness of the layer to 1 at the face. The largest value counts where layers overlap. None of
 * them depends on the number of ranks.
 *
 * Collective.
 */
std::vector<double> layerDecays(const MeshReader& mesh,
                                const initializer::parameters::AbsorbingLayerParameters& layers);

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_LAYERDECAY_H_

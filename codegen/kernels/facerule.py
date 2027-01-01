# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The points of a face a flux that varies along it is integrated at: those of
a symmetric rule, with what reads a field there and integrates against it.
"""

import numpy as np
from kernels.basis import dense, withoutRounding
from yateto import Tensor
from yateto.input import parseJSONMatrixFile
from yateto.type import Datatype
from yateto.util import create_collection

#: The points and the weights are read by the host, which queries the material
#: there, so they keep the orientation of the file in every build, and are in
#: double precision in every configuration, see matrices().
READ_BY_HOST = ("faceQuadPoints", "faceQuadWeights")

#: The lowest order whose own rule carries a constant stress through a quadratic
#: face, see matrices().
LOWEST_ORDER = 3


def matrices(matricesDir, order, transpose, alignStride):
    """The tensors of the rule, as a collection.

    The file of an order has the rule that is exact for the product of two
    functions of the face basis, of degree 2 (order - 1). A curved face brings
    its normal along, which has the degree two on a quadratic cell, so the flux
    of a constant stress against one function has the degree order + 1. Every
    rule integrates that but the one of order 2, with which a constant stress
    would set a curved cell in motion. So order 2 takes the points of order 3.
    Its functions are linear along a face: the values at the three points of its
    own file give those at any other.

    An order has the same points in all configurations of a build, also in those
    in single precision, to the last bit. Next to cells of another order, the
    material of a cell is sampled at the points of these, once for all of them:
    if the points of two precisions differed, even by rounding, the samples
    would depend on which cells a rank has.
    """
    tensors = _tensors(matricesDir, order, transpose, alignStride)
    for name in READ_BY_HOST:
        tensors[name] = Tensor(
            name,
            tensors[name].shape(),
            spp=tensors[name].values(),
            datatype=Datatype.F64,
        )
    return tensors


def _tensors(matricesDir, order, transpose, alignStride):
    """The tensors of matrices() in the precision of the configuration."""

    def read(fileOrder, **layout):
        return parseJSONMatrixFile(
            f"{matricesDir}/face-sq-matrices-{fileOrder}.json", {}, **layout
        )

    def transposed(name):
        return transpose(name) and name not in READ_BY_HOST

    if order >= LOWEST_ORDER:
        return read(order, transpose=transposed, alignStride=alignStride)

    def linear(points):
        return np.column_stack([np.ones(len(points)), points])

    own, rule = read(order), read(LOWEST_ORDER)
    points, weights = dense(rule.faceQuadPoints), dense(rule.faceQuadWeights)
    onto = linear(points) @ np.linalg.inv(linear(dense(own.faceQuadPoints)))
    values = onto @ dense(own.V2mToFaceQuad)

    def tensor(name, matrix):
        matrix = withoutRounding(matrix, 1e-14)
        if transposed(name):
            matrix = matrix.T
        return Tensor(
            name,
            matrix.shape,
            spp={
                index: repr(float(value))
                for index, value in np.ndenumerate(matrix)
                if value != 0.0
            },
            alignStride=alignStride(name),
        )

    raised = {
        "faceQuadPoints": points,
        "faceQuadWeights": weights,
        "V2mToFaceQuad": values,
        "VFaceQuadTo2m": values.T * weights,
        **{trace.name(): onto @ dense(trace) for trace in own.V3mToFaceQuad.values()},
    }
    return create_collection(
        {name: tensor(name, matrix) for name, matrix in raised.items()}
    )

# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
"""The sponge: the cells of a layer lose their waves on the way through it.

In the layer, all unknowns of a cell decay at one rate sigma, which varies in
space, besides what the waves do to them:

    dq/dt + A dq/dx = -sigma q.

As all of them decay alike, the impedance of the medium does not change, and a
wave that travels straight into the layer sends nothing back.

A cell takes that after each correction, by the factor exp(-sigma dt) over the
timestep. Between the vertices of the cell, at which sigma is given, the factor
is interpolated linearly, and its product with the polynomials of the cell is
projected onto them (L2). The factor is positive and at most one, and a
projection makes nothing larger. So the sponge takes energy out of a cell
whatever sigma dt is, and needs no smaller timestep; and where sigma is the same
everywhere, it is exact.
"""

import numpy as np
import yateto.functions as yf
from kernels.common import (
    generate_kernel_name_prefix,
    numpy_to_tensor,
    tensor_to_numpy,
)
from kernels.multsim import OptionalDimTensor
from yateto import Scalar, Tensor

#: The vertices of a tetrahedron.
VERTICES = 4


def vertex_products(aderdg):
    """The products of the basis functions phi_l with the linear functions
    lambda_m, one at the vertex m of the reference cell and zero at the others,
    projected onto the basis: T[k, l, m], so that

        lambda_m phi_l = sum_k T[k, l, m] phi_k,

    up to a function that is orthogonal to the basis."""
    # as the mathematics has them, whichever way a build stores them
    orient = np.transpose if aderdg.multipleSimulations > 1 else np.asarray
    evaluate = orient(tensor_to_numpy(aderdg.db.evalAtQP))
    project = orient(tensor_to_numpy(aderdg.db.projectQP))
    points = orient(tensor_to_numpy(aderdg.db.vNodes))
    # (the vertices are the origin and the three unit points)
    linear = np.column_stack([1.0 - points.sum(axis=1), points])
    products = np.einsum("kq,ql,qm->klm", project, evaluate, linear)
    # the four functions sum up to one, and so do their products to the identity;
    # and the basis functions of higher degree, that a product has no part in,
    # are left with rounding
    products[np.abs(products) < 1e-13 * np.abs(products).max()] = 0.0
    return products


def temporary_like(state, name):
    """A temporary tensor of the shape of `state`."""
    shape = state.shape()
    if state.hasOptDim():
        shape = shape[: state.optPos()] + shape[state.optPos() + 1 :]
    return OptionalDimTensor(
        name,
        state.optName(),
        state.optSize(),
        state.optPos(),
        shape,
        alignStride=True,
        temporary=True,
    )


def addKernels(generator, aderdg, targets):
    """Adds the kernel `sponge`: the unknowns of a cell after the decay over one
    timestep (spongeTimestep), with the rates at the vertices of the cell
    (spongeRate)."""
    basis = aderdg.num3DBasisFunctions()
    products = vertex_products(aderdg)
    if aderdg.multipleSimulations > 1:
        products = products.transpose(1, 0, 2)
    spongeProducts = numpy_to_tensor(
        "spongeProducts",
        products,
        alignStride=aderdg.alignStride("spongeProducts"),
    )
    spongeRate = Tensor("spongeRate", (VERTICES,))
    timestep = Scalar("spongeTimestep")

    # the share of its amplitude that the state loses at each vertex, and the
    # operator that gives what the polynomials lose
    loss = Tensor("spongeLoss", (VERTICES,), temporary=True)
    decay = Tensor(
        "spongeDecay",
        (basis, basis),
        temporary=True,
        alignStride=aderdg.alignStride("spongeDecay"),
    )
    statements = [
        loss["m"] <= -yf.expm1(-timestep * spongeRate["m"]),
        decay[aderdg.t("kl")] <= spongeProducts[aderdg.t("kl") + "m"] * loss["m"],
    ]

    # the memory variables of an attenuating material belong to its waves
    waves = [(aderdg.Q, "spongeLost", "p")]
    if hasattr(aderdg, "Qane"):
        waves.append((aderdg.Qane, "spongeLostAne", "pn"))
    for state, name, columns in waves:
        lost = temporary_like(state, name)
        statements += [
            lost[f"k{columns}"] <= decay[aderdg.t("kl")] * state[f"l{columns}"],
            state[f"k{columns}"] <= state[f"k{columns}"] - lost[f"k{columns}"],
        ]

    for target in targets:
        generator.add(
            f"{generate_kernel_name_prefix(target)}sponge", statements, target=target
        )

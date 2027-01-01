# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Weak symmetry of the stress in the cells at a fault.

Where two faces of a cell meet, the symmetry of the stress ties their tractions together:
m.(sigma n) = n.(sigma m) along the edge, for the normals n and m of the faces. At a fault, whose
shear traction jumps from face to face where it slips, that forces jumps of the normal stress which
no fault has. So the cell on either side of a fault face gets a few more stress fields

    tau_i = S_i + W_i,        S_i symmetric, W_i antisymmetric,

for which the symmetry holds only against the polynomials of the degree N of the cell: one for each
polynomial of degree N in m.(tau n) along each of the three edges of the fault face. They are of
degree N + 1, have no traction on the other three faces of the cell -- nothing but the fault and the
velocities of the cell notice them --, one of degree N on the fault, and a divergence of degree
N - 1. With their amplitudes a_i, and with X_i, the projection of S_i on the degree N,

    total stress              sigma_n + sum a_i tau_i      (sigma_n is what the neighbors see)
    degrees of freedom        sigma_s = sigma_n + sum a_i X_i
    conserved with the wave   g_i = (C^-1 sigma, S_i) + (W, W_i) / (2 G)
                              g_i' = <v*, tau_i n> - (v, div tau_i)
                                   = <v* - v, tau_i n> + (grad v, X_i)

where ( , ) is the integral over the cell, < , > the one over the fault face with the outward normal
n, and v* the velocity of the cell's side of the fault, as the friction leaves it. The amplitudes
stand still during the prediction of a step; the correction moves them by

    R ( <int v* - v dt, tau_i n>
        + (C^-1 (sigma(t + dt) - sigma(t) of the prediction - change of sigma_s by the fluxes), S_i)),

R the inverse of (C^-1 S_i, S_j) + (W_i, W_j) / (2 G) - (C^-1 X_i, X_j).

The fields of a cell come from those of the reference cell, tau = F tau' F^T / s, with the Jacobian
F of the map of the cell and s = det(F)^(2/3), so that the amplitudes are stresses. That keeps the
symmetric and the antisymmetric part apart, the faces without a traction without one, and
div tau = F div' tau' / s.
"""

from typing import NamedTuple

import numpy as np
from kernels import dubiner
from kernels.common import (
    generate_kernel_name_prefix,
    numpy_to_tensor,
    tensor_to_numpy,
)
from kernels.multsim import OptionalDimTensor
from kernels.quantities import QuantityKind
from yateto import Scalar, Tensor, simpleParameterSpace
from yateto.input import parseJSONMatrixFile
from yateto.type import Datatype

# The namespaces of the kernels and of their tensors. (Two, as the tensors that the kernels share with
# the others are not found from within a namespace that has tensors of its own.)
KERNEL_NAMESPACE = "weakSymmetry"
NAMESPACE = "weakSymmetryFields"

# what the code names of all this, whatever the configuration (see tensorNames)
TENSORS = (
    "above",
    "amplitude",
    "atPoints",
    "faceToPoints",
    "forFaces",
    "imposed",
    "imposedForFields",
    "misfit",
    "ofFault",
    "pointsToFace",
    "saved",
    "solve",
    "strainForFields",
    "stressOfFields",
    "tractionAboveF64",
    "tractionF64",
    "tractionOfFields",
    "velocityForFields",
    "velocityOfForce",
    "within",
)
KERNELS = (
    "startPrediction",
    "endPrediction",
    "endVolume",
    "startCorrection",
    "endCorrection",
    "addTraction",
)
# for the outputs, on the host
HOST_KERNELS = ("addTractionAbove",)

# the corners of the reference cell, and those of its faces (MeshTools::FACE2NODES)
CORNERS = np.vstack([np.zeros(3), np.eye(3)])
FACES = ((0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3))

# the components of a symmetric tensor in the order of the quantities, and those of the axial vector
# of an antisymmetric one, W_ij = -W_ji
SYMMETRIC = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))
ANTISYMMETRIC = ((1, 2), (2, 0), (0, 1))


def faceCorners(side):
    """Return the corners of a face of the reference cell (3 x 3), in the order of FACES."""
    return CORNERS[list(FACES[side])]


def outwardNormal(side):
    """Return the outward normal of a face of the reference cell, as long as twice its area."""
    a, b, c = faceCorners(side)
    normal = np.cross(b - a, c - a)
    return normal * np.sign(normal @ ((a + b + c) / 3 - CORNERS.mean(axis=0)))


def facePoints(side, relation, points):
    """Return points of the reference cell from coordinates on a fault face, which are those of its
    plus side (relation 0); its minus side (relation 1) sees them with the coordinates swapped.
    """
    a, b, c = faceCorners(side)
    x, y = (points if relation == 0 else points[:, ::-1]).T[:, :, None]
    return a + x * (b - a) + y * (c - a)


def symmetricMap(F):
    """Return the matrix K (6 x 6) of S = F S' F^T on the components of SYMMETRIC."""
    K = np.empty((6, 6))
    for row, (c, d) in enumerate(SYMMETRIC):
        for column, (i, j) in enumerate(SYMMETRIC):
            K[row, column] = F[c, i] * F[d, j]
            if i != j:
                K[row, column] += F[c, j] * F[d, i]
    return K


class ReferenceFields(NamedTuple):
    """The fields of one side of the reference cell. Coefficients are those of the basis functions
    of kernels.dubiner: functions x components x fields."""

    count: int
    #: X_i, of degree N, in the components of SYMMETRIC
    held: np.ndarray
    #: symmetric, of degree N, with the divergence of tau_i
    shift: np.ndarray
    #: S_i (6) and W_i (3), of degree N + 1
    symmetric: np.ndarray
    antisymmetric: np.ndarray
    #: -(X_i, d phi_k / dx_j) / (phi_k, phi_k): what the fields do to the momentum
    force: np.ndarray
    #: tau_i n on the side, n as outwardNormal: face functions x 3 x fields, in the coordinates of
    #: the local side
    traction: np.ndarray
    #: (tau_i - X_i) n there, which is of degree N as well: what the degrees of freedom lack
    tractionAbove: np.ndarray
    #: (phi_k, phi_k)
    mass: np.ndarray


def fieldsPerEdge(order):
    """Return the number of polynomials along an edge of the fault face whose m.(tau n) the fields
    can take: all of degree N, but only the constants for N = 1."""
    return order if order > 2 else 1


def fieldCount(order):
    """Return the number of fields of a cell: those of the three edges of its fault face."""
    return 3 * fieldsPerEdge(order)


def referenceFields(order, side):
    """Return the fields of the given side of the reference cell.

    The field of an edge and a Legendre polynomial has that polynomial as m.(tau n) along the edge
    and none along the other two edges of the fault face. Of all these, it is the one with the least
    energy in a regular tetrahedron of a Poisson solid. That fixes it, whatever the enumeration of
    the corners; in another cell it is not the one with the least energy, but nearly so, and all
    cells share their matrices.
    """
    N = order - 1
    Q = N + 1
    basis = dubiner.count(N)
    functions = dubiner.count(Q)
    lower = dubiner.count(N - 1)
    above = functions - basis

    points, weights = dubiner.rule(2 * Q)
    phi, gradient = dubiner.sample(Q, points)
    mass = weights @ phi**2
    norm = np.sqrt(mass)
    # from here on with orthonormal functions psi = phi / norm: (psi_k, d psi_l / dx_j)
    derivative = np.einsum(
        "p,pk,plj->jkl",
        weights,
        phi[:, :basis] / norm[:basis],
        gradient / norm[:, None],
    )

    # the unknowns: the coefficients of S, then those of W, which has degree N + 1 only (it is
    # orthogonal to the degree N)
    unknowns = 6 * functions + 3 * above

    def product(vector, matrix):
        """Return the matrix of the rows of `matrix` (rows x functions) applied to tau . vector:
        rows x 3 x unknowns, for a vector, or for a matrix for each of its three components.
        """
        vector = [np.asarray(v) for v in vector]
        matrices = matrix if isinstance(matrix, (list, tuple)) else [matrix] * 3
        result = np.zeros((len(matrices[0]), 3, unknowns))
        for k, (i, j) in enumerate(SYMMETRIC):
            columns = slice(k * functions, (k + 1) * functions)
            result[:, i, columns] += vector[j] * matrices[j]
            if i != j:
                result[:, j, columns] += vector[i] * matrices[i]
        for k, (i, j) in enumerate(ANTISYMMETRIC):
            columns = slice(6 * functions + k * above, 6 * functions + (k + 1) * above)
            result[:, i, columns] += vector[j] * matrices[j][:, basis:]
            result[:, j, columns] -= vector[i] * matrices[i][:, basis:]
        return result

    conditions = []
    # no traction on the other faces, and one of degree N on the fault: its moments with
    # polynomials on the face, orthonormal and in the order of their degree
    facePts, faceWeights = dubiner.rule(2 * Q, dim=2)
    monomials = np.column_stack(
        [
            facePts[:, 0] ** (d - j) * facePts[:, 1] ** j
            for d in range(Q + 1)
            for j in range(d + 1)
        ]
    )
    root = np.sqrt(faceWeights)[:, None]
    polynomials, _ = np.linalg.qr(root * monomials)
    for face in range(4):
        values, _ = dubiner.sample(Q, facePoints(face, 0, facePts))
        moments = polynomials.T @ (root * values / norm)
        if face == side:
            moments = moments[dubiner.count(N, dim=2) :]
        conditions.append(product(outwardNormal(face), moments))
    # a divergence of degree N - 1
    conditions.append(product(np.ones(3), [d[lower:] for d in derivative]))
    conditions = [c.reshape(-1, unknowns) for c in conditions]
    fixed = sum(len(c) for c in conditions)

    # m.(tau n) along the edges of the fault face, in Legendre polynomials
    linePoints, lineWeights = np.polynomial.legendre.leggauss(Q + 1)
    legendre = np.stack(
        [
            (2 * k + 1) / 2 * np.polynomial.legendre.Legendre.basis(k)(linePoints)
            for k in range(fieldsPerEdge(order))
        ]
    )
    for face in range(4):
        if face == side:
            continue
        a, b = (CORNERS[c] for c in FACES[side] if c in FACES[face])
        values, _ = dubiner.sample(Q, (a + b) / 2 + np.outer(linePoints / 2, b - a))
        moments = (legendre * lineWeights) @ (values / norm)
        conditions.append(
            np.einsum(
                "i,kix->kx",
                outwardNormal(face),
                product(outwardNormal(side), moments),
            )
        )
    conditions = np.vstack(conditions)
    count = len(conditions) - fixed
    assert count == fieldCount(order)

    # the energy in the regular tetrahedron: C^-1 S : S + W : W / (2 G), here with G = 1
    regular = np.array(
        [[1, 1 / 2, 1 / 2], [0, np.sqrt(3) / 2, np.sqrt(3) / 6], [0, 0, np.sqrt(6) / 3]]
    )
    K = symmetricMap(regular)
    compliance = np.diag([1.0, 1, 1, 2, 2, 2])
    compliance[:3, :3] -= 1 / 5
    cofactor = np.linalg.det(regular) * np.linalg.inv(regular).T
    energyS = np.linalg.cholesky(K.T @ (compliance / 2) @ K)
    energyW = np.linalg.cholesky(cofactor.T @ cofactor)
    # x = scale y turns the energy into |y|^2, so that the smallest y is wanted
    scale = np.zeros((unknowns, unknowns))
    s, w = slice(0, 6 * functions), slice(6 * functions, unknowns)
    scale[s, s] = np.kron(np.linalg.inv(energyS).T, np.eye(functions))
    scale[w, w] = np.kron(np.linalg.inv(energyW).T, np.eye(above))
    orthogonal, triangular = np.linalg.qr((conditions @ scale).T)
    # the conditions do not depend on each other, so that this needs no choice of a rank
    diagonal = np.abs(np.diag(triangular))
    assert diagonal.min() > 1e-6 * diagonal.max()
    wanted = np.zeros((len(conditions), count))
    wanted[fixed:] = np.eye(count)
    fields = scale @ (orthogonal @ np.linalg.solve(triangular.T, wanted))

    symmetric = fields[s].reshape(6, functions, count).transpose(1, 0, 2)
    antisymmetric = np.zeros((functions, 3, count))
    antisymmetric[basis:] = fields[w].reshape(3, above, count).transpose(1, 0, 2)
    held = symmetric[:basis]

    # the smallest symmetric fields of degree N with the same divergence
    divergence = np.einsum(
        "kix,xf->kif", product(np.ones(3), list(derivative)), fields
    )[:lower]
    ofSymmetric = np.zeros((lower, 3, 6, basis))
    for k, (i, j) in enumerate(SYMMETRIC):
        ofSymmetric[:, i, k] += derivative[j][:lower, :basis]
        if i != j:
            ofSymmetric[:, j, k] += derivative[i][:lower, :basis]
    q, r = np.linalg.qr(ofSymmetric.reshape(3 * lower, 6 * basis).T)
    shift = q @ np.linalg.solve(r.T, divergence.reshape(3 * lower, count))
    shift = shift.reshape(6, basis, count).transpose(1, 0, 2)

    # (X_i, d psi_k / dx_j)
    pushed = np.zeros((basis, 3, count))
    for k, (i, j) in enumerate(SYMMETRIC):
        pushed[:, i] += derivative[j][:, :basis].T @ held[:, k]
        if i != j:
            pushed[:, j] += derivative[i][:, :basis].T @ held[:, k]

    # tau_i n on the fault face
    facePhi = dubiner.sampleFace(N, facePts)
    values, _ = dubiner.sample(Q, facePoints(side, 0, facePts))
    moments = np.einsum("p,pj,pl->jl", faceWeights, facePhi, values / norm)
    moments /= (faceWeights @ facePhi**2)[:, None]
    ofUnknowns = product(outwardNormal(side), moments)
    traction = np.einsum("jix,xf->jif", ofUnknowns, fields)
    alone = np.array(fields)
    alone[s].reshape(6, functions, count)[:, :basis] = 0
    tractionAbove = np.einsum("jix,xf->jif", ofUnknowns, alone)

    def cleaned(table):
        # what is zero up to rounding becomes zero, so that the tables have the same entries
        # wherever they are computed
        return np.where(np.abs(table) < 1e-12 * np.abs(table).max(), 0.0, table)

    def coefficients(table):
        return cleaned(table / norm[: len(table), None, None])

    return ReferenceFields(
        count=count,
        held=coefficients(held),
        shift=coefficients(shift),
        symmetric=coefficients(symmetric),
        antisymmetric=coefficients(antisymmetric),
        force=coefficients(-pushed),
        traction=cleaned(traction),
        tractionAbove=cleaned(tractionAbove),
        mass=mass,
    )


def tensorNames():
    """Return the names of tensors that only the configurations with the fields have."""
    return [f"{NAMESPACE}::{name}" for name in TENSORS]


def kernelNames():
    """Return the names of kernels that only the configurations with the fields have."""
    names = [
        f"{generate_kernel_name_prefix(target)}{name}"
        for target in ("cpu", "gpu")
        for name in KERNELS
    ]
    return [f"{KERNEL_NAMESPACE}::{name}" for name in names + list(HOST_KERNELS)]


def supported(aderdg):
    """Whether the cells of the configuration can have the fields: those of a solid without pores,
    whose predictor starts from the degrees of freedom."""
    groups = aderdg.primaryGroups()
    return (
        aderdg.kwargs["solver"] != "stp"
        and groups[0].kind == QuantityKind.SYM_TENSOR2
        and aderdg.velocityOffset() == 6
    )


def addKernels(generator, aderdg, matricesDir, drQuadRule, targets):
    """Add the kernels of the fields to `generator`, which puts them into KERNEL_NAMESPACE, and
    return the tensors that the setup needs."""
    if not supported(aderdg):
        return set()

    order = aderdg.order
    count = fieldCount(order)
    quantities = aderdg.numQuantities()
    fused = aderdg.Q.hasOptDim()

    def perSimulation(name, shape, spp=None, temporary=False):
        return OptionalDimTensor(
            name,
            aderdg.Q.optName(),
            aderdg.Q.optSize(),
            aderdg.Q.optPos(),
            shape,
            spp=spp,
            alignStride=True,
            temporary=temporary,
            namespace=NAMESPACE,
        )

    # The tables, in the order in which a product with them has the index of its result (of one
    # simulation) or the one it sums over (of fused simulations, whose index leads) in front
    toFunctions = "ilp" if fused else "lpi"
    toFields = "lpi" if fused else "ilp"
    toFaceFunctions = "ijc" if fused else "jci"
    fromFaceFunctions = "jci" if fused else "ijc"

    fields = [referenceFields(order, side) for side in range(4)]

    def tables(name, indices, stored, values):
        return [
            numpy_to_tensor(
                f"{name}({side})",
                np.einsum(f"{indices}->{stored}", values(field)),
                alignStride=not fused,
                namespace=NAMESPACE,
            )
            for side, field in enumerate(fields)
        ]

    basis = aderdg.num3DBasisFunctions()
    # sum a_i T_i - sum a_i X_i, sum a_i T_i with the symmetric fields T_i of degree N that have the
    # divergence of tau_i, and (phi_l, phi_l) X_i
    startShift = tables(
        "startShift", "lpi", toFunctions, lambda field: field.shift - field.held
    )
    divergenceShift = tables(
        "divergenceShift", "lpi", toFunctions, lambda field: field.shift
    )
    heldMoments = tables(
        "heldMoments",
        "lpi",
        toFields,
        lambda field: field.held * field.mass[:basis, None, None],
    )
    momentum = tables("momentum", "lpi", toFunctions, lambda field: field.force)
    traction = tables("traction", "jci", toFaceFunctions, lambda field: field.traction)
    tractionTransposed = tables(
        "tractionTransposed", "jci", fromFaceFunctions, lambda field: field.traction
    )
    tractionAbove = tables(
        "tractionAbove", "jci", toFaceFunctions, lambda field: field.tractionAbove
    )

    # between the functions of the face and the points of the rule, which a minus side sees with the
    # coordinates swapped
    db = parseJSONMatrixFile(
        f"{matricesDir}/dr_{drQuadRule}_matrices_{order}.json", dict()
    )
    points = tensor_to_numpy(db.quadpoints)
    weights = tensor_to_numpy(db.quadweights).ravel()
    faceToPoints, pointsToFace = [], []
    for relation in range(2):
        values = dubiner.sampleFace(
            order - 1, points if relation == 0 else points[:, ::-1]
        )
        for side in range(4):
            # these are the points that the kernels of the dynamic rupture take
            ofCell, _ = dubiner.sample(order - 1, facePoints(side, relation, points))
            assert np.allclose(ofCell, tensor_to_numpy(db.V3mTo2n[side, relation]))
        for name, matrix, collection in (
            ("faceToPoints", values, faceToPoints),
            ("pointsToFace", (values * weights[:, None]).T, pointsToFace),
        ):
            collection.append(
                numpy_to_tensor(
                    f"{name}({relation})",
                    matrix.T if fused else matrix,
                    alignStride=not fused,
                    namespace=NAMESPACE,
                )
            )

    amplitude = perSimulation("amplitude", (count,))
    # the amplitudes behind the derivatives, where the faces of the fault take them
    forFaces = perSimulation("forFaces", (count,))
    misfit = perSimulation("misfit", (count,))
    saved = perSimulation("saved", (basis, quantities))

    # The matrices of a cell: from the components of the fields to the quantities, and back
    def cellMatrix(name, rows, columns):
        pattern = np.zeros((rows[1], columns[1]), dtype=bool)
        pattern[np.ix_(rows[0], columns[0])] = True
        return Tensor(name, pattern.shape, spp=pattern, namespace=NAMESPACE)

    stress = (list(range(6)), quantities)
    velocity = (list(range(6, 9)), quantities)
    tractions = ([0, 3, 5], quantities)
    tensorComponents = (list(range(6)), 6)
    vectorComponents = (list(range(3)), 3)
    stressOfFields = cellMatrix("stressOfFields", tensorComponents, stress)
    strainForFields = cellMatrix("strainForFields", stress, tensorComponents)
    velocityOfForce = cellMatrix("velocityOfForce", vectorComponents, velocity)
    velocityForFields = cellMatrix("velocityForFields", velocity, vectorComponents)
    imposedForFields = cellMatrix("imposedForFields", velocity, vectorComponents)
    tractionOfFields = cellMatrix("tractionOfFields", vectorComponents, tractions)
    solve = Tensor("solve", (count, count), alignStride=not fused, namespace=NAMESPACE)

    timeStep = Scalar("timeStep")
    # the factors of the derivatives in the time integral of the predictor over the step, and in the
    # change that it makes
    integralPowers = [Scalar(f"integralPower({i})") for i in range(order)]
    changePowers = [Scalar(f"changePower({i})") for i in range(1, order)]
    dQs = aderdg.dQs
    Q, I = aderdg.Q, aderdg.I
    # of the dynamic rupture: the imposed state of this side of the fault, integrated in time, and
    # what the friction sees of it at the points of the rule in time
    imposed = perSimulation("imposed", (len(points), quantities))
    ofFault = [
        perSimulation(f"ofFault({step})", (len(points), quantities))
        for step in range(order)
    ]
    # what the degrees of freedom are at these points, for the outputs
    atPoints = perSimulation("atPoints", (len(points), quantities))

    def compare(side, change):
        """misfit += (C^-1 change, S_i), per volume"""
        return (
            misfit["i"]
            <= misfit["i"]
            + heldMoments[side][toFields] * change["lq"] * strainForFields["qp"]
        )

    def startPrediction(side):
        return [
            saved["lq"] <= Q["lq"],
            Q["lq"]
            <= Q["lq"]
            + startShift[side][toFunctions] * amplitude["i"] * stressOfFields["pq"],
        ]

    def endPrediction(side):
        stressPattern = np.zeros((basis, quantities), dtype=bool)
        stressPattern[:, :6] = True
        if fused:
            stressPattern = np.broadcast_to(
                stressPattern, (aderdg.Q.optSize(), basis, quantities)
            )
        shifted = perSimulation(
            "shifted", (basis, quantities), spp=stressPattern, temporary=True
        )
        change = perSimulation("change", (basis, quantities), temporary=True)

        def expansion(powers, derivatives):
            total = powers[0] * derivatives[0]["lq"]
            for power, dQ in zip(powers[1:], derivatives[1:]):
                total = total + power * dQ["lq"]
            return total

        return [
            shifted["lq"]
            <= divergenceShift[side][toFunctions]
            * amplitude["i"]
            * stressOfFields["pq"],
            dQs[0]["lq"] <= dQs[0]["lq"] - shifted["lq"],
            # as the neighbors do that take the derivatives, so that all get the same to the last
            # digit
            I["lq"] <= expansion(integralPowers, dQs),
            Q["lq"] <= saved["lq"],
            misfit["i"]
            <= -tractionTransposed[side][fromFaceFunctions]
            * aderdg.db.fMrT[side][aderdg.t("jl")]
            * I["lq"]
            * velocityForFields["qc"],
            change["lq"] <= expansion(changePowers, dQs[1:]),
            compare(side, change),
            forFaces["i"] <= amplitude["i"],
        ]

    def endVolume(side):
        return [
            saved["lq"] <= saved["lq"] - Q["lq"],
            compare(side, saved),
            # of the momentum alone, which the comparisons leave out
            Q["lq"]
            <= Q["lq"]
            + timeStep
            * momentum[side]["ilc" if fused else "lci"]
            * amplitude["i"]
            * velocityOfForce["cq"],
        ]

    def correct(side, relation):
        return [
            saved["lq"] <= saved["lq"] - Q["lq"],
            compare(side, saved),
            misfit["i"]
            <= misfit["i"]
            + tractionTransposed[side][fromFaceFunctions]
            * pointsToFace[relation][aderdg.t("jk")]
            * imposed["kq"]
            * imposedForFields["qc"],
            amplitude["i"] <= amplitude["i"] + solve["ij"] * misfit["j"],
        ]

    def add(table, side, relation, states):
        """add the tractions sum a_i t_i to the states of the fault at the points of the rule, for
        the t_i of the table"""
        tractionPattern = np.zeros((len(points), quantities), dtype=bool)
        tractionPattern[:, tractions[0]] = True
        if fused:
            tractionPattern = np.broadcast_to(
                tractionPattern, (aderdg.Q.optSize(), len(points), quantities)
            )
        added = perSimulation(
            "added", (len(points), quantities), spp=tractionPattern, temporary=True
        )
        return [
            added["kq"]
            <= faceToPoints[relation][aderdg.t("kj")]
            * table[side][toFaceFunctions]
            * amplitude["i"]
            * tractionOfFields["cq"]
        ] + [state["kq"] <= state["kq"] + added["kq"] for state in states]

    for target in targets:
        prefix = generate_kernel_name_prefix(target)
        sides, relations = simpleParameterSpace(4), simpleParameterSpace(4, 2)
        generator.addFamily(
            f"{prefix}startPrediction", sides, startPrediction, target=target
        )
        generator.addFamily(
            f"{prefix}endPrediction", sides, endPrediction, target=target
        )
        generator.addFamily(f"{prefix}endVolume", sides, endVolume, target=target)
        generator.add(f"{prefix}startCorrection", saved["lq"] <= Q["lq"], target=target)
        generator.addFamily(f"{prefix}endCorrection", relations, correct, target=target)
        generator.addFamily(
            f"{prefix}addTraction",
            relations,
            lambda side, relation: add(traction, side, relation, ofFault),
            target=target,
        )
        if target == "cpu":
            # the outputs are up to the host
            generator.addFamily(
                "addTractionAbove",
                relations,
                lambda side, relation: add(tractionAbove, side, relation, [atPoints]),
                target=target,
            )

    # In double precision, for the setup of the cells and for the output. For orthonormal functions:
    # the fields without their part of degree N (S first, then W), and that part without the
    # symmetric field that has the divergence of tau_i; the two together are a stress at rest. Then
    # the tractions of the fields with their part of degree N and without it
    def ofSetup(name, values):
        return {
            Tensor(
                f"{name}({side})",
                values(field).shape,
                spp={
                    index: str(value)
                    for index, value in np.ndenumerate(values(field))
                    if value != 0
                },
                datatype=Datatype.F64,
                namespace=NAMESPACE,
            )
            for side, field in enumerate(fields)
        }

    return (
        ofSetup(
            "above",
            lambda field: np.concatenate(
                [field.symmetric, field.antisymmetric], axis=1
            )[basis:]
            * np.sqrt(field.mass[basis:, None, None]),
        )
        | ofSetup(
            "within",
            lambda field: (field.held - field.shift)
            * np.sqrt(field.mass[:basis, None, None]),
        )
        | ofSetup("tractionF64", lambda field: field.traction)
        | ofSetup("tractionAboveF64", lambda field: field.tractionAbove)
    )

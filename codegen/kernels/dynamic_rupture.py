# SPDX-FileCopyrightText: 2016 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff

"""The kernels of the dynamic rupture: the states of both sides at the points of a fault
face, the flux that the fault imposes, and the work of the friction."""

import json

import numpy as np
from kernels.common import cold_kernel_attrs, generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from kernels.quantities import FACE_VECTOR_ROWS, rotation_spp, voigt_weights
from yateto import Scalar, Tensor, simpleParameterSpace
from yateto.functions import cast
from yateto.input import openMaybeCompressed, parseJSONMatrixFile
from yateto.memory import CSCMemoryLayout, PatternMemoryLayout
from yateto.type import AddressingMode, Datatype

# The face relation index of a dynamic rupture face: 0 selects the plus side, 1 the minus side.
# The minus side carries the face orientation index of the shared face, which the canonical
# vertex numbering pins to zero.
NumFaceRelations = 2


def quadratureRuleF64(path):
    """Return the points and the weights of the rule on the faults in double precision.

    They are so whatever the precision of the configuration, for what the host computes with them
    in double precision. The fault output takes the point nearest to an output point
    (assignNearestGaussianPoint): rounded to single precision, points that are as near would come
    out nearer or farther by the rounding, which would then choose among them in place of the rule
    for points as near, so that single precision would take other points than double precision.
    """
    tensors = {}
    with openMaybeCompressed(path) as file:
        for matrix in json.load(file):
            if matrix["name"] not in ("quadpoints", "quadweights"):
                continue
            # as yateto reads the file: the shape in either form, the indices from 1, the value last
            if "rows" in matrix:
                shape = (matrix["rows"],) + (
                    (matrix["columns"],) if "columns" in matrix else ()
                )
            else:
                shape = tuple(matrix["shape"])
            values = {
                tuple(int(entry[dim]) - 1 for dim in range(len(shape))): entry[-1]
                for entry in matrix["entries"]
            }
            tensors[matrix["name"]] = Tensor(
                f"{matrix['name']}F64", shape, spp=values, datatype=Datatype.F64
            )
    return tensors["quadpoints"], tensors["quadweights"]


def addKernels(
    generator,
    aderdg,
    matricesDir,
    drQuadRule,
    targets,
    isOldGpuInterface,
    exchange=None,
):
    """Adds the kernels of the faces of the faults of the configuration of
    `aderdg`; with `exchange`, also those of a face between two configurations
    (see kernels.configboundary.fault_exchange). `drQuadRule` is the quadrature
    rule of the fault faces, as in the name of its matrix file."""

    clones = dict()

    # Load matrices
    matricesFile = f"{matricesDir}/dr_{drQuadRule}_matrices_{aderdg.order}.json"
    db = parseJSONMatrixFile(
        matricesFile,
        clones,
        alignStride=aderdg.alignStride,
        transpose=aderdg.transpose,
    )
    numPoints = aderdg.t(db.resample.shape())[0]

    # Determine matrices
    # Note: This does only work because the flux does not depend
    # on the mechanisms in the case of viscoelastic attenuation
    trans_inv_spp_T = aderdg.transformation_inv_spp().transpose()
    TinvT = Tensor("TinvT", trans_inv_spp_T.shape, spp=trans_inv_spp_T)
    # The face rotation is block diagonal -- one block per quantity group -- so
    # most of TinvT is structurally zero, and it is stored once per fault face.
    # Storing only the pattern shrinks that and lets the two projections below
    # skip the empty blocks. The old GPU interface (gemmforge/chainforge) reads
    # its operands as dense, so it keeps the dense layout.
    if not (isOldGpuInterface and "gpu" in targets):
        TinvT.setMemoryLayout(CSCMemoryLayout)

    # A curved fault face turns its frame along it, so it carries its rotation
    # at each of its points: into the coordinates of the fault, and back out of
    # them in the lift. Every point has the pattern of the face, packed by it.
    curvilinear = getattr(aderdg, "curvilinear", False)
    TinvTPoints = Tensor(
        "TinvTPoints",
        (numPoints,) + tuple(trans_inv_spp_T.shape),
        spp=np.broadcast_to(
            trans_inv_spp_T, (numPoints,) + tuple(trans_inv_spp_T.shape)
        ).copy(),
    )
    trans_spp = aderdg.transformation_spp()
    TPoints = Tensor(
        "TPoints",
        (numPoints,) + tuple(trans_spp.shape),
        spp=np.broadcast_to(trans_spp, (numPoints,) + tuple(trans_spp.shape)).copy(),
    )
    if not (isOldGpuInterface and "gpu" in targets):
        TinvTPoints.setMemoryLayout(PatternMemoryLayout, alignStride=False)
        TPoints.setMemoryLayout(PatternMemoryLayout, alignStride=False)

    def rotationIntoFault(indices="qp"):
        # contracted with the values of a side at the points (index k)
        return TinvTPoints["k" + indices] if curvilinear else TinvT[indices]

    flux_solver_spp = aderdg.flux_solver_spp()
    fluxSolver = Tensor("fluxSolver", flux_solver_spp.shape, spp=flux_solver_spp)

    gShape = (numPoints, aderdg.numQuantities())
    QInterpolated = OptionalDimTensor(
        "QInterpolated",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        gShape,
        alignStride=True,
    )

    originalQ = OptionalDimTensor(
        "originalQ",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numPoints,),
        alignStride=True,
    )
    resampledQ = OptionalDimTensor(
        "resampledQ",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numPoints,),
        alignStride=True,
    )
    resampleKernel = resampledQ["i"] <= db.resample[aderdg.t("ij")] * originalQ["j"]
    generator.add("resampleParameter", resampleKernel)

    fluxScale = Scalar("fluxScaleDR")
    generator.add(
        "rotateFluxMatrix",
        fluxSolver["qp"]
        <= fluxScale * aderdg.starMatrixSetup(0)["qk"] * aderdg.T["pk"],
        attrs=cold_kernel_attrs(),
    )

    # The fault output, in double precision (see Widening): the slip rate is the
    # difference of two tractions.
    widening = aderdg.widening()
    num3DBasisFunctions = aderdg.num3DBasisFunctions()
    numQuantities = aderdg.numQuantities()
    basisFunctionsAtPoint = Tensor(
        "basisFunctionsAtPoint", (num3DBasisFunctions,), datatype=widening.datatype
    )
    rotateToFace = Tensor(
        "rotateToFace",
        aderdg.Tinv.shape(),
        spp=aderdg.transformation_inv_spp(),
        datatype=widening.datatype,
    )
    QAtPoint = OptionalDimTensor(
        "QAtPoint",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numQuantities,),
        datatype=widening.datatype,
    )

    generator.add(
        "evaluateFaceAlignedDOFSAtPoint",
        QAtPoint["q"]
        <= rotateToFace["qp"]
        * widening.term(aderdg.Q["lp"])
        * basisFunctionsAtPoint["l"],
        attrs=cold_kernel_attrs(),
    )

    # the same from the trace of a side on the face, at a point of the face: the
    # face basis there in the side's own parametrisation of the face, in which
    # it writes its traces (see _configureTraces)
    faceBasisAtPoint = Tensor(
        "faceBasisAtPoint",
        (aderdg.num2DBasisFunctions(),),
        datatype=widening.datatype,
    )
    generator.add(
        "evaluateFaceAlignedTraceAtPoint",
        QAtPoint["q"]
        <= rotateToFace["qp"]
        * widening.term(aderdg.faceTraceNeighbor["lp"])
        * faceBasisAtPoint["l"],
        attrs=cold_kernel_attrs(),
    )

    # Either side at the points of the fault, from the traces it writes on the
    # fault face in its own parametrisation: the face basis at the points of
    # the fault, which are stated in the parametrisation of the plus side, so
    # that the minus side is read through the reflection of the face
    # (faultTraceEvaluation). A family over the side, one matrix for every face
    # of a cell. A device takes all points in time of a side in one kernel
    # (projectTracesToDR), but for a side in another configuration, whose trace
    # is converted at each of them.
    traceToDR = faultTraceEvaluation(aderdg, db)
    for target in targets:
        if target != "cpu" and (exchange is None or target not in exchange.targets):
            continue
        name_prefix = generate_kernel_name_prefix(target)
        generator.addFamily(
            f"{name_prefix}evaluateAndRotateTraceAtInterpolationPoints",
            simpleParameterSpace(NumFaceRelations),
            lambda side: QInterpolated["kp"]
            <= traceToDR[side][aderdg.t("km")]
            * aderdg.faceTraceNeighbor["mq"]
            * rotationIntoFault(),
            target=target,
        )

    steps = aderdg.order
    scalars = [
        [Scalar(f"coeffDR({i * aderdg.order + p})") for p in range(aderdg.order)]
        for i in range(steps)
    ]
    QDR = [
        OptionalDimTensor(
            f"QDR({i})",
            aderdg.Q.optName(),
            aderdg.Q.optSize(),
            aderdg.Q.optPos(),
            gShape,
            alignStride=True,
        )
        for i in range(steps)
    ]

    def projectTraces(side):
        # all time points of a side at once, from the traces of its time
        # derivatives (faceTraceAtTime)
        calc = []
        for c in range(steps):
            interm = aderdg.faceTraceAtTime(scalars[c])

            if isOldGpuInterface:
                # the "old" GPU implementation (gemmforge/chainforge) needs an explicit intermediate
                calc += [aderdg.faceTraceNeighbor["mq"] <= interm]
                interm = aderdg.faceTraceNeighbor["mq"]

            calc += [
                QDR[c]["kp"]
                <= traceToDR[side][aderdg.t("km")] * interm * rotationIntoFault()
            ]
        return calc

    # what the cells of the two sides take of the state that the friction law
    # imposes: the traction, as the trace of a neighbour (addTractionTraces, once
    # that state has a tensor below), or the state itself, which each lifts
    handsTraction = aderdg.faultHandsTraction()
    faultLoad = None
    if handsTraction:
        # and what the law reads of the two cells is no more than their Riemann
        # problem has, instead of either state
        faultLoad = addFaultLoad(
            generator,
            aderdg,
            traceToDR,
            trans_inv_spp_T,
            scalars,
            targets,
            isOldGpuInterface,
            exchange,
        )
    for target in () if handsTraction else targets:
        name_prefix = generate_kernel_name_prefix(target)
        generator.addFamily(
            f"{name_prefix}projectTracesToDR",
            simpleParameterSpace(NumFaceRelations),
            projectTraces,
            target=target,
        )

    faultFlux = faultFluxTensors(aderdg, numPoints)
    if faultFlux is None:
        nodalFluxGenerator = (
            lambda i, h: aderdg.extendedQTensor()["kp"]
            <= aderdg.extendedQTensor()["kp"]
            + db.V3mTo2nTWDivM[i, h][aderdg.t("kl")]
            * QInterpolated["lq"]
            * fluxSolver["qp"]
        )
    else:
        # the rotation back out of the coordinates of the fault, contracted
        # with the lifted state at the points (index l)
        rotationOutOfFault = TPoints["lpq"] if curvilinear else aderdg.T["pq"]
        nodalFluxGenerator = lambda i, h: pointwiseLift(
            aderdg,
            faultFlux,
            QInterpolated,
            db.V3mTo2nTWDivM[i, h][aderdg.t("kl")],
            rotationOutOfFault,
        )
    for target in () if handsTraction else targets:
        name_prefix = generate_kernel_name_prefix(target)
        # a device kernel writes each temporary once, see singleDefinitions
        with aderdg.singleDefinitions(target == "gpu"):
            generator.addFamily(
                f"{name_prefix}nodalFlux",
                simpleParameterSpace(4, NumFaceRelations),
                nodalFluxGenerator,
                target=target,
            )

    # Energy output, in double precision (see Widening) from the values at the
    # quadrature points on
    # Minus and plus refer to the original implementation of Christian Pelties,
    # where the normal points from the plus side to the minus side
    QInterpolatedPlus = OptionalDimTensor(
        "QInterpolatedPlus",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        gShape,
        alignStride=True,
    )
    QInterpolatedMinus = OptionalDimTensor(
        "QInterpolatedMinus",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        gShape,
        alignStride=True,
    )
    slipInterpolated = OptionalDimTensor(
        "slipInterpolated",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numPoints, 3),
        alignStride=True,
    )

    tractionInterpolated = OptionalDimTensor(
        "tractionInterpolated",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numPoints, 3),
        alignStride=True,
        datatype=widening.datatype,
    )
    staticFrictionalWork = OptionalDimTensor(
        "staticFrictionalWork",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (1,),
        alignStride=True,
        datatype=widening.datatype,
    )
    minusSurfaceArea = Scalar("minusSurfaceArea", datatype=widening.datatype)
    quadpointsF64, quadweightsF64 = quadratureRuleF64(matricesFile)

    tractionMinus = widening.term(QInterpolatedMinus["kq"]) * widening.term(
        aderdg.tractionMinusMatrix["qp"]
    )
    tractionPlus = widening.term(QInterpolatedPlus["kq"]) * widening.term(
        aderdg.tractionPlusMatrix["qp"]
    )
    computeTractionInterpolated = (
        tractionInterpolated["kp"] <= tractionMinus + tractionPlus
    )
    generator.add(
        "computeTractionInterpolated",
        computeTractionInterpolated,
        attrs=cold_kernel_attrs(),
    )

    accumulateStaticFrictionalWork = (
        staticFrictionalWork["l"]
        <= staticFrictionalWork["l"]
        + minusSurfaceArea
        * tractionInterpolated["kp"]
        * widening.term(slipInterpolated["kp"])
        * quadweightsF64["k"]
    )
    generator.add(
        "accumulateStaticFrictionalWork",
        accumulateStaticFrictionalWork,
        attrs=cold_kernel_attrs(),
    )

    # Dynamic Rupture Precompute
    qPlus = OptionalDimTensor(
        "Qplus",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        gShape,
        alignStride=True,
    )
    qMinus = OptionalDimTensor(
        "Qminus",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        gShape,
        alignStride=True,
    )

    extractVelocitiesSPP = aderdg.extractVelocities()
    extractVelocities = Tensor(
        "extractVelocities",
        extractVelocitiesSPP.shape,
        spp=extractVelocitiesSPP,
    )
    extractTractionsSPP = aderdg.extractTractions()
    extractTractions = Tensor(
        "extractTractions", extractTractionsSPP.shape, spp=extractTractionsSPP
    )

    N = extractTractionsSPP.shape[0]
    eta = Tensor("eta", (N, N))
    zPlus = Tensor("Zplus", (N, N))
    zMinus = Tensor("Zminus", (N, N))
    theta = OptionalDimTensor(
        "theta",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numPoints, N),
        alignStride=True,
    )

    velocityJump = (
        extractVelocities["lj"] * qMinus["ij"] - extractVelocities["lj"] * qPlus["ij"]
    )
    tractionsPlus = extractTractions["mn"] * qPlus["in"]
    tractionsMinus = extractTractions["mn"] * qMinus["in"]
    computeTheta = (
        theta["ik"]
        <= eta["kl"] * velocityJump
        + eta["kl"] * zPlus["lm"] * tractionsPlus
        + eta["kl"] * zMinus["lm"] * tractionsMinus
    )
    generator.add("computeTheta", computeTheta)

    mapToVelocitiesSPP = aderdg.mapToVelocities()
    mapToVelocities = Tensor(
        "mapToVelocities", mapToVelocitiesSPP.shape, spp=mapToVelocitiesSPP
    )
    mapToTractionsSPP = aderdg.mapToTractions()
    mapToTractions = Tensor(
        "mapToTractions", mapToTractionsSPP.shape, spp=mapToTractionsSPP
    )
    imposedState = OptionalDimTensor(
        "imposedState",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        gShape,
        alignStride=True,
    )
    weight = Scalar("weight")
    computeImposedStateM = (
        imposedState["ik"]
        <= imposedState["ik"]
        + weight
        * mapToVelocities["kl"]
        * (
            extractVelocities["lm"] * qMinus["im"]
            - zMinus["lm"] * theta["im"]
            + zMinus["lm"] * tractionsMinus
        )
        + weight * mapToTractions["kl"] * theta["il"]
    )
    computeImposedStateP = (
        imposedState["ik"]
        <= imposedState["ik"]
        + weight
        * mapToVelocities["kl"]
        * (
            extractVelocities["lm"] * qPlus["im"]
            - zPlus["lm"] * tractionsPlus
            + zPlus["lm"] * theta["im"]
        )
        + weight * mapToTractions["kl"] * theta["il"]
    )
    generator.add("computeImposedStateM", computeImposedStateM)
    generator.add("computeImposedStateP", computeImposedStateP)

    handed = None
    if handsTraction:
        handed = addTractionTraces(
            generator,
            aderdg,
            db,
            traceToDR,
            targets,
            isOldGpuInterface,
        )
    if exchange is not None:
        addTractionExchange(
            generator,
            aderdg,
            db.quadweights,
            traceToDR,
            imposedState,
            rotationIntoFault,
            exchange,
            handed,
        )
    if exchange is not None and not handsTraction:
        addFaultExchange(
            generator,
            aderdg,
            db.quadweights,
            traceToDR,
            imposedState,
            QDR,
            rotationIntoFault,
            exchange,
        )

    # the layout of a fault face names both rotations, whichever the kernels use
    return {
        db.resample,
        db.quadpoints,
        db.quadweights,
        TinvT,
        TinvTPoints,
        TPoints,
        quadpointsF64,
        quadweightsF64,
        # one point in time of it, as a friction law reads it
        *([] if faultLoad is None else [faultLoad]),
    }


def faultTraceEvaluation(aderdg, db):
    """The face basis at the points of the fault, for either side: what a trace
    a side writes in its own parametrisation of the face (see _configureTraces)
    gives there. The points are stated in the parametrisation of the plus
    side, so the minus side is read through the reflection of the face, R.

    It is what reads the field of a side at those points with the trace taken
    out, V3mTo2n(i, 0) = W rT(i) for every face i of the plus side and
    V3mTo2n(i, 1) = W R rT(i) for the minus side: traceToDR(0) = W and
    traceToDR(1) = W R. Checked here for every face and both sides, against the
    matrices the field is read with.
    """

    def matrix(tensor):
        values = np.zeros(tensor.shape())
        for index, value in tensor.values().items():
            values[index] = float(value)
        return values.T if aderdg.transpose(tensor.name()) else values

    def plain(tensor):
        values = np.zeros(tensor.shape())
        for index, value in tensor.values().items():
            values[index] = float(value)
        return values

    reflection = plain(aderdg.db.M2inv) @ matrix(aderdg.db.fP[0])
    evaluation = matrix(db.V3mTo2n[0, 0]) @ np.linalg.pinv(matrix(aderdg.db.rT[0]))
    sides = [evaluation, evaluation @ reflection]
    for face in range(4):
        trace = matrix(aderdg.db.rT[face])
        for relation, side in enumerate(sides):
            expected = matrix(db.V3mTo2n[face, relation])
            deviation = np.abs(side @ trace - expected).max()
            if deviation > 1e-10 * max(1.0, np.abs(expected).max()):
                raise RuntimeError(
                    "the points of the fault do not read a side through its face "
                    f"trace (face {face}, relation {relation}: {deviation})"
                )
    return [
        _faceOperator(aderdg, f"traceToDR({relation})", side)
        for relation, side in enumerate(sides)
    ]


def _faceOperator(aderdg, name, values):
    """A constant operator between the face modes and the points of the fault, in
    the orientation in which the kernels read one, without entries that are
    rounding."""
    stored = values.T if aderdg.transpose(name) else values
    return Tensor(
        name,
        stored.shape,
        spp={
            index: repr(float(value))
            for index, value in np.ndenumerate(stored)
            if abs(value) >= 1e-14
        },
        alignStride=aderdg.alignStride(name),
    )


def _determiningRows(span):
    """Rows of the matrix `span`, as many as its rank, that determine the others in
    each of its columns: their numbers, and the matrix that gives all rows from
    them. Chosen one after the other, each the one that those before determine the
    least (the pivots of a QR factorisation), so that the others follow from them
    without large factors."""
    left, singular, _ = np.linalg.svd(span, full_matrices=False)
    space = left[:, singular > 1e-10 * singular[0]]
    rest = space.copy()
    rows = []
    for _ in range(space.shape[1]):
        norms = np.linalg.norm(rest, axis=1)
        # (the first of those that differ by rounding alone)
        row = int(np.nonzero(norms >= (1.0 - 1e-6) * norms.max())[0][0])
        rows.append(row)
        direction = rest[row] / norms[row]
        rest = rest - np.outer(rest @ direction, direction)
    rows.sort()
    return rows, space @ np.linalg.inv(space[rows])


def addFaultLoad(
    generator,
    aderdg,
    traceToDR,
    rotationPattern,
    coefficients,
    targets,
    isOldGpuInterface,
    exchange,
):
    """Adds the kernel projectFaultLoad: what a friction law reads of the waves in the
    cells of the two sides of a face, where the face hands them nothing but the
    traction (see faultHandsTraction). Returns the tensor of one point in time of it,
    faultLoad; the kernel writes the one of the point in time i to faultLoadDR(i).

    That is the Riemann problem of the face at its points in space and time, in the
    coordinates of the fault: the traction there if the fault did not slip, and the
    jump of the velocity across it, from the plus to the minus side, FACE_VECTOR_ROWS
    columns each. Both are linear in the states of the two sides, and the same at all
    points of a face. So a face has a matrix per side that forms them from the
    quantities of the side in global coordinates (faultLoadMatrix(side)), with the
    impedances of both sides and the rotation in it, and the two sides are added up as
    traces, before anything is evaluated at a point.

    Of the traces of the time derivatives, those of a higher derivative have a lower
    degree. The derivatives are thus evaluated at the points in space first, each from
    as many rows of its trace as it has degrees of freedom (_determiningRows), and
    then summed for the points in time.

    The trace of a side in another configuration is converted at each point in time
    (kernels::FaultConfigBoundary). With `exchange`, the family faultLoadOfSide takes
    the traces of such a face, faceTraceNeighbor, one side after the other: the one of
    the plus side (0) starts faultLoad, the one of the minus side (1) adds to it.
    """

    def matrix(tensor):
        values = _plainValues(tensor)
        return values.T if aderdg.transpose(tensor.name()) else values

    # which quantities of a side, in the coordinates of the fault, are in a column
    traction, velocity = (
        (selector != 0).any(axis=0)
        for selector in (aderdg.extractTractions(), aderdg.extractVelocities())
    )
    columns = 2 * FACE_VECTOR_ROWS
    read = np.zeros((aderdg.numQuantities(), columns), dtype=bool)
    read[:, :FACE_VECTOR_ROWS] = (traction | velocity)[:, None]
    read[:, FACE_VECTOR_ROWS:] = aderdg.extractVelocities().T != 0
    pattern = (rotationPattern != 0).astype(int) @ read.astype(int) != 0
    # (the old GPU interface reads its operands as dense, see TinvT)
    layout = () if isOldGpuInterface and "gpu" in targets else (CSCMemoryLayout,)
    loadMatrices = [
        Tensor(f"faultLoadMatrix({side})", pattern.shape, pattern, *layout)
        for side in range(NumFaceRelations)
    ]

    derivatives = aderdg.faceDerivativeTraces()
    sides = [
        [
            _likeState(
                derivative,
                f"faceDerivatives{name}({k})",
                spp=derivative.spp().as_ndarray(),
            )
            for k, derivative in enumerate(derivatives)
        ]
        for name in ("Plus", "Minus")
    ]
    evaluation = matrix(traceToDR[0])
    atDegree = []
    for k in range(len(derivatives)):
        rows, others = _determiningRows(aderdg.faceDerivativeSpan(k))
        values = np.zeros_like(evaluation)
        values[:, rows] = evaluation @ others
        atDegree.append(_faceOperator(aderdg, f"faultEvaluation({k})", values))
    numPoints = evaluation.shape[0]

    def like(name, **kwargs):
        return _likeState(derivatives[0], name, (numPoints, columns), **kwargs)

    loads = [
        like(f"faultLoadDR({point})", alignStride=True)
        for point in range(len(coefficients))
    ]
    for target in targets:
        prefix = generate_kernel_name_prefix(target)
        atPoints = [
            like(f"{prefix}faultLoadOfDerivative({k})", temporary=True)
            for k in range(len(derivatives))
        ]
        statements = []
        for k, ofDerivative in enumerate(atPoints):
            plus, minus = (ofSide[k] for ofSide in sides)
            statements.append(
                ofDerivative["kc"]
                <= atDegree[k][aderdg.t("km")]
                * (
                    plus["mq"] * loadMatrices[0]["qc"]
                    + aderdg.traceReflection[aderdg.t("mn")]
                    * minus["nq"]
                    * loadMatrices[1]["qc"]
                )
            )
        points = [*zip(loads, coefficients)]
        if isOldGpuInterface and target == "gpu":
            # The points in time lie one behind the other. gemmforge clears the start
            # of what a sum goes to even if the sum goes to a place behind it, so the
            # point at the start comes last.
            points.reverse()
        for load, ofPoint in points:
            expansion = ofPoint[0] * atPoints[0]["kc"]
            for coefficient, ofDerivative in zip(ofPoint[1:], atPoints[1:]):
                expansion = expansion + coefficient * ofDerivative["kc"]
            statements.append(load["kc"] <= expansion)
        generator.add(f"{prefix}projectFaultLoad", statements, target=target)

    faultLoad = like("faultLoad", alignStride=True)

    def faultLoadOfSide(side):
        ofSide = (
            traceToDR[side][aderdg.t("km")]
            * aderdg.faceTraceNeighbor["mq"]
            * loadMatrices[side]["qc"]
        )
        return faultLoad["kc"] <= (ofSide if side == 0 else faultLoad["kc"] + ofSide)

    for target in () if exchange is None else exchange.targets:
        generator.addFamily(
            f"{generate_kernel_name_prefix(target)}faultLoadOfSide",
            simpleParameterSpace(NumFaceRelations),
            faultLoadOfSide,
            target=target,
        )
    return faultLoad


def addTractionTraces(
    generator,
    aderdg,
    db,
    traceToDR,
    targets,
    isOldGpuInterface,
):
    """Adds the kernel tractionTraces: the traction that the friction law imposes on
    a face of a fault, as the traces that the cells of the two sides read there in
    place of the one of a neighbour (see faultHandsTraction).

    The law changes the state of a side by waves that enter its cell, so what it
    changes of the velocity follows from what it changes of the traction, and the
    flux that the corrector of the cell adds, the one of the imposed state less the
    normal flux of the own trace, is linear in the difference of the two tractions
    alone. A free surface is the case of an imposed traction of zero. So its
    operator, applied to the own trace less one whose stress has the imposed
    traction, is the flux of the fault, whatever else that trace holds: its velocity
    is zero here, and so are the components of the stress that the face does not
    see.

    From the traction imposedTraction at the points of the face, in the coordinates of
    the fault, come tractionTrace(0) for the cell of the plus side and
    tractionTrace(1) for the one of the minus side, in global coordinates. Each cell
    reads the trace of a neighbour in the parametrisation of the neighbour. The points
    are stated in the one of the plus side, which is what the cell of the minus side
    takes; the cell of the plus side takes the reflection of it. The stress with a
    given traction is that traction times the columns of the tractions of the
    rotation out of the coordinates of the fault, tractionRotation.

    The face modes of the values at the points are their moments with the rule of the
    face, M2^-1 E^T W for the face basis at the points E (traceToDR) and the weights
    W. The corrector lifts them with its own operator, traceLift, and the two together
    are the lift of the values at the points, V3mTo2nTWDivM, whatever the rule
    integrates exactly. Checked here for every face of either side.

    Returns the tensors of the two traces and tractionRotation.
    """

    def matrix(tensor):
        values = _plainValues(tensor)
        return values.T if aderdg.transpose(tensor.name()) else values

    weights = _plainValues(db.quadweights).flatten()
    toModes = _momentsAsModes(aderdg, traceToDR, weights)
    reflected = matrix(aderdg.traceReflection) @ toModes
    for face in range(4):
        lift = matrix(aderdg.traceLift[face])
        for relation, modes in enumerate((toModes, reflected)):
            expected = matrix(db.V3mTo2nTWDivM[face, relation])
            deviation = np.abs(lift @ modes - expected).max()
            if deviation > 1e-10 * max(1.0, np.abs(expected).max()):
                raise RuntimeError(
                    "the lift of a trace is not the one of its values at the points of "
                    f"the fault (face {face}, relation {relation}: {deviation})"
                )

    traction = aderdg.extractTractions()
    pattern = (traction != 0) @ rotation_spp(aderdg.inverseRotationBlocks())
    if isOldGpuInterface and "gpu" in targets:
        # ChainForge reads no packed operand (as with TinvT), and it leaves out the
        # columns of a trace without an entry, those of the velocity here, instead of
        # clearing them. A zero that is stored is an entry
        rotation = Tensor("tractionRotation", pattern.shape, np.ones_like(pattern))
    else:
        rotation = Tensor("tractionRotation", pattern.shape, pattern, CSCMemoryLayout)
    projection = _faceOperator(aderdg, "tractionProjection", toModes)
    imposedTraction = _likeState(
        aderdg.faceTrace,
        "imposedTraction",
        (len(weights), len(traction)),
        alignStride=True,
    )
    traces = [
        _likeState(aderdg.faceTrace, f"tractionTrace({side})")
        for side in range(NumFaceRelations)
    ]

    for target in targets:
        prefix = generate_kernel_name_prefix(target)
        # For ChainForge, which takes a product only if its result has as many rows as
        # its first factor, the padding of the two included, the modes are laid out as
        # the traces. It has room for two operands and intermediate results at a time
        # (the places of more overlap), so the modes are done with before those of the
        # other side are formed
        modes, reflectedModes = (
            _likeState(
                aderdg.faceTrace,
                f"{prefix}{name}",
                (aderdg.num2DBasisFunctions(), len(traction)),
                temporary=True,
            )
            for name in ("tractionModes", "tractionModesReflected")
        )

        generator.add(
            f"{prefix}tractionTraces",
            [
                modes["mc"] <= projection[aderdg.t("mk")] * imposedTraction["kc"],
                traces[1]["mp"] <= modes["mc"] * rotation["cp"],
                reflectedModes["mc"]
                <= aderdg.traceReflection[aderdg.t("mn")] * modes["nc"],
                traces[0]["mp"] <= reflectedModes["mc"] * rotation["cp"],
            ],
            target=target,
        )
    return traces, rotation


def _momentsAsModes(aderdg, traceToDR, weights):
    """The matrix from the values at the points of a face to the trace with the same
    moments, with the rule of the face, against the functions of the face basis:
    M2^-1 E^T W (see addTractionTraces), in the parametrisation of the plus side."""

    def matrix(tensor):
        values = _plainValues(tensor)
        return values.T if aderdg.transpose(tensor.name()) else values

    return matrix(aderdg.db.M2inv) @ (matrix(traceToDR[0]).T * weights)


def addTractionExchange(
    generator,
    aderdg,
    quadweights,
    traceToDR,
    imposedState,
    rotationIntoFault,
    exchange,
    handed,
):
    """Adds what hands the traction of a face of a fault to a side that computes in
    another configuration (kernels::FaultConfigBoundary), where one of the two takes no
    more of a fault than that (faultHandsTraction; `handed` has what addTractionTraces
    returns, or is None for a configuration that imposes states).

    The traction goes over as the trace that a cell reads at a fault in place of the one
    of its neighbour (see addTractionTraces). It converts as any other trace
    (kernels.configboundary), and stays in the parametrisation of that neighbour. A
    face in a configuration that hands the traction has it already. Of one that
    imposes states, it is

    - tractionTraceOfState(side): the trace for the side `side`, faceTrace, of the
      state that the face imposes on it, imposedState.

    A side in a configuration that hands the traction reads the trace as it is, but for

    - outgoingTraction(side): what a side of a higher order than the face adds to it,
      tractionTrace(side). The face does not see the part of the trace of the side,
      faceTrace, that is not in faceTraceSeen. So that it does not stay in the cell and
      grow there, it leaves the cell as through an absorbing boundary: of a state (t, v),
      the wave out of the cell has the traction (t - Z v) / 2 at the plus side and
      (t + Z v) / 2 at the minus side, with the impedance Z of the medium of the side,
      faultImpedance (see addFaultExchange).

    One in a configuration that lifts states takes

    - stateOfTractionTrace(side): its own state under the traction of the trace,
      faceTraceNeighbor, with the one of outgoingTraction added. A wave into the cell
      makes the difference, so that of the velocity follows from the one of the
      traction, with the admittance of the medium, faultAdmittance. For a side of no
      higher order than the face, faceTraceSeen is all of faceTrace.

    The states and the traces of a side are the ones over the step, integrated as the
    friction law integrates.
    """
    weights = _plainValues(quadweights).flatten()
    numPoints = len(weights)
    modes = aderdg.num2DBasisFunctions()
    quantities = aderdg.numQuantities()
    # of a porous medium, those of the solid
    traction, velocity = (
        selector[:FACE_VECTOR_ROWS]
        for selector in (aderdg.extractTractions(), aderdg.extractVelocities())
    )
    parts = _solidParts(traction, velocity)

    faceTraceSeen = _likeState(aderdg.faceTrace, "faceTraceSeen")
    impedance, admittance = _surfaceImpedances()

    def constant(name, values):
        return Tensor(name, values.shape, values, CSCMemoryLayout)

    if handed is None:
        toModes = _momentsAsModes(aderdg, traceToDR, weights)
        reflection = _plainValues(aderdg.traceReflection)
        if aderdg.transpose(aderdg.traceReflection.name()):
            reflection = reflection.T
        # a side reads the trace in the parametrisation of the other one
        projections = [
            _faceOperator(aderdg, f"tractionStateProjection({side})", values)
            for side, values in enumerate((reflection @ toModes, toModes))
        ]
        # out of the coordinates of the fault, as in addFaultExchange
        shear = np.array(voigt_weights(aderdg.inverseRotationBlocks()))
        unweighted = constant("faultTractionUnweighted", traction.T @ traction / shear)
        weightShear = constant("faultStateWeight", np.diag(shear))
        tractionColumns = constant("faultTractionColumns", traction.T)
        toTraction = constant("faultTractionQuantities", traction)
        # a wave into the cell of the plus side goes against the normal of the fault
        intoVelocity = [
            constant(f"faultWaveVelocity({side})", sign * velocity)
            for side, sign in enumerate((1.0, -1.0))
        ]
        keepWhole = constant("faultStateKeepWhole", _wholeStates(aderdg))
    else:
        traces, rotationOutOfFault = handed

    def unseenPart(side):
        return aderdg.faceTrace["mq"] - faceTraceSeen["mq"]

    for target in exchange.targets:
        prefix = generate_kernel_name_prefix(target)

        def temporary(name, rows, columns):
            return _likeState(
                aderdg.faceTrace, f"{prefix}{name}", (rows, columns), temporary=True
            )

        unseenTrace = temporary("faultTraceUnseen", modes, quantities)

        def outgoing(side, unseen, row):
            """The traction of the wave out of the cell, in the rows `row`."""
            return (
                unseen[row + "c"] * parts["halfTraction"]["ca"]
                + unseen[row + "c"]
                * parts["halfVelocity"][side]["cb"]
                * impedance["ab"]
            )

        if handed is not None:
            unseen = temporary("faultTraceUnseenSolid", modes, 2 * FACE_VECTOR_ROWS)
            leaving = temporary("faultTraceOutgoing", modes, FACE_VECTOR_ROWS)

            def outgoingTraction(side):
                return [
                    unseenTrace["mq"] <= unseenPart(side),
                    unseen["mc"]
                    <= unseenTrace["mq"]
                    * rotationIntoFault("qr")
                    * parts["columns"]["rc"],
                    leaving["ma"] <= outgoing(side, unseen, "m"),
                    traces[side]["mp"]
                    <= traces[side]["mp"]
                    + aderdg.traceReflection[aderdg.t("mn")]
                    * leaving["na"]
                    * rotationOutOfFault["ap"],
                ]

            families = [outgoingTraction]
        else:

            def tractionTraceOfState(side):
                return [
                    aderdg.faceTrace["mp"]
                    <= projections[side][aderdg.t("mk")]
                    * imposedState["kc"]
                    * unweighted["cr"]
                    * rotationIntoFault("qr")
                    * weightShear["qp"]
                ]

            unseen = temporary("faultStateUnseen", numPoints, 2 * FACE_VECTOR_ROWS)
            change = temporary("faultTractionChange", numPoints, FACE_VECTOR_ROWS)

            def atPoints(side, trace, columns):
                return (
                    traceToDR[side][aderdg.t("km")]
                    * trace["mq"]
                    * rotationIntoFault("qr")
                ) * columns

            def stateOfTractionTrace(side):
                return [
                    unseenTrace["mq"] <= unseenPart(side),
                    unseen["kc"] <= atPoints(side, unseenTrace, parts["columns"]["rc"]),
                    # (the trace is in the parametrisation of the other side)
                    change["ka"]
                    <= atPoints(
                        1 - side, aderdg.faceTraceNeighbor, tractionColumns["ra"]
                    )
                    - atPoints(side, aderdg.faceTrace, tractionColumns["ra"])
                    + outgoing(side, unseen, "k"),
                    imposedState["kp"]
                    <= atPoints(side, aderdg.faceTrace, keepWhole["rp"])
                    + change["ka"] * toTraction["ap"]
                    + change["kb"] * admittance["ab"] * intoVelocity[side]["ap"],
                ]

            families = [tractionTraceOfState]
            if len(aderdg.extractVelocities()) == FACE_VECTOR_ROWS:
                families.append(stateOfTractionTrace)
            # (a face of a porous medium is always in the configuration of one, see
            # dr::faultConfig, and so imposes a state)

        for family in families:
            generator.addFamily(
                f"{prefix}{family.__name__}",
                simpleParameterSpace(NumFaceRelations),
                family,
                target=target,
            )


def _surfaceImpedances():
    """The impedance and the admittance of the medium of a side of a fault, the matrices
    between the traction and the velocity of a wave along the normal."""
    return tuple(
        Tensor(name, (FACE_VECTOR_ROWS, FACE_VECTOR_ROWS))
        for name in ("faultImpedance", "faultAdmittance")
    )


def _solidParts(traction, velocity):
    """The traction and the velocity of a solid as the columns of a state (`columns`,
    from its quantities), and how the waves along the normal split it: the matrix that
    halves the traction (`halfTraction`), and per side the one that halves the velocity
    (`halfVelocity`), whose sign is that of the traction of the wave out of the cell."""

    def constant(name, values):
        return Tensor(name, values.shape, values, CSCMemoryLayout)

    solid = np.vstack([traction, velocity])
    both = np.eye(2 * FACE_VECTOR_ROWS)
    return {
        "columns": constant("faultSolidColumns", solid.T),
        "halfTraction": constant(
            "faultOutgoingTraction", 0.5 * both[:, :FACE_VECTOR_ROWS]
        ),
        "halfVelocity": [
            constant(
                f"faultIncomingVelocity({side})",
                sign * 0.5 * both[:, FACE_VECTOR_ROWS:],
            )
            for side, sign in enumerate((-1.0, 1.0))
        ],
    }


def _imposedQuantities(aderdg):
    """The quantities that a friction law imposes, a row each: the traction and the
    velocity of the solid, and behind them those of the fluid in it."""
    traction, velocity = aderdg.extractTractions(), aderdg.extractVelocities()
    return np.vstack(
        [
            traction[:FACE_VECTOR_ROWS],
            velocity[:FACE_VECTOR_ROWS],
            traction[FACE_VECTOR_ROWS:],
            velocity[FACE_VECTOR_ROWS:],
        ]
    )


def _wholeStates(aderdg):
    """What of a state a face imposes as it is, and not as its change: a matrix that
    drops the rest (the velocity at a curved face, see FaultSubtractsOwnTrace)."""
    whole = _imposedQuantities(aderdg)
    if getattr(aderdg, "curvilinear", False):
        whole = whole * (1.0 - aderdg.extractVelocities().sum(axis=0))
    return whole.T @ whole


def addFaultExchange(
    generator,
    aderdg,
    quadweights,
    traceToDR,
    imposedState,
    readStates,
    rotationIntoFault,
    exchange,
):
    """Adds what hands a side that computes in another configuration than the
    face the state that the friction law imposes on it, where both impose states
    (kernels::FaultConfigBoundary; see addTractionExchange for the others): a kernel
    of the configuration of the face, and one of that of the side. From the one to the
    other goes

    - faultState, the state at the points of the face, where the two have the
      same order and hence the same points: in the quantities that a friction law
      imposes, the traction and the velocity, and behind them the pressure of the
      fluid of a poroelastic solid and its flux through the face, which another
      solid does not read; or
    - a trace on the face, in the parametrisation of the plus side and in global
      coordinates, which converts as any other (kernels.configboundary).

    Of the face:

    - toFaultState: the state that it imposes on the side, imposedState.
    - toFaultChange: what the friction law changed of the state of the side. It is
      imposedState less the states that it read of the side at its points in
      time, readStates, with the weights faultWeight; but a velocity that it
      imposes less that of the side already (FaultSubtractsOwnTrace) is the
      change as it is.
    - toFaultChangeTrace: the change as a trace.

    Of the side, all into the state that it lifts, imposedState:

    - fromFaultState: the state as it is.
    - fromFaultChange(side): the change, added to the state that the side has
      itself, the one of the trace that it wrote on the face, integrated as the
      friction law integrates (faceTrace); again but for a velocity that it takes
      less its own.
    - fromFaultChangeTrace(side): the same with the change as a trace,
      faceTraceNeighbor.
    - fromFaultChangeTraceAbsorbing(side): the same for a side of a higher order
      than the face. Of what the face does not see of the trace of the side,
      faceTrace less faceTraceSeen, only the part stays that leaves the cell. The
      waves that travel along the normal of the fault, which points out of the
      cell of the plus side, have the traction t = -Z v, those against it t = Z v;
      so of a state (t, v), the part (t + Z v, v + Y t) / 2 enters the cell of the
      plus side, and (t - Z v, v - Y t) / 2 that of the minus side. Z and Y are the
      impedance and the admittance of the medium of the side (faultImpedance,
      faultAdmittance).

    A trace of values at the points is the one whose own values there are the
    nearest to them in the sum with the weights of the rule. Where the rule
    integrates the product of two functions of the face basis exactly, that is
    the L2 projection, and the integral of the values against a function of the
    face basis is the same with the rule of the face and with that of the side.
    The rotation back into global coordinates is the transpose of the one into the
    fault, but for the weights of the shear stresses (voigt_weights), so a face
    needs no other.
    """
    weights = _plainValues(quadweights)
    numPoints = len(weights)
    quantities = aderdg.numQuantities()
    real, wide = exchange.real, exchange.wide

    # the quantities that faultState holds, a row each
    traction, velocity = (
        selector[:FACE_VECTOR_ROWS]
        for selector in (aderdg.extractTractions(), aderdg.extractVelocities())
    )
    imposed = _imposedQuantities(aderdg)
    columns = len(imposed)
    # and among them, those of which a face imposes the state, and not its change
    whole = _wholeStates(aderdg)

    def constant(name, values):
        return Tensor(name, values.shape, values, CSCMemoryLayout)

    toColumns = constant("faultStateColumns", imposed.T)
    fromColumns = constant("faultStateQuantities", imposed)
    wholeToColumns = constant("faultStateWholeColumns", whole @ imposed.T)
    keepWhole = constant("faultStateKeepWhole", whole)

    # as the canonical forms of the traces: unpadded, so that both sides lay it
    # out alike
    faultState = _likeState(
        imposedState, "faultState", (numPoints, columns), datatype=wide
    )
    readWeights = [Scalar(f"faultWeight({i})") for i in range(len(readStates))]

    # the trace of values at the points; T = w Tinv^T w^-1 for the rotation
    values = _plainValues(traceToDR[0])
    if aderdg.transpose("traceToDR"):
        values = values.T
    weighted = values.T * weights
    projection = Tensor(
        "faultStateProjection",
        weighted.shape,
        np.linalg.solve(weighted @ values, weighted),
    )
    shear = np.array(voigt_weights(aderdg.inverseRotationBlocks()))
    assert len(shear) == quantities
    unweightedFromColumns = constant("faultStateUnweighted", imposed / shear)
    weightShear = constant("faultStateWeight", np.diag(shear))

    # what enters a cell of a state in the columns of a solid, taken out: by the
    # side, whose normal points out of the cell of the plus side and into that of
    # the minus side
    faceTraceSeen = _likeState(aderdg.faceTrace, "faceTraceSeen")
    impedance, admittance = _surfaceImpedances()
    parts = _solidParts(traction, velocity)
    takeHalf = constant("faultIncoming", -0.5 * np.vstack([traction, velocity]))
    tractionOfSide = [
        constant(
            f"faultIncomingTraction({side})",
            sign * 0.5 * np.eye(2 * FACE_VECTOR_ROWS)[:, :FACE_VECTOR_ROWS],
        )
        for side, sign in enumerate((-1.0, 1.0))
    ]
    toTraction = constant("faultTractionQuantities", traction)
    toVelocity = constant("faultVelocityQuantities", velocity)

    def atPoints(side, trace, columns):
        """The trace at the points, in the coordinates of the fault (index r)."""
        return (
            traceToDR[side][aderdg.t("km")] * trace["mq"] * rotationIntoFault("qr")
        ) * columns

    def ownState(side):
        return atPoints(side, aderdg.faceTrace, keepWhole["rp"])

    def stateOfChangeTrace(side):
        change = atPoints(0, aderdg.faceTraceNeighbor, keepImposed["rp"])
        return change + ownState(side)

    keepImposed = (
        constant("faultStateKeepImposed", imposed.T @ imposed)
        if getattr(aderdg, "curvilinear", False)
        else keepWhole
    )

    for target in exchange.targets:
        prefix = generate_kernel_name_prefix(target)

        def temporary(name, columns, rows=numPoints):
            return _likeState(
                imposedState, f"{prefix}{name}", (rows, columns), temporary=True
            )

        narrow = temporary("narrowFaultState", columns)
        read = temporary("faultStateRead", quantities)
        change = temporary("faultStateChange", columns)
        unseenTrace = temporary(
            "faultTraceUnseen", quantities, rows=aderdg.num2DBasisFunctions()
        )
        unseen = temporary("faultStateUnseen", 2 * FACE_VECTOR_ROWS)

        # Both in the precision of the configuration that computes them:
        # TensorForge computes a kernel in the precision of its result.
        def intoFaultState(state):
            if real == wide:
                return [faultState["kc"] <= state]
            return [
                narrow["kc"] <= state,
                faultState["kc"] <= cast(narrow["kc"], wide),
            ]

        def fromFaultState():
            if real == wide:
                return [], faultState["kc"] * fromColumns["cp"]
            return (
                [narrow["kc"] <= cast(faultState["kc"], real)],
                narrow["kc"] * fromColumns["cp"],
            )

        def changeOfState():
            integral = readWeights[0] * readStates[0]["kq"]
            for weight, state in zip(readWeights[1:], readStates[1:]):
                integral = integral + weight * state["kq"]
            return (
                [read["kq"] <= integral],
                imposedState["kq"] * toColumns["qc"]
                - read["kq"] * wholeToColumns["qc"],
            )

        generator.add(
            f"{prefix}toFaultState",
            intoFaultState(imposedState["kq"] * toColumns["qc"]),
            target=target,
        )
        statements, state = changeOfState()
        generator.add(
            f"{prefix}toFaultChange", statements + intoFaultState(state), target=target
        )
        statements, state = changeOfState()
        generator.add(
            f"{prefix}toFaultChangeTrace",
            statements
            + [
                change["kc"] <= state,
                aderdg.faceTrace["mp"]
                <= projection["mk"]
                * change["kc"]
                * unweightedFromColumns["cr"]
                * rotationIntoFault("qr")
                * weightShear["qp"],
            ],
            target=target,
        )

        statements, state = fromFaultState()
        generator.add(
            f"{prefix}fromFaultState",
            statements + [imposedState["kp"] <= state],
            target=target,
        )

        def fromFaultChange(side):
            statements, state = fromFaultState()
            return statements + [imposedState["kp"] <= state + ownState(side)]

        def fromFaultChangeTrace(side):
            return [imposedState["kp"] <= stateOfChangeTrace(side)]

        def fromFaultChangeTraceAbsorbing(side):
            tractionOf, velocityOf = tractionOfSide[side], parts["halfVelocity"][side]
            return [
                unseenTrace["mq"] <= aderdg.faceTrace["mq"] - faceTraceSeen["mq"],
                unseen["kc"] <= atPoints(side, unseenTrace, parts["columns"]["rc"]),
                imposedState["kp"]
                <= stateOfChangeTrace(side)
                + unseen["kc"] * takeHalf["cp"]
                + unseen["kc"] * velocityOf["cb"] * impedance["ab"] * toTraction["ap"]
                + unseen["kc"] * tractionOf["cb"] * admittance["ab"] * toVelocity["ap"],
            ]

        for kernel in (
            fromFaultChange,
            fromFaultChangeTrace,
            fromFaultChangeTraceAbsorbing,
        ):
            generator.addFamily(
                f"{prefix}{kernel.__name__}",
                simpleParameterSpace(NumFaceRelations),
                kernel,
                target=target,
            )


def _likeState(tensor, name, shape=None, **kwargs):
    """A tensor of its own with the fused simulations of `tensor`, and its shape
    unless `shape` is given."""
    if shape is None:
        shape = tensor.shape()
        if tensor.hasOptDim():
            shape = shape[: tensor.optPos()] + shape[tensor.optPos() + 1 :]
    return OptionalDimTensor(
        name, tensor.optName(), tensor.optSize(), tensor.optPos(), shape, **kwargs
    )


def _plainValues(tensor):
    """The values of a constant tensor as they are stored."""
    values = np.zeros(tensor.shape())
    for index, value in tensor.values().items():
        values[index] = float(value)
    return values


def faultFluxTensors(aderdg, numPoints):
    """The operands of the lift where a fault face carries it per point.

    The lift turns the imposed state of a side, given in the coordinates of the
    face at its quadrature points, into what that side's cell receives: the
    coefficient matrix of the fault normal applied to it, rotated back, and
    projected into the cell. In face coordinates the matrix is the star of the
    first direction, which is a handful of scalars times fixed entries -- the
    decomposition the volume operator already reads. So a face carries those
    scalars at each point, together with its rotation, instead of one matrix
    per side that the rotation is folded into. Stored as scalars, a material
    that varies along the face costs a few numbers per point, where a matrix
    per point would cost the whole operator.

    None where the face keeps the one matrix per side, which is wherever the
    material does not vary inside a cell.
    """
    indices = aderdg.faultFluxCoefficients()
    if not indices:
        return None
    starShape = aderdg.starMatrixSetup(0).shape()
    structures = []
    for position, coefficient in enumerate(indices):
        values = {}
        for entry in aderdg.solverCoefficientEntries():
            if entry.dim == 0 and entry.coefficient == coefficient:
                index = (entry.row, entry.column)
                values[index] = values.get(index, 0.0) + entry.factor
        structures.append(
            Tensor(
                f"faultFluxStructure({position})",
                starShape,
                spp={index: repr(float(value)) for index, value in values.items()},
                addressing=AddressingMode.IMMEDIATE,
            )
        )
    coefficients = [
        Tensor(f"faultFluxCoefficients({position})", (numPoints,))
        for position in range(len(indices))
    ]
    product = aderdg.nodalTemporary("faultFluxProduct", (numPoints, starShape[1]))
    return {
        "structures": structures,
        "coefficients": coefficients,
        "product": product,
    }


def pointwiseLift(aderdg, faultFlux, imposedState, lift, rotation):
    """The statements of the lift where a face carries its scalars per point:
    the operator at each point, in face coordinates, then the rotation back
    -- one for the face, or one per point where the face may be curved -- and
    the projection into the cell."""
    product = aderdg.definedOnce(faultFlux["product"])
    statements = []
    for position, coefficient in enumerate(faultFlux["coefficients"]):
        term = (
            coefficient["l"]
            * imposedState["lq"]
            * faultFlux["structures"][position]["qk"]
        )
        statements.append(
            product["lk"] <= (term if position == 0 else product["lk"] + term)
        )
    target = aderdg.extendedQTensor()
    statements.append(target["kp"] <= target["kp"] + lift * product["lq"] * rotation)
    return statements


def addKernelsGeneral(generator):
    """Adds the kernels that do not depend on the configuration: the rotations of the
    initial stress."""
    stressRotationMatrix = Tensor("stressRotationMatrix", (6, 6))
    initialStress = Tensor("initialStress", (6,))
    rotatedStress = Tensor("rotatedStress", (6,))
    rotationKernel = (
        rotatedStress["i"] <= stressRotationMatrix["ij"] * initialStress["j"]
    )
    generator.add("rotateStress", rotationKernel)

    # for the fault output: from the frame of a face to strike and dip
    reducedFaceAlignedMatrix = Tensor("reducedFaceAlignedMatrix", (6, 6))
    generator.add(
        "rotateInitStress",
        rotatedStress["k"]
        <= stressRotationMatrix["ki"]
        * reducedFaceAlignedMatrix["ij"]
        * initialStress["j"],
    )

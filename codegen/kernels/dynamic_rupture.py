# SPDX-FileCopyrightText: 2016 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff

import json

import numpy as np
from kernels.common import cold_kernel_attrs, generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from kernels.quantities import voigt_weights
from yateto import Scalar, Tensor, simpleParameterSpace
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
    skipStateShaped=False,
    conversions=False,
):
    """Adds the kernels of the faces of the faults of the configuration of
    `aderdg`; if `conversions`, also what a face between two configurations
    takes (see kernels.configboundary).

    What a fault reads of a cell is the transported tensor evaluated at a
    point in time, rotated into the face frame -- the same kernels for every
    solver, because the two tensors coincide wherever the flux is linear.

    With `skipStateShaped`, three kernels are left out: the theta of the
    poroelastic Riemann problem and the two imposed states built from it. They
    map a fault's result onto the state through matrices shaped by the quantity
    layout, and no solver calls them -- the path they belong to was rewritten
    by hand in FrictionSolverCommon.h when the GPU needed it, and these have
    been generated and unused since. A solver that transports more than its
    state cannot build them, and nothing misses them.
    """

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
    # A face rotates what crosses it, and what crosses it is the transported
    # tensor. For every solver whose flux is linear that is the state and this
    # is the rotation it always was.
    trans_inv_spp_T = aderdg.transportTransformationInvSpp().transpose()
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
    # Either scheme: the linear one of curved cells (curvilinear), and a damaged
    # cell that may be curved (curvedCells), which rotates what it transports.
    curvilinear = getattr(aderdg, "curvilinear", False) or getattr(
        aderdg, "curvedCells", False
    )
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
    # the rotation into the coordinates of the fault, contracted with the
    # values of a side at the points (index k) and its quantities (index q)
    rotationIntoFault, rotationBack = (
        TinvTPoints["kq" + index] if curvilinear else TinvT["q" + index]
        for index in "pr"
    )

    flux_solver_spp = aderdg.flux_solver_spp()
    fluxSolver = Tensor("fluxSolver", flux_solver_spp.shape, spp=flux_solver_spp)

    # What a fault reads of a cell is what the cell transports, evaluated at a
    # point in time -- not its state. The two are the same width wherever the
    # flux is linear.
    gShape = (numPoints, aderdg.numTransportQuantities())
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
    if True:
        generator.add("resampleParameter", resampleKernel)

    fluxScale = Scalar("fluxScaleDR")
    drFluxSolver = aderdg.drFluxSolverStatements(fluxScale, fluxSolver)
    generator.add(
        "rotateFluxMatrix",
        (
            drFluxSolver
            if drFluxSolver
            else fluxSolver["qp"]
            <= fluxScale * aderdg.starMatrixSetup(0)["qk"] * aderdg.T["pk"]
        ),
        attrs=cold_kernel_attrs(),
    )

    # The fault output, in double precision (see Widening): the slip rate is the
    # difference of two tractions.
    widening = aderdg.widening()
    num3DBasisFunctions = aderdg.num3DBasisFunctions()
    basisFunctionsAtPoint = Tensor(
        "basisFunctionsAtPoint", (num3DBasisFunctions,), datatype=widening.datatype
    )
    # What the output reads of a cell is what the cell transports, evaluated at a
    # point in space and rotated into the face frame -- the same tensor the
    # interpolation onto the nodes of a fault reads, and the same rotation.
    transportTinv = aderdg.transportTinv()
    rotateToFace = Tensor(
        "rotateToFace",
        transportTinv.shape(),
        spp=aderdg.transportTransformationInvSpp(),
        datatype=widening.datatype,
    )
    QAtFacePoint = OptionalDimTensor(
        "QAtFacePoint",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (aderdg.numTransportQuantities(),),
        datatype=widening.datatype,
    )

    generator.add(
        "evaluateFaceAlignedDOFSAtPoint",
        QAtFacePoint["q"]
        <= rotateToFace["qp"]
        * widening.term(aderdg.I["lp"])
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
        QAtFacePoint["q"]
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
    # of a cell.
    traceToDR = faultTraceEvaluation(aderdg, db)
    generator.addFamily(
        "evaluateAndRotateTraceAtInterpolationPoints",
        simpleParameterSpace(NumFaceRelations),
        lambda side: QInterpolated["kp"]
        <= traceToDR[side][aderdg.t("km")]
        * aderdg.faceTraceNeighbor["mq"]
        * rotationIntoFault,
        target="cpu",
    )
    if conversions:
        addFaultStateTrace(
            generator, aderdg, db, traceToDR[0], QInterpolated, rotationBack
        )

    steps = aderdg.order
    extraScalars = [
        [Scalar(f"extraCoeffDR({i * aderdg.order + p})") for p in range(aderdg.order)]
        for i in range(aderdg.order)
    ]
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
            # A solver that transports more than its state evaluates two
            # expansions in two bases (faceTraceAtTime); the second set of
            # scalars is unused where there is only the state.
            interm = aderdg.faceTraceAtTime(scalars[c], extraScalars[c])

            if isOldGpuInterface:
                # the "old" GPU implementation (gemmforge/chainforge) needs an explicit intermediate
                calc += [aderdg.faceTraceNeighbor["mq"] <= interm]
                interm = aderdg.faceTraceNeighbor["mq"]

            calc += [
                QDR[c]["kp"]
                <= traceToDR[side][aderdg.t("km")] * interm * rotationIntoFault
            ]
        return calc

    for target in targets:
        name_prefix = generate_kernel_name_prefix(target)
        generator.addFamily(
            f"{name_prefix}projectTracesToDR",
            simpleParameterSpace(NumFaceRelations),
            projectTraces,
            target=target,
        )

    faultFlux = faultFluxTensors(aderdg, numPoints)
    if faultFlux is None:
        # a lift per point of the solver's own (see pointwiseFaultFlux of the solver)
        faultFlux = aderdg.pointwiseFaultFlux(numPoints)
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
    for target in targets:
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
    if True:
        if not skipStateShaped:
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
    if not skipStateShaped:
        generator.add("computeImposedStateM", computeImposedStateM)
        generator.add("computeImposedStateP", computeImposedStateP)

    # the layout of a fault face names both rotations, whichever the kernels use.
    # Nothing is generated against transportTinv: TinvT is stored to its
    # sparsity pattern, and a generated copy cannot write a packed
    # destination, so the dense rotation is transposed into TinvT through the
    # view instead. Declared so that the code doing that has a name for it.
    declared = {
        db.resample,
        db.quadpoints,
        db.quadweights,
        TinvT,
        TinvTPoints,
        TPoints,
        aderdg.transportTinv(),
        quadpointsF64,
        quadweightsF64,
    }
    if skipStateShaped:
        # Nothing was generated, so nothing pulls these in by use. The code
        # that reads and writes a fault names them, and it is compiled
        # whether or not a fault may be built. The two extraction matrices
        # are named by the test that ties them to the impedance layout, which
        # is compiled in every build as well.
        declared |= {
            extractTractions,
            extractVelocities,
            QInterpolated,
            QInterpolatedPlus,
            QInterpolatedMinus,
            QAtFacePoint,
            *QDR,
            imposedState,
            fluxSolver,
            eta,
            zPlus,
            zMinus,
            tractionInterpolated,
            slipInterpolated,
            staticFrictionalWork,
            aderdg.tractionPlusMatrix,
            aderdg.tractionMinusMatrix,
        }
    return declared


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
    tensors = []
    for relation, side in enumerate(sides):
        side = side.copy()
        side[np.abs(side) < 1e-14] = 0.0
        stored = side.T if aderdg.transpose("traceToDR") else side
        tensors.append(
            Tensor(
                f"traceToDR({relation})",
                stored.shape,
                spp={
                    index: repr(float(value))
                    for index, value in np.ndenumerate(stored)
                    if value != 0.0
                },
                alignStride=aderdg.alignStride("traceToDR"),
            )
        )
    return tensors


def addFaultStateTrace(generator, aderdg, db, evaluation, QInterpolated, rotation):
    """Adds faultStateTrace, the way back of what reads a side at the points of
    the fault (evaluateAndRotateTraceAtInterpolationPoints(0)): the state a face
    imposes at its points, in the coordinates of the fault, as a trace on the
    face in the parametrisation of the plus side and in global coordinates. A
    side in another configuration takes it from there: the trace converts as any
    other (kernels.configboundary), and the side reads it at the points of its
    own fault rule, in its own frames.

    The trace is the one whose values at the points are the nearest to the
    state in the sum with the weights of the rule. Where the rule integrates the
    product of two functions of the face basis exactly, that is the L2
    projection, and the integral of the state against a function of the face
    basis is the same with the rule of the face and with that of the side.

    The rotation back is the transpose of the one into the fault, `rotation` (in
    the indices q, of the global quantities, and r), but for the weights of the
    shear stresses (voigt_weights), so a face needs no other.
    """
    values = _plainValues(evaluation)
    if aderdg.transpose("traceToDR"):
        values = values.T
    weights = _plainValues(db.quadweights)
    weighted = values.T * weights
    projection = np.linalg.solve(weighted @ values, weighted)

    # T = w Tinv^T w^-1, for all that a face reads of a cell
    shear = np.array(
        voigt_weights(
            aderdg.inverseRotationBlocks()
            if aderdg.transportMatchesQuantities()
            else aderdg.transportBlocks()
        )
    )
    count = aderdg.numTransportQuantities()
    assert len(shear) == count
    left, right = (
        Tensor(name, (count, count), _diagonal(values), CSCMemoryLayout)
        for name, values in (
            ("faultStateWeight", shear),
            ("faultStateWeightInv", 1.0 / shear),
        )
    )
    generator.add(
        "faultStateTrace",
        aderdg.faceTrace["mp"]
        <= Tensor(
            "faultStateProjection",
            projection.shape,
            spp={
                index: repr(float(value)) for index, value in np.ndenumerate(projection)
            },
        )["mk"]
        * QInterpolated["ku"]
        * right["ur"]
        * rotation
        * left["qp"],
        attrs=cold_kernel_attrs(),
    )


def _plainValues(tensor):
    """The values of a constant tensor as they are stored."""
    values = np.zeros(tensor.shape())
    for index, value in tensor.values().items():
        values[index] = float(value)
    return values


def _diagonal(values):
    return {(i, i): repr(float(value)) for i, value in enumerate(values)}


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

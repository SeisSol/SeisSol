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
from kernels.quantities import FACE_VECTOR_ROWS, voigt_weights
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
    skipStateShaped=False,
    exchange=None,
):
    """Adds the kernels of the faces of the faults of the configuration of
    `aderdg`; with `exchange`, also those of a face between two configurations
    (see kernels.configboundary.fault_exchange). `drQuadRule` is the quadrature
    rule of the fault faces, as in the name of its matrix file.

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

    def rotationIntoFault(indices="qp"):
        # contracted with the values of a side at the points (index k)
        return TinvTPoints["k" + indices] if curvilinear else TinvT[indices]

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
                <= traceToDR[side][aderdg.t("km")] * interm * rotationIntoFault()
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

    if exchange is not None:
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
    face the state that the friction law imposes on it
    (kernels::FaultConfigBoundary): a kernel of the configuration of the face,
    and one of that of the side. From the one to the other goes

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
    - addRestTrace, of a damaged side: adds restTrace, the trace that its cell
      writes per unit of time as long as nothing moves, with the weight restWeight
      to faceTrace. A face of another medium reads of the side what is left without
      it (kernels::TakesBackgroundOff).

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
    quantities = aderdg.numTransportQuantities()
    real, wide = exchange.real, exchange.wide

    # the quantities that faultState holds, a row each
    traction, velocity = aderdg.extractTractions(), aderdg.extractVelocities()
    solid = np.vstack([traction[:FACE_VECTOR_ROWS], velocity[:FACE_VECTOR_ROWS]])
    imposed = np.vstack(
        [solid, traction[FACE_VECTOR_ROWS:], velocity[FACE_VECTOR_ROWS:]]
    )
    columns = len(imposed)
    # and among them, those of which a face imposes the state, and not its change
    whole = imposed
    if getattr(aderdg, "curvilinear", False):
        whole = imposed * (1.0 - velocity.sum(axis=0))

    def constant(name, values):
        return Tensor(name, values.shape, values, CSCMemoryLayout)

    toColumns = constant("faultStateColumns", imposed.T)
    fromColumns = constant("faultStateQuantities", imposed)
    wholeToColumns = constant("faultStateWholeColumns", whole.T)
    keepWhole = constant("faultStateKeepWhole", whole.T @ whole)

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
    # for all that a face reads of a cell
    blocks = (
        aderdg.inverseRotationBlocks()
        if aderdg.transportMatchesQuantities()
        else aderdg.transportBlocks()
    )
    shear = np.array(voigt_weights(blocks))
    assert len(shear) == quantities
    unweightedFromColumns = constant("faultStateUnweighted", imposed / shear)
    weightShear = constant("faultStateWeight", np.diag(shear))

    # what enters a cell of a state in the columns of a solid, taken out: by the
    # side, whose normal points out of the cell of the plus side and into that of
    # the minus side
    faceTraceSeen = _likeState(aderdg.faceTrace, "faceTraceSeen")
    restTrace = _likeState(aderdg.faceTrace, "restTrace")
    impedance, admittance = (
        Tensor(name, (FACE_VECTOR_ROWS, FACE_VECTOR_ROWS))
        for name in ("faultImpedance", "faultAdmittance")
    )
    solidToColumns = constant("faultSolidColumns", solid.T)
    takeHalf = constant("faultIncoming", -0.5 * solid)
    halves = [
        [
            constant(f"faultIncoming{name}({side})", sign * 0.5 * part)
            for side, sign in enumerate((-1.0, 1.0))
        ]
        for name, part in (
            ("Traction", np.eye(2 * FACE_VECTOR_ROWS)[:, :FACE_VECTOR_ROWS]),
            ("Velocity", np.eye(2 * FACE_VECTOR_ROWS)[:, FACE_VECTOR_ROWS:]),
        )
    ]
    toTraction = constant("faultTractionQuantities", traction[:FACE_VECTOR_ROWS])
    toVelocity = constant("faultVelocityQuantities", velocity[:FACE_VECTOR_ROWS])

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
        keepWhole
        if whole is imposed
        else constant("faultStateKeepImposed", imposed.T @ imposed)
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
        unseen = temporary("faultStateUnseen", len(solid))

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
            tractionOf, velocityOf = (ofSide[side] for ofSide in halves)
            return [
                unseenTrace["mq"] <= aderdg.faceTrace["mq"] - faceTraceSeen["mq"],
                unseen["kc"] <= atPoints(side, unseenTrace, solidToColumns["rc"]),
                imposedState["kp"]
                <= stateOfChangeTrace(side)
                + unseen["kc"] * takeHalf["cp"]
                + unseen["kc"] * velocityOf["cb"] * impedance["ab"] * toTraction["ap"]
                + unseen["kc"] * tractionOf["cb"] * admittance["ab"] * toVelocity["ap"],
            ]

        if exchange.background:
            generator.add(
                f"{prefix}addRestTrace",
                aderdg.faceTrace["mq"]
                <= aderdg.faceTrace["mq"] + Scalar("restWeight") * restTrace["mq"],
                target=target,
            )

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

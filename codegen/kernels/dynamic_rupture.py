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

from kernels.common import cold_kernel_attrs, generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from yateto import Scalar, Tensor, ops, simpleParameterSpace
from yateto.ast.node import Accumulate
from yateto.input import parseJSONMatrixFile
from yateto.memory import CSCMemoryLayout
from yateto.type import Datatype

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
    with open(path) as file:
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


def addKernels(generator, aderdg, matricesDir, drQuadRule, targets, isOldGpuInterface):
    """Adds the kernels of a configuration. ``drQuadRule`` is the quadrature rule of the
    fault faces, as in the name of its matrix file."""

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
        fluxSolver["qp"] <= fluxScale * aderdg.starMatrix(0)["qk"] * aderdg.T["pk"],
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

    def interpolateQGenerator(i, h):
        return (
            QInterpolated["kp"]
            <= db.V3mTo2n[i, h][aderdg.t("kl")] * aderdg.Q["lq"] * TinvT["qp"]
        )

    interpolateQPrefetch = lambda i, h: QInterpolated
    for target in targets:
        name_prefix = generate_kernel_name_prefix(target)
        generator.addFamily(
            f"{name_prefix}evaluateAndRotateQAtInterpolationPoints",
            simpleParameterSpace(4, NumFaceRelations),
            interpolateQGenerator,
            interpolateQPrefetch if target == "cpu" else None,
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

    def multiInterpolateQ(i, h):
        # TODO: tensorize?

        calc = []
        for c in range(steps):
            interm = Accumulate(ops.Add())

            # the same for all equations right now (incl. visco2 and poro)
            # if not, you'll need to generalize within the equation class(es)
            for p in range(aderdg.order):
                interm = interm + scalars[c][p] * aderdg.dQs[p]["lq"]

            if isOldGpuInterface:
                # the "old" GPU implementation (gemmforge/chainforge) needs an explicit intermediate
                calc += [aderdg.I["lq"] <= interm]
                interm = aderdg.I["lq"]

            calc += [
                QDR[c]["kp"] <= db.V3mTo2n[i, h][aderdg.t("kl")] * interm * TinvT["qp"]
            ]
        return calc

    for target in targets:
        name_prefix = generate_kernel_name_prefix(target)
        generator.addFamily(
            f"{name_prefix}projectToDR",
            simpleParameterSpace(4, NumFaceRelations),
            multiInterpolateQ,
            None,
            target=target,
        )

    nodalFluxGenerator = (
        lambda i, h: aderdg.extendedQTensor()["kp"]
        <= aderdg.extendedQTensor()["kp"]
        + db.V3mTo2nTWDivM[i, h][aderdg.t("kl")]
        * QInterpolated["lq"]
        * fluxSolver["qp"]
    )
    nodalFluxPrefetch = lambda i, h: aderdg.I

    for target in targets:
        name_prefix = generate_kernel_name_prefix(target)
        generator.addFamily(
            f"{name_prefix}nodalFlux",
            simpleParameterSpace(4, NumFaceRelations),
            nodalFluxGenerator,
            nodalFluxPrefetch if target == "cpu" else None,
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

    return {
        db.resample,
        db.quadpoints,
        db.quadweights,
        quadpointsF64,
        quadweightsF64,
    }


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

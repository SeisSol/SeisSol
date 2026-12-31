# SPDX-FileCopyrightText: 2017 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff

"""The kernels for the displacement of a face: the output of a free surface, and gravity
acting on it."""

import numpy as np
from kernels.common import cold_kernel_attrs, generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from yateto import Scalar, Tensor, simpleParameterSpace
from yateto.util import tensor_from_constant_expression


def addVelocity(aderdg, faceDisplacement, velocities):
    """What a step adds to the displacement of a face: the velocities at the
    nodes of the face, integrated over the step. The cell has left them on the
    face already, as the trace of its time integral
    (ADERDGBase._configureTraces); in its own parametrisation of the face, as the
    nodes are, so that all faces take the same matrix, and one kernel does those
    of a layer."""
    return (
        faceDisplacement["kp"]
        <= faceDisplacement["kp"] + aderdg.db.V2mTo2n[aderdg.t("kl")] * velocities
    )


def velocitiesOf(aderdg, trace):
    """The three velocities of a trace: consecutive columns of it. A device
    kernel reads them as a slice, where the one for the CPU multiplies with
    selectVelocity: the slice tells the generated code where they start and how
    that start is aligned, which a pointer into the trace handed over in their
    place would not."""
    selection = aderdg.mapToVelocities()[:, :3]
    velocityRows = np.nonzero(selection.any(axis=1))[0]
    offset = int(velocityRows[0])
    # the slice is what selectVelocity picks: three consecutive quantities, in order
    assert list(velocityRows) == list(range(offset, offset + 3)) and (
        np.array_equal(selection[offset : offset + 3], np.eye(3))
    ), "the velocities are three consecutive quantities, in order"
    return trace["lp"].subslice("p", offset, offset + 3)


def addSurfaceTrace(
    generator,
    aderdg,
    faceDisplacement,
    normalRows,
    gatherNormalRows,
    invImp,
    rhoG,
    coeffs,
    powers,
):
    """Adds the kernel gpu_fsgTrace: a step of the faces of the free surface with
    gravity, all in one launch, from the traces that the time derivatives of their cells
    leave there (see surfaceHandsPressure in ADERDGBase).

    It moves the surface as fsgKernel does, by the Taylor series of the height eta of the
    surface, eta_t = u - 1/Z (rho g eta - p), but in the modes of the face, in which the
    traces are. And in place of the integral of eta, from which fsgFlux forms a flux, it
    writes the trace that the cell reads as the one of a neighbour: a stress that is the
    pressure of what is displaced, -rho g times that integral in each of the normal
    components, and no velocity. The corrector of the cell applies the operator of the
    face to its own trace less this one. That operator is AminusT (M - 1) in the
    coordinates of the face, for the map M of the condition (foldFreeSurfaceGravity) and
    the flux AminusT of the state outside, and M - 1 is -2 for these components. So the
    trace adds AminusT times -2 rho g times the integral, which is what fsgFlux lifts.

    `normalRows` takes, by the statement `gatherNormalRows`, the rows of the rotation
    into the coordinates of the face that make the normal stress and the velocities
    there."""
    modes = aderdg.num2DBasisFunctions()
    vidx = aderdg.velocityOffset()
    carriesShear = vidx > 1
    traces = aderdg.faceDerivativeTraces()

    def ofModes(name, columns):
        return OptionalDimTensor(
            name,
            aderdg.Q.optName(),
            aderdg.Q.optSize(),
            aderdg.Q.optPos(),
            (modes, columns),
            temporary=True,
        )

    normalStress = normalRows["pq"].subslice("p", 0, 1)
    normal = normalRows["pi"].subslice("p", 1, 2).subslice("i", vidx, vidx + 3)
    # what the medium inside adds to the change of eta: u + p/Z of a trace
    rising = Tensor("fsgRising", (1, aderdg.numQuantities()), temporary=True)
    # (V2nTo2m has the mass matrix of the face, which the lift of a flux takes it with)
    toModes = tensor_from_constant_expression(
        "fsgToModes",
        aderdg.db.M2inv[aderdg.t("lk")] * aderdg.db.V2nTo2m[aderdg.t("kn")],
        target_indices="ln",
        zero_tolerance=1e-14,
    )
    # eta and its time derivatives
    heights = [ofModes(f"fsgHeight{i}", 1) for i in range(aderdg.order + 1)]
    statements = [
        gatherNormalRows(),
        rising["pq"]
        <= normalRows["pq"].subslice("p", 1, 2) - invImp[""] * normalStress,
        heights[0]["lp"] <= toModes["ln"] * faceDisplacement["ni"] * normal,
    ]
    for trace, before, height in zip(traces, heights, heights[1:]):
        statements.append(
            height["lp"]
            <= trace["lq"] * rising["pq"] - invImp[""] * (rhoG[""] * before["lp"])
        )

    def total(factors, terms):
        first, *others = (factor * term for factor, term in zip(factors, terms))
        for other in others:
            first = first + other
        return first

    integral = ofModes("fsgIntegral", 1)
    raised = ofModes("fsgRaised", 1)
    statements += [
        integral["lp"] <= total(powers, [height["lp"] for height in heights]),
        raised["lp"] <= total(coeffs[1:], [height["lp"] for height in heights[1:]]),
    ]
    if carriesShear:
        # a displacement of three components takes the motion of the medium as it is, and
        # along the normal what the surface moves on top of that
        moved = ofModes("fsgMoved", 3)
        excess = ofModes("fsgExcess", 1)
        displaced = ofModes("fsgDisplaced", 3)
        velocities = [trace["li"].subslice("i", vidx, vidx + 3) for trace in traces]
        statements += [
            moved["li"] <= total(coeffs[1:], velocities),
            excess["lp"] <= raised["lp"] - moved["li"] * normal,
            displaced["li"] <= moved["li"] + excess["lp"] * normal,
            faceDisplacement["ni"]
            <= faceDisplacement["ni"]
            + aderdg.db.V2mTo2n[aderdg.t("nl")] * displaced["li"],
        ]
    else:
        statements.append(
            faceDisplacement["ni"]
            <= faceDisplacement["ni"]
            + aderdg.db.V2mTo2n[aderdg.t("nl")] * raised["lp"] * normal
        )

    # (a cell reads the trace of a neighbour in the parametrisation of that one)
    pressed = np.zeros((1, aderdg.numQuantities()))
    pressed[0, : 3 if carriesShear else 1] = 1.0
    pressed = Tensor("fsgPressed", pressed.shape, pressed)
    pressure = ofModes("fsgPressure", 1)
    statements += [
        pressure["mp"]
        <= -rhoG[""] * (aderdg.traceReflection[aderdg.t("ml")] * integral["lp"]),
        aderdg.faceTrace["mq"] <= pressure["mp"] * pressed["pq"],
    ]
    generator.add("gpu_fsgTrace", statements, target="gpu")


def addKernels(generator, aderdg, include_tensors, targets):
    """Adds the kernels of a configuration."""
    maxDepth = 3

    num3DBasisFunctions = aderdg.num3DBasisFunctions()
    num2DBasisFunctions = aderdg.num2DBasisFunctions()

    faceDisplacement = OptionalDimTensor(
        "faceDisplacement",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num2DBasisFunctions, 3),
        alignStride=True,
    )
    averageNormalDisplacement = OptionalDimTensor(
        "averageNormalDisplacement",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num2DBasisFunctions,),
        alignStride=True,
    )

    include_tensors.add(averageNormalDisplacement)

    subTriangleDofs = [
        OptionalDimTensor(
            "subTriangleDofs({})".format(depth),
            aderdg.Q.optName(),
            aderdg.Q.optSize(),
            aderdg.Q.optPos(),
            (4**depth, 3),
            alignStride=True,
        )
        for depth in range(maxDepth + 1)
    ]
    subTriangleProjection = [
        Tensor(
            "subTriangleProjection({})".format(depth),
            (4**depth, num3DBasisFunctions),
            alignStride=True,
        )
        for depth in range(maxDepth + 1)
    ]
    subTriangleProjectionFromFace = [
        Tensor(
            "subTriangleProjectionFromFace({})".format(depth),
            (4**depth, num2DBasisFunctions),
            alignStride=True,
        )
        for depth in range(maxDepth + 1)
    ]

    displacementRotationMatrix = Tensor(
        "displacementRotationMatrix", (3, 3), alignStride=True
    )
    subTriangleDisplacement = (
        lambda depth: subTriangleDofs[depth]["kp"]
        <= subTriangleProjectionFromFace[depth]["kl"]
        * aderdg.db.MV2nTo2m[aderdg.t("lm")]
        * faceDisplacement["mp"]
    )
    subTriangleVelocity = (
        lambda depth: subTriangleDofs[depth]["kp"]
        <= subTriangleProjection[depth]["kl"]
        * aderdg.Q["lq"]
        * aderdg.selectVelocity["qp"]
    )

    generator.addFamily(
        "subTriangleDisplacement",
        simpleParameterSpace(maxDepth + 1),
        subTriangleDisplacement,
    )
    generator.addFamily(
        "subTriangleVelocity",
        simpleParameterSpace(maxDepth + 1),
        subTriangleVelocity,
    )

    rotatedFaceDisplacement = OptionalDimTensor(
        "rotatedFaceDisplacement",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num2DBasisFunctions, 3),
        alignStride=True,
    )
    for target in targets:
        name_prefix = generate_kernel_name_prefix(target)
        generator.add(
            f"{name_prefix}rotateFaceDisplacement",
            rotatedFaceDisplacement["mp"]
            <= faceDisplacement["mn"] * displacementRotationMatrix["pn"],
            target=target,
        )

    generator.add(
        "addVelocity",
        addVelocity(
            aderdg,
            faceDisplacement,
            aderdg.faceTrace["lq"] * aderdg.selectVelocity["qp"],
        ),
    )

    numQuadratureNodes = (aderdg.order + 1) ** 2
    rotatedFaceDisplacementAtQuadratureNodes = OptionalDimTensor(
        "rotatedFaceDisplacementAtQuadratureNodes",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numQuadratureNodes, 3),
        alignStride=True,
    )
    generator.add(
        "rotateFaceDisplacementsAndEvaluateAtQuadratureNodes",
        rotatedFaceDisplacementAtQuadratureNodes["in"]
        <= aderdg.V2nTo2JacobiQuad["ij"]
        * rotatedFaceDisplacement["jp"]
        * displacementRotationMatrix["np"],
    )

    # In double precision, as the moments of the unknowns are (see
    # ADERDGBase.addEnergyProducts). Explicit temporary: without it the two
    # rotated-displacement factors carry different contraction indices and yateto
    # cannot see that they are the same subexpression, so it recomputes the
    # rotation for both.
    widening = aderdg.widening()
    faceDisplacementModal = OptionalDimTensor(
        "faceDisplacementModal",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num2DBasisFunctions, 3),
        alignStride=True,
        temporary=True,
        datatype=widening.datatype,
    )
    faceDisplacementSquared = OptionalDimTensor(
        "faceDisplacementSquared",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (3,),
        datatype=widening.datatype,
    )
    generator.add(
        "faceDisplacementSquaredCompute",
        [
            faceDisplacementModal["mn"]
            <= widening.constant(aderdg.db.MV2nTo2m)[aderdg.t("mI")]
            * widening.term(rotatedFaceDisplacement["Ip"])
            * widening.term(displacementRotationMatrix["np"]),
            faceDisplacementSquared["n"]
            <= widening.constant(aderdg.db.M2)["ij"]
            * faceDisplacementModal["in"]
            * faceDisplacementModal["jn"],
        ],
        attrs=cold_kernel_attrs(),
    )

    if "gpu" in targets:
        name_prefix = generate_kernel_name_prefix(target="gpu")

        generator.add(
            f"{name_prefix}addVelocity",
            addVelocity(
                aderdg, faceDisplacement, velocitiesOf(aderdg, aderdg.faceTrace)
            ),
            target="gpu",
        )

    Iprev = OptionalDimTensor(
        "Iprev",
        aderdg.INodal.optName(),
        aderdg.INodal.optSize(),
        aderdg.INodal.optPos(),
        (aderdg.num2DBasisFunctions(), 1),
        alignStride=True,
        temporary=True,
    )
    averageNormalDisplacement = OptionalDimTensor(
        "Iint",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num2DBasisFunctions, 1),
        alignStride=True,
    )
    faceDisplacementTmp = OptionalDimTensor(
        "IAcc",
        aderdg.INodal.optName(),
        aderdg.INodal.optSize(),
        aderdg.INodal.optPos(),
        (aderdg.num2DBasisFunctions(), 3),
        alignStride=True,
        temporary=True,
    )
    # Number of displacement components that the Taylor series contributes to:
    # the normal one always, the two tangential ones only if the material
    # carries shear.
    numDisplacementComponents = 3 if aderdg.velocityOffset() > 1 else 1

    # Modal accumulators. The Taylor coefficients of eta are assembled in modal
    # space and evaluated at the face nodes once, at the end of the kernel.
    MPrev = OptionalDimTensor(
        "MPrev",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num3DBasisFunctions, 1),
        alignStride=True,
        temporary=True,
    )
    MDisp = OptionalDimTensor(
        "MDisp",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num3DBasisFunctions, numDisplacementComponents),
        alignStride=True,
        temporary=True,
    )
    MInt = OptionalDimTensor(
        "MInt",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num3DBasisFunctions, 1),
        alignStride=True,
        temporary=True,
    )

    coeffs = [Scalar(f"coeff({i})") for i in range(aderdg.order + 1)]
    powers = [Scalar(f"fsgpower({i})") for i in range(aderdg.order + 1)]
    invImp = Tensor("invImp", ())
    rhoG = Tensor("rhoG", ())

    vidx = aderdg.velocityOffset()

    # The series reads the normal stress row and the velocity rows of Tinv,
    # and the displacement block of T. The face rotation may be stored by its
    # pattern (CSC), which yateto can neither slice at a row offset nor check
    # against a read that leaves out its first row. So each kernel gathers the
    # first row and the velocity rows of both matrices into dense temporaries,
    # through constant selection matrices, and slices those instead; the first
    # row of T is gathered only to keep that check satisfied. The temporaries
    # keep the pattern of the rows they hold, so that the products reading
    # them skip the zeros the rotation has there.
    def gatherRows(rotation, name):
        values = np.zeros((4, rotation.shape()[0]))
        values[0, 0] = 1.0
        for j in range(3):
            values[1 + j, vidx + j] = 1.0
        select = Tensor(f"fsgSelect{name}", values.shape, values)
        pattern = (values != 0).astype(int) @ rotation.spp().as_ndarray().astype(int)
        rows = Tensor(f"fsg{name}", pattern.shape, spp=pattern != 0, temporary=True)
        return rows, lambda: rows["qm"] <= select["qp"] * rotation["pm"]

    TinvRows, gatherTinvRows = gatherRows(aderdg.Tinv, "TinvRows")
    TRows, gatherTRows = gatherRows(aderdg.T, "TRows")

    # The normal of a curved face turns along it, so the face holds it at its
    # nodes, together with the weights that make the normal stress there of the
    # components of the stress.
    perNode = {
        "optName": aderdg.Q.optName(),
        "optSize": aderdg.Q.optSize(),
        "optPos": aderdg.Q.optPos(),
    }
    surfaceNormal = Tensor("surfaceNormal", (num2DBasisFunctions, 3))
    surfaceStress = Tensor("surfaceStress", (num2DBasisFunctions, vidx))
    surfaceIntegral = OptionalDimTensor(
        "Iint", shape=(num2DBasisFunctions,), alignStride=True, **perNode
    )
    surfaceValues = OptionalDimTensor(
        "surfaceValues",
        shape=(num2DBasisFunctions, aderdg.numQuantities()),
        temporary=True,
        **perNode,
    )
    surfaceRate = OptionalDimTensor(
        "surfaceRate", shape=(num2DBasisFunctions,), temporary=True, **perNode
    )
    surfaceExcess = OptionalDimTensor(
        "surfaceExcess", shape=(num2DBasisFunctions,), temporary=True, **perNode
    )
    surfaceStep = OptionalDimTensor(
        "surfaceStep", shape=(num2DBasisFunctions,), temporary=True, **perNode
    )

    def kernelPerCurvedFace(f):
        """The same series on a face that may be curved: node by node, along the
        normal there."""
        rate = aderdg.definedOnce(surfaceRate)
        kernel = [
            rate["n"] <= faceDisplacement["np"] * surfaceNormal["np"],
            surfaceIntegral["n"] <= powers[0] * rate["n"],
        ]
        step = None
        for i in range(1, aderdg.order + 1):
            values = aderdg.definedOnce(surfaceValues)
            velocity = values["np"].subslice("p", vidx, vidx + 3)
            stress = values["np"].subslice("p", 0, vidx)
            excess = aderdg.definedOnce(surfaceExcess)
            before, rate = rate, aderdg.definedOnce(surfaceRate)
            kernel += [
                values["np"]
                <= aderdg.db.V3mTo2nFace[f][aderdg.t("nl")]
                * aderdg.derivativeInCellBasis(i - 1, "lp", "o"),
                # what the surface moves on top of the medium inside
                excess["n"]
                <= -1.0
                * invImp[""]
                * (rhoG[""] * before["n"] + stress * surfaceStress["np"]),
                rate["n"] <= velocity * surfaceNormal["np"] + excess["n"],
                surfaceIntegral["n"] <= surfaceIntegral["n"] + powers[i] * rate["n"],
            ]
            # how far the surface moves along the normal; a displacement of
            # three components takes the motion of the medium as it is
            along = coeffs[i] * rate["n"]
            if numDisplacementComponents == 3:
                kernel += [
                    faceDisplacement["np"]
                    <= faceDisplacement["np"] + coeffs[i] * velocity
                ]
                along = coeffs[i] * excess["n"]
            soFar, step = step, aderdg.definedOnce(surfaceStep)
            kernel += [step["n"] <= (along if soFar is None else soFar["n"] + along)]
        return kernel + [
            faceDisplacement["np"]
            <= faceDisplacement["np"] + step["n"] * surfaceNormal["np"]
        ]

    for target in targets:
        name_prefix = generate_kernel_name_prefix(target)

        # This kernel does two things:
        # 1: Compute eta (for all three dimensions) at the end of the timestep
        # 2: Compute the integral of eta in normal direction over the timestep
        # We do this by building up the Taylor series of eta.
        # Eta is defined by the ODE eta_t = u^R - 1/Z * (rho g eta - p^R)
        # Compute coefficients by differentiating ODE recursively, e.g.:
        # eta_tt = u^R_t - 1/Z * (rho eta_t g - p^R_t)
        # and substituting the previous coefficient eta_t
        # This implementation sums up the Taylor series directly without storing
        # all coefficients.

        def kernelPerFace(f):
            # The recursion is affine with node-independent coefficients, so it
            # splits into a part driven by eta at the beginning of the timestep
            # and a part driven by the interior derivatives. The former only
            # picks up powers of gamma = -1/Z rho g and stays at the face nodes;
            # the latter is assembled in modal space and evaluated at the nodes
            # once, after the series is complete.
            kernel = [
                gatherTinvRows(),
                gatherTRows(),
                faceDisplacementTmp["mp"]
                <= faceDisplacement["mn"]
                * TinvRows["pn"].subslice("p", 1, 4).subslice("n", vidx, vidx + 3),
                Iprev["mp"] <= faceDisplacementTmp["mp"].subslice("p", 0, 1),
                averageNormalDisplacement["mp"]
                <= powers[0] * faceDisplacementTmp["mp"].subslice("p", 0, 1),
            ]

            def rotated(k, rows):
                # rows of the rotated derivative k, in the basis of the cell,
                # where the recursion adds the derivatives up
                derivative = aderdg.derivativeInCellBasis(k, "lm", "o")
                return derivative * TinvRows["pm"].subslice("p", *rows)

            for i in range(1, aderdg.order + 1):
                velocitiesU = rotated(i - 1, (1, 2))
                pressure = rotated(i - 1, (0, 1))

                if i == 1:
                    kernel += [MPrev["lp"] <= velocitiesU - invImp[""] * pressure]
                else:
                    kernel += [
                        MPrev["lp"]
                        <= velocitiesU
                        - invImp[""] * (rhoG[""] * MPrev["lp"] + pressure)
                    ]

                kernel += [
                    Iprev["nq"] <= -invImp[""] * (rhoG[""] * Iprev["nq"]),
                ]

                if i == 1:
                    kernel += [
                        MDisp["lp"].subslice("p", 0, 1) <= coeffs[i] * MPrev["lp"],
                        MInt["lp"] <= powers[i] * MPrev["lp"],
                    ]
                else:
                    kernel += [
                        MDisp["lp"].subslice("p", 0, 1)
                        <= MDisp["lp"].subslice("p", 0, 1) + coeffs[i] * MPrev["lp"],
                        MInt["lp"] <= MInt["lp"] + powers[i] * MPrev["lp"],
                    ]

                kernel += [
                    faceDisplacementTmp["nq"].subslice("q", 0, 1)
                    <= faceDisplacementTmp["nq"].subslice("q", 0, 1)
                    + coeffs[i] * Iprev["nq"],
                    averageNormalDisplacement["nq"]
                    <= averageNormalDisplacement["nq"] + powers[i] * Iprev["nq"],
                ]

                if aderdg.velocityOffset() > 1:
                    velocitiesVW = rotated(i - 1, (2, 4))
                    if i == 1:
                        kernel += [
                            MDisp["lp"].subslice("p", 1, 3) <= coeffs[i] * velocitiesVW
                        ]
                    else:
                        kernel += [
                            MDisp["lp"].subslice("p", 1, 3)
                            <= MDisp["lp"].subslice("p", 1, 3)
                            + coeffs[i] * velocitiesVW
                        ]

            displacementTarget = faceDisplacementTmp["nq"]
            if numDisplacementComponents < 3:
                displacementTarget = displacementTarget.subslice(
                    "q", 0, numDisplacementComponents
                )

            kernel += [
                displacementTarget
                <= displacementTarget
                + aderdg.db.V3mTo2nFace[f][aderdg.t("nl")] * MDisp["lq"],
                averageNormalDisplacement["nq"]
                <= averageNormalDisplacement["nq"]
                + aderdg.db.V3mTo2nFace[f][aderdg.t("nl")] * MInt["lq"],
            ]

            kernel += [
                faceDisplacement["mp"]
                <= faceDisplacementTmp["mn"]
                * TRows["pn"].subslice("p", 1, 4).subslice("n", vidx, vidx + 3),
            ]

            return kernel

        if target == "gpu" and aderdg.surfaceHandsPressure():
            addSurfaceTrace(
                generator,
                aderdg,
                faceDisplacement,
                TinvRows,
                gatherTinvRows,
                invImp,
                rhoG,
                coeffs,
                powers,
            )
            continue

        # a device kernel writes each temporary once, see singleDefinitions
        with aderdg.singleDefinitions(target == "gpu"):
            generator.addFamily(
                f"{name_prefix}fsgKernel",
                simpleParameterSpace(4),
                kernelPerCurvedFace if aderdg.curvilinear else kernelPerFace,
                target=target,
            )

    return faceDisplacement

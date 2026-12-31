# SPDX-FileCopyrightText: 2017 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The kernels of the boundary conditions that are evaluated at the nodes of a face:
Dirichlet, a free surface with gravity, and analytical solutions."""

import numpy as np
from kernels.common import cold_kernel_attrs, generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from kernels.quantities import layout, total_extent
from yateto import Scalar, Tensor, simpleParameterSpace
from yateto.util import tensor_collection_from_constant_expression


def curvedConditionFluxes(aderdg, averageNormalDisplacement, weight, dt):
    """The fluxes of the conditions that state what is outside of a cell as an
    affine map of what is inside, the Dirichlet condition and the free surface
    with gravity, where the cell may be curved: the statements of each, as
    functions of the face.

    The coordinates of the face, in which such a map is mostly stated, turn along
    a curved face, so that no one matrix per face applies it. The face holds the
    condition at every point instead, as what the state outside has in the
    interface variables there (interfaceflux.py):

        y_ext = exteriorMap q + s exteriorOffset ,

    q the time integral of the state of the cell there, and s what the constant
    part of the condition weighs over the step: the length of the step, `dt`, or
    the pressure of the displaced surface, `weight` times the displacement
    `averageNormalDisplacement`, integrated over the step, which the predictor
    gives at the nodes of the face. The matrix of the face takes that state into
    the flux as it does the one of a neighbor. The corrector of the face reads
    zeros there and adds the part of the cell's own trace.
    """
    interface = aderdg.interface
    quantities = aderdg.numQuantities()

    exteriorMap = Tensor("exteriorMap", (interface.nodes, quantities, interface.count))
    exteriorOffset = OptionalDimTensor(
        "exteriorOffset",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (interface.nodes, interface.count),
    )
    pressurePrototype = aderdg.nodalTemporary("exteriorPressure", (interface.nodes,))
    valuesPrototype = aderdg.nodalTemporary(
        "exteriorValues", (interface.nodes, quantities)
    )
    variablesPrototype = aderdg.nodalTemporary(
        "exteriorVariables", (interface.nodes, interface.count)
    )
    toPoints = aderdg.traceToFace[aderdg.t("nl")]

    def flux(face, scale):
        values = aderdg.definedOnce(valuesPrototype)
        variables = aderdg.definedOnce(variablesPrototype)
        return [
            values["nq"] <= toPoints * aderdg.faceTrace["lq"],
            variables["nk"]
            <= exteriorMap["nqk"] * values["nq"] + scale * exteriorOffset["nk"],
        ] + interface.exteriorState(face, variables, aderdg.extendedQTensor())

    def dirichletFlux(face):
        return flux(face, dt)

    def freeSurfaceGravityFlux(face):
        pressure = aderdg.definedOnce(pressurePrototype)
        return [
            pressure["n"]
            <= weight
            * toPoints
            * aderdg.db.MV2nTo2m[aderdg.t("lm")]
            * averageNormalDisplacement["m"]
        ] + flux(face, pressure["n"])

    return dirichletFlux, freeSurfaceGravityFlux


def addKernels(
    generator,
    aderdg,
    include_tensors,
    matricesDir,
    dynamicRuptureMethod,
    targets,
    skipTransportKernels=False,
):
    """Kernels and tensors of the boundary conditions a cell imposes by itself.

    With `skipTransportKernels`, the Dirichlet and free-surface-gravity
    conditions are left out: both are written in the quantities of the Riemann
    problem, and both reach the solution through the local flux solver pair,
    whose ghost-state index runs over what the cell transports. Where that is
    wider than the state the two do not even share an extent, and for the rows
    they do share the pair's are not the state's -- the transported tensor
    carries the stress where the state carries its internal variables. The
    rotation stays whatever the solver: it is quantity-shaped throughout, and
    the boundary data of a cell is sized with its tensors in code that is
    compiled whatever the material.
    """
    dirichlet_offset = OptionalDimTensor(
        "dirichletOffset",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (aderdg.numQuantities(),),
        alignStride=True,
    )

    dirichlet_map = Tensor(
        "dirichletMap",
        (aderdg.numQuantities(), aderdg.numQuantities()),
        alignStride=False,
    )

    # The boundary condition is given in global coordinates; the face-aligned
    # form that the flux solver absorbs is derived from it once per face.
    dirichlet_offset_global = OptionalDimTensor(
        "dirichletOffsetGlobal",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (aderdg.numQuantities(),),
        alignStride=True,
    )

    dirichlet_map_global = Tensor(
        "dirichletMapGlobal",
        (aderdg.numQuantities(), aderdg.numQuantities()),
        alignStride=False,
    )

    # The boundary condition acts on the quantities that enter the Riemann
    # problem, which is the leading block of the rotation for materials that
    # carry more quantities than that.
    nq = aderdg.numQuantities()

    generator.add(
        "rotateBoundaryCondition",
        [
            dirichlet_map["ab"]
            <= aderdg.Tinv["ac"].subslice("a", 0, nq).subslice("c", 0, nq)
            * dirichlet_map_global["cd"]
            * aderdg.T["db"].subslice("d", 0, nq).subslice("b", 0, nq),
            dirichlet_offset["a"]
            <= aderdg.Tinv["am"].subslice("a", 0, nq).subslice("m", 0, nq)
            * dirichlet_offset_global["m"],
        ],
        attrs=cold_kernel_attrs(),
    )

    rho = Tensor("rho", ())

    mainstresscnt = 3 if aderdg.velocityOffset() > 1 else 1

    averageNormalDisplacement = OptionalDimTensor(
        "averageNormalDisplacement",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (aderdg.num2DBasisFunctions(),),
        alignStride=True,
    )

    g2m = Scalar("g2m")  # -2 * g
    dt = Scalar("dt")

    main_stress_select = np.zeros(aderdg.numQuantities())
    main_stress_select[0:mainstresscnt] = 1.0
    main_stress_select = Tensor(
        "mainStressSelect", main_stress_select.shape, main_stress_select
    )

    # The free-surface-gravity map is diag(-1, ..., -1, 1, ..., 1) in the
    # face-aligned basis and hence constant over the face. Folding it into the
    # local flux solver turns the boundary into an ordinary local flux; only the
    # displacement-driven offset is left over, and that one is rank one.
    fsg_map = np.eye(aderdg.numQuantities())
    for i in range(mainstresscnt):
        fsg_map[i, i] = -1.0
    fsg_map = Tensor("fsgMap", fsg_map.shape, fsg_map)

    # The Dirichlet map is constant over the face as well, so it folds the same
    # way; the offset then lifts a constant nodal function, which is a fixed
    # vector per face.
    face_node_sum = Tensor(
        "faceNodeSum",
        (aderdg.num2DBasisFunctions(),),
        np.ones(aderdg.num2DBasisFunctions()),
    )
    dirichlet_lift = tensor_collection_from_constant_expression(
        base_name="dirichletLift",
        expressions=lambda i: aderdg.db.project2nFaceTo3m[i]["kn"] * face_node_sum["n"],
        group_indices=simpleParameterSpace(4),
        target_indices="k",
    )
    aderdg.db.update(dirichlet_lift)

    # The fold lands in the rows of the local flux solver, and only the
    # quantities of the Riemann problem have rows there: a material that keeps
    # its relaxation in Q (the fused anelastic solver) holds the rest
    # structurally zero, so the map can only act on that block.
    nr = total_extent(layout(aderdg.primaryGroups()))
    fold_dirichlet = aderdg.AplusT["mp"].subslice("m", 0, nr) <= (
        aderdg.AplusT["mp"].subslice("m", 0, nr)
        + aderdg.Tinv["bm"].subslice("b", 0, nr).subslice("m", 0, nr)
        * dirichlet_map["ab"].subslice("a", 0, nr).subslice("b", 0, nr)
        * aderdg.AminusT["ap"].subslice("a", 0, nr)
    )
    if not skipTransportKernels:
        generator.add("foldDirichlet", fold_dirichlet, attrs=cold_kernel_attrs())

    fold_free_surface_gravity = (
        aderdg.AplusT["mp"]
        <= aderdg.AplusT["mp"]
        + aderdg.Tinv["om"].subslice("o", 0, nq).subslice("m", 0, nq)
        * fsg_map["oq"]
        * aderdg.AminusT["qp"]
    )
    if not skipTransportKernels:
        generator.add(
            "foldFreeSurfaceGravity",
            fold_free_surface_gravity,
            attrs=cold_kernel_attrs(),
        )

    for target in targets:
        name_prefix = generate_kernel_name_prefix(target)
        dirichlet_flux = (
            lambda i: aderdg.extendedQTensor()["kp"]
            <= aderdg.extendedQTensor()["kp"]
            + dt
            * aderdg.db.dirichletLift[i]["k"]
            * dirichlet_offset["o"]
            * aderdg.AminusT["op"]
        )

        fsg_flux = (
            lambda i: aderdg.extendedQTensor()["kp"]
            <= aderdg.extendedQTensor()["kp"]
            + g2m
            * rho[""]
            * aderdg.db.project2nFaceTo3m[i]["kn"]
            * averageNormalDisplacement["n"]
            * main_stress_select["o"]
            * aderdg.AminusT["op"]
        )

        if aderdg.curvilinear:
            dirichlet_flux, fsg_flux = curvedConditionFluxes(
                aderdg, averageNormalDisplacement, g2m * rho[""], dt
            )

        # Both fluxes contract boundary data against AminusT, which is
        # quantity-shaped; see the gate in this function's docstring.
        if not skipTransportKernels:
            # a device kernel writes each temporary once, see singleDefinitions
            with aderdg.singleDefinitions(target == "gpu"):
                for name, flux in (
                    ("dirichletFlux", dirichlet_flux),
                    ("fsgFlux", fsg_flux),
                ):
                    generator.addFamily(
                        f"{name_prefix}{name}",
                        simpleParameterSpace(4),
                        flux,
                        target=target,
                    )

        # Where the flux of a face is scalars at its points, the corrector reads
        # those for the cell's own side, and what the folds above add to its
        # operator is applied apart (appliesFoldApart): the setup keeps only
        # that part in AplusT there, and this lifts it from the time integral
        # of the cell. Every build has it, so that the host code compiles the
        # same in all of them.
        folded_boundary_flux = (
            lambda i: aderdg.extendedQTensor()["kp"]
            <= aderdg.extendedQTensor()["kp"]
            + aderdg.db.rDivM[i][aderdg.t("km")]
            * aderdg.db.fMrT[i][aderdg.t("ml")]
            * aderdg.I["lq"]
            * aderdg.AplusT["qp"]
        )
        generator.addFamily(
            f"{name_prefix}foldedBoundaryFlux",
            simpleParameterSpace(4),
            folded_boundary_flux,
            target=target,
        )

    # To be used as Tinv in flux solver - this way we can save two rotations
    # for the Dirichlet boundary, as ghost cell dofs are already rotated.
    # It stands in for Tinv, so it has to be shaped like Tinv: the two need not
    # agree, and where they do not, the flux solver would read this with the
    # wrong stride.
    inv_spp = aderdg.transformation_inv_spp()
    identity_rotation = np.double(inv_spp)
    quantities = min(aderdg.numQuantities(), inv_spp.shape[0])
    identity_rotation[0:quantities, 0:quantities] = np.eye(quantities)
    identity_rotation = Tensor(
        "identityT",
        inv_spp.shape,
        identity_rotation,
    )
    include_tensors.add(identity_rotation)

    aderdg.INodalUpdate = OptionalDimTensor(
        "INodalUpdate",
        aderdg.INodal.optName(),
        aderdg.INodal.optSize(),
        aderdg.INodal.optPos(),
        (
            (
                aderdg.numFaceFluxPoints()
                if aderdg.curvilinear
                else aderdg.num2DBasisFunctions()
            ),
            aderdg.numQuantities(),
        ),
        alignStride=True,
    )

    factor = Scalar("factor")
    updateINodal = (
        aderdg.INodal["kp"] <= aderdg.INodal["kp"] + factor * aderdg.INodalUpdate["kp"]
    )
    generator.add("updateINodal", updateINodal)

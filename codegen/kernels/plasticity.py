# SPDX-FileCopyrightText: 2017 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff

"""The kernels of the plasticity: they check at points of a cell whether it yields, and
relax its stress there."""

import numpy as np
import yateto.functions as yf
from kernels import addressing
from kernels.common import (
    cold_kernel_attrs,
    generate_kernel_name_prefix,
    tensor_to_numpy,
)
from kernels.multsim import OptionalDimTensor
from kernels.quantities import QuantityKind
from yateto import Scalar, Tensor
from yateto.input import parseJSONMatrixFile
from yateto.type import Datatype


def largestNodalNorm(v, squaredNorms):
    """A bound of the norms of sum_l v_kl q_l, of what the coefficients q_l
    give at the nodes k of a cell, by the squared norms of the coefficients.

    Where the values v_kl of the basis functions at a node are weights, that
    is, none is negative and their sum is one, as in the Bernstein basis, the
    value at a node is a mean of the coefficients, and hence not larger than the
    largest of them. In the other bases, it is not larger than
    sum_l max_k |v_kl| |q_l|."""
    values = tensor_to_numpy(v)
    if values.min() > -1e-10 and np.allclose(values.sum(axis=1), 1):
        return yf.sqrt(yf.max(squaredNorms["l"], "l"))
    largest = np.abs(values).max(axis=0)
    weights = Tensor(
        "plLargestValue",
        largest.shape,
        spp={(i,): repr(float(value)) for i, value in enumerate(largest)},
    )
    return yf.sqrt(squaredNorms["l"]) * weights["l"]


def ofModes(aderdg, name, quantities=(), **kwargs):
    """A tensor of so many `quantities` in the modes of a cell, laid out like
    the unknowns."""
    return OptionalDimTensor(
        name,
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (aderdg.num3DBasisFunctions(), *quantities),
        alignStride=True,
        **kwargs,
    )


def memoryVariables(aderdg):
    """The memory variables of an attenuating solid, six for each mechanism, or
    None: a tensor of their own for the solver linearckanelastic, and the last
    of the unknowns for linearck, laid out alike."""
    if not any(
        group.kind == QuantityKind.SYM_TENSOR2 for group in aderdg.mechanismGroups()
    ):
        return None
    return ofModes(aderdg, "QMemory", (6, aderdg.numMechanisms))


def porePressure(aderdg):
    """The pressure of the fluid in a porous solid, one of the unknowns, or None."""
    if not any(group.name == "p" for group in aderdg.primaryGroups()):
        return None
    return ofModes(aderdg, "QPressure")


def ofMaterial(aderdg, name, numNodes):
    """A tensor of a constant of the material: one for the cell, or, where the
    material varies inside it, one at every node, laid out like the strains."""
    if not aderdg.nodalMaterial:
        return Tensor(name, ())
    return OptionalDimTensor(
        name,
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numNodes,),
        alignStride=True,
    )


def compliance(aderdg, numNodes):
    """What gives the strain of a stress that the relaxation releases.

    In an isotropic solid, this is 1 / (2 mu), for the deviator of the stress
    (cf. bulkCompliance). In an anisotropic one, it is the compliance S[q, p] of
    the stress q and the strain p. The cell has one, or, where the material
    varies inside it, every node."""
    if aderdg.isIsotropic():
        return ofMaterial(aderdg, "plCompliance", numNodes)
    if aderdg.nodalMaterial:
        return Tensor("plCompliance", (numNodes, 6, 6), alignStride=True)
    return Tensor("plCompliance", (6, 6))


def bulkCompliance(aderdg, numNodes):
    """By how much the strain of a mean stress falls short of 1 / (2 mu) times it
    in an isotropic solid, 3 lambda / (2 mu (3 lambda + 2 mu)), laid out like
    the compliance; None for an anisotropic one, whose compliance holds it."""
    if not aderdg.isIsotropic():
        return None
    return ofMaterial(aderdg, "plBulkCompliance", numNodes)


def ratioOf(limit, value):
    """What a limit leaves of a value, as a share: one below it, since value /
    value = 1. (A value of zero, as at the nodes that pad the others, must not
    divide.)"""
    return yf.div(yf.minimum(limit, value), yf.maximum(value, 1e-30))


class Elements:
    """The elements of a solid with hysteresis (Iwan, 1967): elastic, perfectly
    plastic ones, which bear the deviator of the stress in parallel and yield one
    after the other (see model::plasticity::Backbone).

    Each takes its share of all that the deviator has changed by since the
    elements were stored last, and goes back to its strength where it exceeds
    that, at once, whatever the relaxation time. As long as none of them yields,
    they need not be stored: the change just grows on. And a node where none does
    releases nothing at all, so that it goes on as in a solid without elements.
    """

    def __init__(self, aderdg, numNodes, numSurfaces):
        def perNode(name, components=(), **kwargs):
            return OptionalDimTensor(
                name,
                aderdg.Q.optName(),
                aderdg.Q.optSize(),
                aderdg.Q.optPos(),
                (numNodes, *components),
                alignStride=True,
                **kwargs,
            )

        # what a cell holds: the deviators that the elements bear, the shares of the elements in the
        # shear modulus, their strengths in units of the reference stress, and that one
        self.stress = perNode("elementStress", (6, numSurfaces))
        self.share = Tensor("elementShare", (numSurfaces,))
        self.strength = Tensor("elementStrength", (numSurfaces,))
        self.reference = perNode("referenceStress")

        # what the deviator has changed by, and what each element would bear if it stayed elastic
        self.gained = perNode("plGained", (6,), temporary=True)
        self.loaded = perNode("plElementLoaded", (6, numSurfaces), temporary=True)
        self.weighted = perNode("plElementWeighted", (6, numSurfaces), temporary=True)
        self.tau = perNode("plElementTau", (numSurfaces,), temporary=True)
        self.limit = perNode("plElementLimit", (numSurfaces,), temporary=True)
        self.yields = perNode(
            "plElementYields", (numSurfaces,), temporary=True, datatype=Datatype.BOOL
        )
        # by which factor less one each element goes back, and what they release and bear together
        self.change = perNode("plElementChange", (numSurfaces,), temporary=True)
        self.released = perNode("plElementReleased", (6,), temporary=True)
        self.borne = perNode("plBorne", (6,), temporary=True)

    def operands(self):
        """What a cell with elements holds beyond the one without."""
        return self.stress, self.share, self.strength, self.reference

    def bear(self, deviator, secondInvariant, check):
        """The statements for what the elements bear of the deviator, `borne`,
        and what they release of it, `released`."""
        stored = yf.sum(self.stress["kpn"], "n")
        square = yf.mul(self.loaded["kqn"], self.weighted["kqn"])
        kept = ratioOf(self.limit["kn"], self.tau["kn"])
        return [
            check(self.gained["kp"], deviator["kp"] + -1.0 * stored),
            check(
                self.loaded["kpn"],
                self.stress["kpn"] + self.gained["kp"] * self.share["n"],
            ),
            check(self.weighted["kqn"], self.loaded["kqn"] * secondInvariant["q"]),
            check(self.tau["kn"], yf.sqrt(yf.sum(square, "q"))),
            check(self.limit["kn"], self.reference["k"] * self.strength["n"]),
            check(self.yields["kn"], yf.greater(self.tau["kn"], self.limit["kn"])),
            check(self.change["kn"], yf.add(kept, -1.0)),
            check(
                self.released["kp"],
                yf.sum(self.change["kn"] * self.loaded["kpn"], "n"),
            ),
            check(self.borne["kp"], deviator["kp"] + self.released["kp"]),
        ]

    def store(self, factor, relax):
        """The statement that stores the elements, whose stresses the relaxation of
        the solid changes by the `factor`."""
        kept = yf.mul(yf.add(self.change["kn"], 1.0), yf.add(factor["k"], 1.0))
        return relax(self.stress["kpn"], yf.mul(self.loaded["kpn"], kept))


def strainOf(aderdg, compliances, change, releasedMean, bulkNegative):
    """The strain ["kp"] of the change `change` of the stress, which takes
    `releasedMean` off its mean: at the nodes, or in a cell with one material in
    the modes as well."""
    ofCell, bulk = compliances
    if not aderdg.isIsotropic():
        if aderdg.nodalMaterial:
            return yf.sum(yf.mul(ofCell["kqp"], change["kq"]), "q")
        return change["kq"] * ofCell["qp"]
    index = "k" if aderdg.nodalMaterial else ""
    ofMean = bulk[index] * releasedMean["k"] * bulkNegative["p"]
    return ofCell[index] * change["kp"] + -1.0 * ofMean


def wholeCorrection(
    aderdg,
    db,
    operands,
    squaredModes,
    weights,
    onDevice=False,
    released=None,
    elements=None,
):
    """The plastic correction of a cell as one kernel (see model::plasticity for
    the yield criterion and the relaxation of a node):

    - a cell takes the bound of its stress alone where that stays within the
      yield margin,
    - and otherwise the total stress at the nodes and the yield criterion
      there,
    - and, where a node yields, the relaxation, the growth of the plastic
      strain and the change of the unknowns in the modes.

    A node yields by its shear stress, and by its mean stress where that exceeds
    the tension cutoff. Without one (a cutoff beyond every stress), what stands
    here for the mean stress adds zeros to all that changes.

    The stress that yields is the effective one, to which the pressure in the
    pores adds. The mechanisms of an attenuating solid take up the strain that
    is not plastic, so that their memory variables z_m, with
    z_m' = omega_m (e' - z_m), lose omega_m times the growth of the plastic
    strain (see plMemoryRate).

    The stresses at the nodes stay within the kernel. It counts the steps of
    the second and of the third kind of each cell.

    The change of the unknowns is added to them, unless `released` is given:
    released(change, memory, relax) returns what is done with the change of the
    stress ["kp"] and of the memory variables ["kpm"] (None without them)
    instead, by statements that it wraps in relax(target, value).

    With the `elements` of a solid with hysteresis (see Elements), these bear the
    deviator, and the criterion above holds for what they bear together. The
    yield margin holds for a cell that has not yielded yet: one that has gets
    its nodes checked in every step."""
    stress, loading, eta = operands
    bulkAverage, bulkNegative, secondInvariant = weights
    numNodes = db.v.shape()[0]
    pressure = porePressure(aderdg)
    memory = memoryVariables(aderdg)

    def tensor(name, shape=(), **kwargs):
        return OptionalDimTensor(
            name,
            aderdg.Q.optName(),
            aderdg.Q.optSize(),
            aderdg.Q.optPos(),
            shape,
            **kwargs,
        )

    def perNode(name, components=(), **kwargs):
        return tensor(name, (numNodes, *components), alignStride=True, **kwargs)

    def anyOf(values, index):
        """Whether one of the values holds, over the index and the simulations:
        a cell takes the same way for all of its simulations."""
        if aderdg.Q.hasOptDim():
            index = aderdg.Q.optName() + index
        return yf.any(values, index) if index else values

    # what a cell holds: the strains are laid out like QStressNodal, the parameters like meanStress
    strain = perNode("pstrain", (6,))
    cohesion = perNode("cohesionTimesCosAngularFriction")
    friction = perNode("sinAngularFriction")
    tension = perNode("tensionCutoff")
    compliances = compliance(aderdg, numNodes), bulkCompliance(aderdg, numNodes)
    yieldMargin = tensor("yieldMargin")
    checkedSteps = Tensor("checkedSteps", (), datatype=Datatype.I32)
    yieldedSteps = Tensor("yieldedSteps", (), datatype=Datatype.I32)
    # 1 - exp(-dt / Tv)
    relaxation = Scalar("oneMinusIntegratingFactor")

    weightedModes = ofModes(aderdg, "plWeightedModes", (6,), temporary=True)
    bound = tensor("plBound", temporary=True)
    exceeds = tensor("plExceeds", temporary=True, datatype=Datatype.BOOL)
    mayYield = Tensor("plMayYield", (), temporary=True, datatype=Datatype.BOOL)
    total = perNode("plTotal", (6,), temporary=True)
    mean = perNode("plMean", temporary=True)
    deviator = perNode("plDeviator", (6,), temporary=True)
    weighted = perNode("plWeighted", (6,), temporary=True)
    tauSquared = perNode("plTauSquared", temporary=True)
    tau = perNode("plTau", temporary=True)
    held = perNode("plHeldMean", temporary=True)
    limit = perNode("plTauLimit", temporary=True)
    yields = perNode("plYields", temporary=True, datatype=Datatype.BOOL)
    adjusts = Tensor("plAdjusts", (), temporary=True, datatype=Datatype.BOOL)
    factor = perNode("plFactor", temporary=True)
    releasedMean = perNode("plReleasedMean", temporary=True)
    update = perNode("plUpdate", (6,), temporary=True)
    growth = perNode("plGrowth", (6,), temporary=True)
    growthSquared = perNode("plGrowthSquared", temporary=True)

    exceedsMargin = anyOf(exceeds[""], "")
    exceedsLimits = yf.logical_or(
        yf.greater(tau["k"], limit["k"]), yf.greater(mean["k"], held["k"])
    )
    if elements is not None:
        hasYielded = anyOf(yf.greater(eta["k"], 0.0), "k")
        exceedsMargin = yf.logical_or(exceedsMargin, hasYielded)
        elementYields = yf.any(elements.yields["kn"], "n")
        exceedsLimits = yf.logical_or(exceedsLimits, elementYields)

    def check(lhs, rhs):
        return yf.assignIf(mayYield[""], lhs, rhs)

    def relax(lhs, rhs):
        return yf.assignIf(adjusts[""], lhs, rhs)

    # The change of the stress in the modes: summed up on its own and added to the stress once, for
    # the reason given in Local::computeIntegral. (The products on the device do so by themselves.)
    release = db.vInv["kl"] * update["lp"]
    if onDevice and memory is None and released is None:
        changes = [relax(stress["kp"], stress["kp"] + release)]
    else:
        change = ofModes(aderdg, "plChange", (6,), temporary=True)
        changes = [relax(change["kp"], release)]
        memoryChange = None
        if memory is not None:
            # The memory variables take of the strain of the released stress: one material in the cell
            # turns the change of the stress in the modes into it, and one that varies inside the
            # cell does so at the nodes.
            taken = ofModes(aderdg, "plReleasedStrain", (6,), temporary=True)
            if aderdg.nodalMaterial:
                strain_released = -1.0 * db.vInv["kl"] * growth["lp"]
            else:
                meanOfModes = ofModes(aderdg, "plReleasedMeanOfModes", temporary=True)
                meanReleased = db.vInv["kl"] * releasedMean["l"]
                changes.append(relax(meanOfModes["k"], meanReleased))
                strain_released = strainOf(
                    aderdg, compliances, change, meanOfModes, bulkNegative
                )
            changes.append(relax(taken["kp"], strain_released))
            rate = Tensor("plMemoryRate", (aderdg.numMechanisms,))
            memoryChange = taken["kp"] * rate["m"]
        if released is None:
            changes.append(relax(stress["kp"], stress["kp"] + change["kp"]))
            if memory is not None:
                changes.append(relax(memory["kpm"], memory["kpm"] + memoryChange))
        else:
            changes += released(change["kp"], memoryChange, relax)

    # what bears the deviator, up to the yield stress, and how the stress changes
    borne, bearing, storing = deviator, [], []
    if elements is not None:
        borne = elements.borne
        bearing = elements.bear(deviator, secondInvariant, check)
        storing = [elements.store(factor, relax)]
    updated = factor["k"] * borne["kp"] + releasedMean["k"] * bulkNegative["p"]
    if elements is not None:
        updated = updated + elements.released["kp"]

    # the effective stress of the waves
    effective, ofPressure = stress, []
    if pressure is not None:
        effective = ofModes(aderdg, "plEffective", (6,), temporary=True)
        ofPressure = [
            effective["lp"] <= stress["lp"] + -1.0 * pressure["l"] * bulkNegative["p"],
        ]

    # (A square is taken entry by entry, not as a product of three tensors, which would be
    # contracted over the components of the transposed stresses: so no node needs another one.)
    return [
        *ofPressure,
        # (cf. plBoundStress)
        weightedModes["lq"] <= effective["lq"] * secondInvariant["q"],
        squaredModes["l"] <= yf.sum(yf.mul(effective["lq"], weightedModes["lq"]), "q"),
        bound[""] <= largestNodalNorm(db.v, squaredModes),
        exceeds[""] <= yf.greater(bound[""], yieldMargin[""]),
        mayYield[""] <= exceedsMargin,
        check(checkedSteps[""], yf.add(checkedSteps[""], 1)),
        # the total stress and its deviator, and the yield criterion
        check(total["kp"], db.v["kl"] * effective["lp"] + loading["kp"]),
        check(mean["k"], total["kq"] * bulkAverage["q"]),
        check(deviator["kp"], total["kp"] + mean["k"] * bulkNegative["p"]),
        *bearing,
        check(weighted["kq"], borne["kq"] * secondInvariant["q"]),
        check(tauSquared["k"], yf.sum(yf.mul(borne["kq"], weighted["kq"]), "q")),
        check(tau["k"], yf.sqrt(tauSquared["k"])),
        # (the shear stress goes back to the strength under the mean stress that the relaxation
        # leaves, so that the two do not depend on their order)
        check(held["k"], yf.minimum(mean["k"], tension["k"])),
        check(
            limit["k"],
            yf.maximum(cohesion["k"] + -1.0 * held["k"] * friction["k"], 0.0),
        ),
        check(yields["k"], exceedsLimits),
        check(adjusts[""], anyOf(yields["k"], "k")),
        relax(yieldedSteps[""], yf.add(yieldedSteps[""], 1)),
        # the relaxation towards the yield stress; a node below it keeps its stress
        relax(factor["k"], relaxation * yf.add(ratioOf(limit["k"], tau["k"]), -1.0)),
        relax(releasedMean["k"], relaxation * (mean["k"] + -1.0 * held["k"])),
        relax(update["kp"], updated),
        *storing,
        # the plastic strain that the released stress turns into, and its norm
        relax(
            growth["kp"],
            -1.0 * strainOf(aderdg, compliances, update, releasedMean, bulkNegative),
        ),
        relax(strain["kp"], strain["kp"] + growth["kp"]),
        relax(weighted["kq"], growth["kq"] * secondInvariant["q"]),
        relax(growthSquared["k"], yf.sum(yf.mul(growth["kq"], weighted["kq"]), "q")),
        relax(eta["k"], eta["k"] + yf.sqrt(growthSquared["k"])),
        *changes,
    ]


def hasStresses(aderdg):
    """Whether the material has the six stresses of a solid, which may yield."""
    return any(
        group.kind == QuantityKind.SYM_TENSOR2 for group in aderdg.primaryGroups()
    )


def addKernels(
    generator,
    aderdg,
    matricesDir,
    PlasticityMethod,
    numSurfaces,
    targets,
    deviceKernel=False,
):
    """The kernels of the plasticity. The host runs the correction as one kernel
    (see wholeCorrection), and so does the device with `deviceKernel`;
    otherwise, it runs a chain of kernels, with the yield criterion and the
    relaxation written by hand. The cells with hysteresis have a kernel of their
    own, for `numSurfaces` elements at each node (see Elements), which the chain
    has no counterpart of. A fluid, which cannot yield, needs none."""
    # Load matrices
    db = parseJSONMatrixFile(
        f"{matricesDir}/plasticity-{PlasticityMethod}-matrices-{aderdg.order}.json",
        clones=dict(),
        alignStride=aderdg.alignStride,
    )
    numNodes = db.v.shape()[0]

    num3DBasisFunctions = aderdg.num3DBasisFunctions()
    sShape = (num3DBasisFunctions, 6)
    QStress = OptionalDimTensor(
        "QStress",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        sShape,
        alignStride=True,
    )

    iShape = (numNodes, 6)

    initialLoading = OptionalDimTensor(
        "initialLoading",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        iShape,
    )

    QStressNodal = OptionalDimTensor(
        "QStressNodal",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        iShape,
        alignStride=True,
    )
    QEtaNodal = OptionalDimTensor(
        "QEtaNodal",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numNodes,),
        alignStride=True,
    )
    # for the plastic moment, in double precision (see Widening)
    widening = aderdg.widening()
    QEtaNodalProject = OptionalDimTensor(
        "QEtaNodalProject",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (aderdg.num3DQuadraturePoints(),),
        alignStride=True,
        datatype=widening.datatype,
    )

    selectBulkAverage = Tensor(
        "selectBulkAverage", (6,), spp={(i,): str(1.0 / 3.0) for i in range(3)}
    )
    selectBulkNegative = Tensor(
        "selectBulkNegative", (6,), spp={(i,): "-1.0" for i in range(3)}
    )
    weightSecondInvariant = Tensor(
        "weightSecondInvariant",
        (6,),
        spp={(i,): str(1.0 / 2.0) if i < 3 else "1.0" for i in range(6)},
    )

    # What the waves add to the stress at the nodes of a cell at most, in the norm
    # sqrt(0.5 s_ij s_ij): where that stays below the yield margin of the cell
    # (model::PlasticityData), none of its nodes yields.
    squaredModes = OptionalDimTensor(
        "plSquaredModes",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num3DBasisFunctions,),
        alignStride=True,
        temporary=True,
    )
    stressBound = OptionalDimTensor(
        "stressBound",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (),
    )
    generator.add(
        "plBoundStress",
        [
            squaredModes["l"]
            <= QStress["lq"] * QStress["lq"] * weightSecondInvariant["q"],
            stressBound[""] <= largestNodalNorm(db.v, squaredModes),
        ],
    )
    onDevice = "gpu" in targets and hasStresses(aderdg)

    def addCorrection(name, elements=None):
        def correction(**options):
            return wholeCorrection(
                aderdg,
                db,
                (QStress, initialLoading, QEtaNodal),
                squaredModes,
                (selectBulkAverage, selectBulkNegative, weightSecondInvariant),
                elements=elements,
                **options,
            )

        generator.add(name, correction())
        if onDevice and deviceKernel:
            operands = elements.operands() if elements is not None else ()
            generator.add(
                f"gpu_{name}",
                addressing.overCells(correction(onDevice=True), ofThese=operands),
                target="gpu",
            )

    if hasStresses(aderdg):
        addCorrection("plasticity")
        addCorrection("plasticityHysteresis", Elements(aderdg, numNodes, numSurfaces))

    # for the "old" output
    nodalVar = OptionalDimTensor(
        "nodalVar",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numNodes,),
        alignStride=True,
    )
    modalVar = OptionalDimTensor(
        "modalVar",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num3DBasisFunctions,),
        alignStride=True,
    )
    generator.add(
        "plOutput",
        modalVar["k"] <= db.vInv["kl"] * nodalVar["l"],
    )
    # end for the "old" output

    if QEtaNodal.shape() == QEtaNodalProject.shape():
        generator.add(
            "plProject",
            QEtaNodalProject["l"] <= widening.term(QEtaNodal["l"]),
            attrs=cold_kernel_attrs(),
        )
    else:
        generator.add(
            "plProject",
            QEtaNodalProject["p"]
            <= widening.constant(aderdg.db.evalAtQP)[aderdg.t("pk")]
            * widening.constant(db.vInv)["kl"]
            * widening.term(QEtaNodal["l"]),
            attrs=cold_kernel_attrs(),
        )

    for target in targets:
        if target == "gpu" and (deviceKernel or not onDevice):
            continue
        name_prefix = generate_kernel_name_prefix(target)

        generator.add(
            f"{name_prefix}plConvertToNodal",
            QStressNodal["kp"] <= db.v["kl"] * QStress["lp"] + initialLoading["kp"],
            target=target,
        )

        generator.add(
            f"{name_prefix}plConvertToModal",
            QStress["kp"] <= QStress["kp"] + db.vInv["kl"] * QStressNodal["lp"],
            target=target,
            attrs={"flags": True},
        )

    # what the plastic strain of a cell is kept in: its components, like the nodal stress, and what
    # accumulates of it (cf. LTSPlasticity::PStrain)
    return QStressNodal, QEtaNodal


def includeTensors(matricesDir, aderdg, PlasticityMethod, includeTensors):
    """Adds the tensors that the C++ code reads although no kernel uses them."""
    db = parseJSONMatrixFile(
        f"{matricesDir}/plasticity-{PlasticityMethod}-matrices-{aderdg.order}.json",
        clones=dict(),
        alignStride=aderdg.alignStride,
    )
    includeTensors.add(db.vNodes)

    numNodes = db.v.shape()[0]

    # what holds one value per node: the parameters of the cells (model::PlasticityData)
    meanStress = OptionalDimTensor(
        "meanStress",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numNodes,),
        alignStride=True,
    )
    includeTensors.add(meanStress)
    includeTensors.add(compliance(aderdg, numNodes))
    if aderdg.isIsotropic():
        includeTensors.add(bulkCompliance(aderdg, numNodes))

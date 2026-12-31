# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Continuum damage-breakage rheology.

The state is a strain tensor, a velocity, and the two internal variables of the
rheology: the damage alpha and the breakage B. Neither internal variable takes
part in the face coupling -- they evolve through source terms local to the cell
-- so both sit in the layout without a face role.

The strain carries the traction role even though it is a strain rather than a
stress. The two transform alike under the face rotation, which is what the role
drives today; that the mechanical traction is a derived quantity here, obtained
from sigma(eps, alpha, B), is a distinction the face machinery does not yet
draw.

Stress is a convex blend of a solid and a granular branch, weighted by B. The
solid branch degrades with alpha through the coupling modulus gammaR; the
granular branch is a polynomial in the strain invariant ratio xi with four
coefficients. Damage and breakage grow with the strain energy once xi passes
the onset threshold, and the damage heals under compaction below it.
"""

import numpy as np
import yateto.functions as yf
from kernels.aderdg.nonlinearck import NonLinearCK
from kernels.common import generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from kernels.quantities import FaceRole, QuantityGroup, QuantityKind
from yateto import Scalar, Tensor
from yateto.type import AddressingMode, Datatype

#: Position of the two internal variables on the quantity axis.
ALPHA = 9
BREAKAGE = 10

#: The names of these two internal variables, in the order of their columns.
INTERNAL = ("alpha", "breakage")

#: Selects the trace of a symmetric tensor in Voigt order.
TRACE = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])

#: Weights the Voigt components so a plain contraction gives eps_ij eps_ij.
VOIGT_SQUARE = np.array([1.0, 1.0, 1.0, 2.0, 2.0, 2.0])


#: Rows of the directional flux fed by the velocity, as (source, target, factor).
#: The strain equations transport the symmetric velocity gradient, so the shear
#: rows pick up a half.
VELOCITY_FLUX = (
    ((0, 0, -1.0), (1, 3, -0.5), (2, 5, -0.5)),
    ((1, 1, -1.0), (0, 3, -0.5), (2, 4, -0.5)),
    ((2, 2, -1.0), (1, 4, -0.5), (0, 5, -0.5)),
)

#: Rows of the directional flux fed by the stress, as (Voigt source, target).
#: The momentum equations transport the traction of a face normal to the
#: direction, scaled by the inverse density.
STRESS_FLUX = (
    ((0, 6), (3, 7), (5, 8)),
    ((3, 6), (1, 7), (4, 8)),
    ((5, 6), (4, 7), (2, 8)),
)


def fluxMap(rows, sourceExtent, targetExtent, factor=-1.0):
    """The matrix of a directional flux, from rows of the form (source, target) or
    (source, target, factor)."""
    values = np.zeros((sourceExtent, targetExtent))
    for row in rows:
        source, target = row[0], row[1]
        values[source, target] = row[2] if len(row) > 2 else factor
    return values


#: The isotropic identity in Voigt, so that contracting it with a strain gives
#: that strain back: the shear rows carry a half because the Voigt pair counts
#: twice.
ISOTROPIC_VOIGT = np.diag([1.0, 1.0, 1.0, 0.5, 0.5, 0.5])


def velocityRows(dim):
    """Velocity rows of one direction, in the quantity numbering."""
    return tuple((6 + row[0], row[1], row[2]) for row in VELOCITY_FLUX[dim])


def momentumMap():
    """Which velocity a stress accelerates: a one for each (direction of the flux,
    component of the stress in Voigt order, velocity)."""
    values = np.zeros((3, 6, 3))
    for dim in range(3):
        for voigt, velocity in STRESS_FLUX[dim]:
            values[dim, voigt, velocity - 6] = 1.0
    return values


def voigtLift(extent):
    """Puts a symmetric tensor in Voigt order at the place of the strain among `extent`
    quantities, weighted with VOIGT_SQUARE."""
    values = np.zeros((6, extent))
    for i in range(6):
        values[i, i] = VOIGT_SQUARE[i]
    return values


def velocityLift(extent):
    """Puts the velocities at their places among `extent` quantities."""
    values = np.zeros((3, extent))
    for i in range(3):
        values[i, 6 + i] = 1.0
    return values


def strainSelector(extent):
    """Picks the strain out of `extent` quantities."""
    values = np.zeros((extent, 6))
    for i in range(6):
        values[i, i] = 1.0
    return values


def unit(position, extent):
    """The vector of the length `extent` with a one at `position`, and zeros elsewhere."""
    values = np.zeros(extent)
    values[position] = 1.0
    return values


class DamageADERDG(NonLinearCK):
    """The nonlinear solver with the law of this material: the stress and the growth of
    the damage and of the breakage, at points of the cells and of their faces."""

    def __init__(self, order, multipleSimulations, matricesDir, memLayout, **kwargs):
        super().__init__(order, multipleSimulations, matricesDir)
        # The type the kernels compute in, for the one place that has to name
        # it: a comparison cast into a factor.
        self.workingType = (
            Datatype.F32 if kwargs.get("precision") in ("s", "f32") else Datatype.F64
        )
        # Whether the material varies inside a cell (the companion of
        # MATERIAL_NODAL): the pointwise response then reads it at every node
        # of the step, where the build samples it, while what linearises about
        # the cell -- the operator of the recursion, the flux of a face --
        # keeps the material of the cell, the mean of the samples.
        self.nodalParameters = bool(kwargs.get("material_nodal", False))
        # Whether a cell may be curved (the companion of CURVILINEAR, which
        # samples the material as the one of MATERIAL_NODAL does): the metric
        # then varies inside a cell, so the recursion and the volume term apply
        # it at the nodes of the step, every face takes its normal and its
        # scale at the points its flux is integrated at, and the cell is
        # weight-adjusted with its Jacobian determinant (see _configureCurved).
        # Kept apart from `curvilinear`, which names the scheme of the linear
        # solvers -- their split volume term, the rotation of a face per point,
        # the frame of a fault per point -- none of which this solver has.
        self.curvedCells = bool(kwargs.get("curvilinear", False))
        if self.curvedCells and not self.nodalParameters:
            raise ValueError(
                "a curved damaged cell samples its material at the nodes of its "
                "step, which only a build with MATERIAL_NODAL does"
            )
        # The operator of a damaged material follows its state and is assembled
        # per step (starMatrix); it has no factorisation into material
        # coefficients, which the companion would otherwise ask for.
        self.configure(
            matricesDir,
            memLayout,
            dict(kwargs, factored_star=False, curvilinear=False),
        )

    #: Material parameters the kernels read per element, in the order they sit
    #: in the tensor that carries them.
    ParameterOrder = (
        "rhoInv",
        "lambda0",
        "mu0",
        "gammaR",
        "xi0",
        "damageRate",
        "breakageRate",
        "healingRate",
        "betaAlpha",
        "aB0",
        "aB1",
        "aB2",
        "aB3",
        "backgroundHeld",
        "boundFixed",
        "fixedBound",
        "pointsKept",
    )

    #: What stops growing where the damage reaches its bound: the cell as a
    #: whole, or every node on its own, with the polynomials of the cell limited
    #: (atPoints; see stepStatements and internalUpdateStatements). The latter
    #: costs the step some ten percent more, hence a kernel of its own.
    StepKernels = {
        "damageStep": {"atPoints": False},
        "damagePointStep": {"atPoints": True},
    }

    #: Both families are three matrices with one pattern each: the geometry a
    #: cell was meshed with, and the operator the recursion transports by.
    StarClones = {
        "star": ["star(0)", "star(1)", "star(2)"],
        "transport": ["transport(0)", "transport(1)", "transport(2)"],
    }

    def starMatrix(self, dim):
        """What the derivative recursion transports by.

        Not the geometry: the operator this material transports by follows the
        state, so it is assembled per step and the name that carries it is the
        assembled one.
        """
        return self.db.transport[dim]

    def primaryGroups(self):
        return [
            QuantityGroup("eps", QuantityKind.SYM_TENSOR2, FaceRole.TRACTION),
            QuantityGroup("v", QuantityKind.VECTOR, FaceRole.VELOCITY),
            QuantityGroup("alpha", QuantityKind.INVARIANT),
            QuantityGroup("breakage", QuantityKind.INVARIANT),
        ]

    def name(self):
        return "damage"

    def addStepTensors(self):
        """Everything the step kernel reads or keeps between its statements.

        The nodal quantities are temporaries: one set, rewritten at every time
        node, so the kernel needs no scratch of its own beyond what yateto
        allocates for it. Only alpha and B survive a node, because they march.
        """
        nodes = self.numNodes()
        nq = self.numQuantities()

        # The material is a property of the cell, and a scalar argument is
        # uniform over a batch, so the parameters arrive as one tensor per
        # element. Each is pulled out of it once per kernel with a constant
        # selector, into a value of rank zero; from there on it reads and
        # behaves exactly like a scalar.
        self.parameterNames = self.ParameterOrder
        count = len(self.parameterNames)
        self.materialParameters = Tensor("materialParameters", (count,))
        self.parameterPicks = {
            name: Tensor(
                f"pick{name[0].upper()}{name[1:]}", (count,), unit(index, count)
            )
            for index, name in enumerate(self.parameterNames)
        }
        self.parameterValues = {
            name: Tensor(name, (), temporary=True) for name in self.parameterNames
        }

        self.rhoInv = self.parameterValues["rhoInv"][""]
        self.lambda0 = self.parameterValues["lambda0"][""]
        self.mu0 = self.parameterValues["mu0"][""]
        self.gammaR = self.parameterValues["gammaR"][""]
        self.xi0 = self.parameterValues["xi0"][""]
        self.damageRate = self.parameterValues["damageRate"][""]
        self.breakageRate = self.parameterValues["breakageRate"][""]
        self.healingRate = self.parameterValues["healingRate"][""]
        self.betaAlpha = self.parameterValues["betaAlpha"][""]
        self.aB = [self.parameterValues[f"aB{i}"][""] for i in range(4)]
        if self.nodalParameters:
            self.materialParametersNodal = Tensor(
                "materialParametersNodal", (nodes, count)
            )
            self.nodalParameterValues = {
                name: Tensor(f"{name}Nodal", (nodes,), temporary=True)
                for name in self.parameterNames
            }
            # What the derivative recursion needs where it applies the tangent
            # at the nodes (recursionOperand): the six components of a Voigt
            # vector summed, and the columns of the velocity kept.
            self.voigtSum = Tensor("voigtSum", (6,), np.ones(6))
            lift = velocityLift(nq)
            self.keepVelocity = Tensor("keepVelocity", (nq, nq), lift.T @ lift)

        # A value of the cell at every node.
        self.nodeOnes = Tensor("nodeOnes", (nodes,), np.ones(nodes))

        # Guards xi against a vanishing second invariant. Tied to the working
        # precision rather than to the model, hence not a model parameter.
        self.floor = Scalar("invariantFloor")

        self.trace = Tensor("traceSelect", (6,), TRACE)
        self.voigt = Tensor("voigtSquare", (6,), VOIGT_SQUARE)
        self.pickAlpha = Tensor("selectAlpha", (nq,), unit(ALPHA, nq))
        self.pickBreakage = Tensor("selectBreakage", (nq,), unit(BREAKAGE, nq))
        self.epsInit = Tensor("epsInit", (6,))
        if self.nodalParameters:
            self.epsInitNodal = Tensor("epsInitNodal", (nodes, 6))
        # The modes of a field onto its mean over the cell, formed from the
        # weights of a rule and the evaluation at its points: so it does not
        # depend on how the basis is normalized.
        self.cellMean = Tensor(
            "cellMean", (self.num3DBasisFunctions(),), self.modalMeanWeights()
        )
        self.pickStrain = Tensor("selectStrain", (nq, 6), strainSelector(nq))
        # Where the velocity feeds a row of the strain, per reference direction:
        # geometry alone, without a modulus.
        self.strainFlux = Tensor(
            "strainFlux",
            (3, nq, nq),
            np.stack([fluxMap(velocityRows(d), nq, nq) for d in range(3)]),
        )
        # Where a row of the stress feeds a velocity. The Voigt index of the row
        # is the one of the pair (velocity, direction), as the table of the
        # stress fluxes already says.
        self.momentumPlace = Tensor("momentumPlace", (3, 6, 3), momentumMap())
        # Lifts the index of the velocity onto the axis of the quantities. Not
        # before, so that what lies in between stays as narrow as its content.
        self.liftVelocity = Tensor("liftVelocity", (3, nq), velocityLift(nq))
        self.deltaVoigt = Tensor("deltaVoigt", (6,), TRACE)
        self.isotropicVoigt = Tensor("isotropicVoigt", (6, 6), ISOTROPIC_VOIGT)
        # Carries the Voigt weight, and lifts the index of the strain onto the
        # axis of the quantities at once. A constant, so that the pattern comes
        # along.
        self.voigtDiagonal = Tensor("voigtDiagonal", (6, nq), voigtLift(nq))
        self.unitColumn = Tensor("unitColumn", (1,), np.ones(1))
        # Where a cell value goes when it has to sit in a modal column: the
        # modes of a constant function (cellValueModes). A statement that puts
        # one there writes those, and the assignment clears the other modes of
        # the column, on a device as on the host.
        self.constantMode = Tensor(
            "constantMode", (self.num3DBasisFunctions(),), self.cellValueModes()
        )

        def temporary(name, columns=None, datatype=None):
            return self.nodalTensor(name, columns, temporary=True, datatype=datatype)

        self.eps = temporary("epsTotal", 6)
        self.i1 = temporary("invariantI1")
        self.i2 = temporary("invariantI2")
        self.rootI2 = temporary("rootI2")
        self.xi = temporary("xi")
        self.intact = temporary("intact")
        self.twoMuEff = temporary("twoMuEff")
        # The isotropic pair of the blended tangent, which is what a bound on a
        # wave is formed from. Not the solid pair: past a breakage of zero the
        # moduli a wave sees are not the ones the solid branch has.
        self.lambdaBlend = temporary("lambdaBlend")
        self.twoMuBlend = temporary("twoMuBlend")
        self.sigmaNodal = temporary("sigmaNodal", 6)
        # The background the boundaries hold (backgroundHeld): the initial
        # strain, its trace and the stress of the undamaged material under it.
        self.heldStrain = temporary("heldBackgroundStrain", 6)
        self.heldTrace = temporary("heldBackgroundTrace")
        self.heldBackground = temporary("heldBackgroundStress", 6)
        self.critical = temporary("criticalDamage")
        # The two moduli relative to mu0, which is what the critical damage is
        # computed in; see stepStatements.
        if self.nodalParameters:
            self.gammaRatio = temporary("gammaRatio")
            self.lambdaRatio = temporary("lambdaRatio")
        else:
            self.gammaRatio = Tensor("gammaRatio", (), temporary=True)
            self.lambdaRatio = Tensor("lambdaRatio", (), temporary=True)
        self.drive = temporary("damageDrive")
        # The damage at which growth stops: the critical damage, or a fixed one.
        self.damageCap = temporary("damageCap")
        # Where every node stops on its own: the growth of the breakage before it
        # is limited, and the share of the growth of both that a node has room
        # for.
        self.breakageDrive = temporary("breakageDrive")
        self.growthShare = temporary("growthShare")
        # A truth value, and declared as one: a temporary without a datatype
        # is the working precision, and then the condition written into it is
        # a bool where it is written and a double where it is read.
        self.growing = temporary("damageGrowing", datatype=Datatype.BOOL)
        # One per time node, not one reused: a node reaches its damage by
        # weighing every source sampled before it, so those have to still be
        # there. They are scalars per quadrature point, so the whole history
        # costs less than one nodal stress.
        self.sourceAlpha = [
            temporary(f"sourceAlpha{q}") for q in range(self.numTimeNodes())
        ]
        self.sourceBreakage = [
            temporary(f"sourceBreakage{q}") for q in range(self.numTimeNodes())
        ]
        # The integrals are accumulated at the nodes and projected once. The
        # projection is linear, so it commutes with the quadrature sum, and
        # doing it per node would run the same matrix over the same tensor
        # once per node for nothing.
        self.sigmaIntegral = temporary("sigmaIntegral", 6)
        # The stress of a node in modal form. Projected once and combined
        # afterwards: the projection is the expensive part, and every
        # coefficient of the expansion is a combination of the same ones.
        # One per variable, not two columns of one: a temporary written
        # through two subslices gets a buffer per statement, and then only the
        # last of them is the tensor.
        self.alphaModal = Tensor(
            "alphaModal", (self.num3DBasisFunctions(),), temporary=True
        )
        self.breakageModal = Tensor(
            "breakageModal", (self.num3DBasisFunctions(),), temporary=True
        )
        self.sigmaModal = OptionalDimTensor(
            "sigmaModal",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (self.num3DBasisFunctions(), 6),
            alignStride=True,
            temporary=True,
        )
        # One accumulator per source, not two columns of one. A temporary that
        # is written through two different subslices gets a buffer per
        # statement, and then only the last of them is the tensor: the two
        # columns would live in two places and the projection would read one.
        # The sources integrate into what the corrector lifts; the values
        # themselves integrate into what a face reads.
        self.alphaValueIntegral = temporary("alphaValueIntegral", 1)
        self.breakageValueIntegral = temporary("breakageValueIntegral", 1)
        self.alphaIntegral = temporary("alphaIntegral", 1)
        self.breakageIntegral = temporary("breakageIntegral", 1)
        # Where every node stops on its own: what the damage and the breakage of
        # each node have beyond the polynomials of the cell, if it keeps that
        # (pointsKept), else zero; and what that gains in the step, which the
        # corrector adds to it, as it adds the integral of the sources to the
        # polynomials.
        self.internalDeviation = self.nodalTensor("internalDeviation", 2)
        self.deviationI = self.nodalTensor("deviationI", 2)
        self.pickColumn = [
            Tensor(f"selectInternal{i}", (2,), unit(i, 2)) for i in range(2)
        ]
        # Of each of the two, in internalUpdateStatements: the polynomial the
        # step starts from at the nodes, what it grows by, as modes and at the
        # nodes, what it reaches there, and what limits it: its largest and its
        # smallest value, the bounds of the two, the mean over the cell, and
        # how far the polynomial goes towards that mean.
        self.internalStart = [temporary(f"{name}Start") for name in INTERNAL]
        self.internalGrowth = [
            OptionalDimTensor(
                f"{name}Growth",
                self.Q.optName(),
                self.Q.optSize(),
                self.Q.optPos(),
                (self.num3DBasisFunctions(), 1),
                alignStride=True,
                temporary=True,
            )
            for name in INTERNAL
        ]
        self.internalGrowthNodal = [
            temporary(f"{name}GrowthNodal", 1) for name in INTERNAL
        ]
        self.internalReached = [temporary(f"{name}Reached") for name in INTERNAL]
        (
            self.internalTop,
            self.internalBottom,
            self.internalUpper,
            self.internalLower,
            self.internalMean,
            self.internalLimit,
        ) = (
            [Tensor(f"{name}{what}", (1,), temporary=True) for name in INTERNAL]
            for what in ("Top", "Bottom", "Upper", "Lower", "Mean", "Limit")
        )
        # The largest of the two over the nodes, which the guard of the sources
        # compares.
        self.maxAlpha = Tensor("maxAlpha", (1,), temporary=True)
        self.maxBreakage = Tensor("maxBreakage", (1,), temporary=True)

        # The two that march live across the nodes but not beyond the kernel.
        # The wave speed does: the face coupling is scaled with it.
        self.alphaNodal = temporary("alphaNodal")
        self.breakageNodal = temporary("breakageNodal")
        self.nodeWave = Tensor("nodeWaveSpeed", (1,), temporary=True)
        self.waveIntegral = Tensor("waveIntegral", (1,), temporary=True)
        self.nodeShear = Tensor("nodeShearSpeed", (1,), temporary=True)
        self.shearIntegral = Tensor("shearIntegral", (1,), temporary=True)

        if self.curvedCells:
            self._configureCurved()

    def _configureCurved(self):
        """What a cell that may be curved carries beyond one that is not, and
        the constants its kernels apply.

        The metric of a curved cell varies inside it, so the cell carries it at
        the nodes of its step (DAMAGE_POINTS), where it already forms its
        response: the rows of the inverse Jacobian, which the recursion of the
        predictor takes the derivative along the physical directions with
        (recursionDerivative), and those times the Jacobian determinant J, the
        cofactor, which the volume term of the corrector integrates the flux
        against the gradient of the test functions with, in the weak form, as
        on a straight-sided cell (addCellIntegral). The cell is tested with the
        basis and weighed with J: the inverse of its mass matrix is applied as
        M^-1 M_(1/J) M^-1 -- what its volume term and its faces lift, read at
        the nodes, times 1 / J there (curvedWeight), projected back (weight
        adjusted DG, Chan, Hewett and Warburton 2017). Nothing else carries
        the material: the flux is linear in what a cell transports, and the
        density, which divides the momentum, is the one of the cell.

        A face takes its flux at the points of the rule it is integrated with
        (faceQuadPoints), with its outward unit normal there (curvedFaceNormal)
        and its scale (curvedFaceScale: what the pair of a straight face is
        scaled with, the average of its two sides included, with half the
        surface Jacobian of the point in the place of the area of the face, and
        without 1 / J, which comes in through the weight); see traceCorrector. Which of the faces a face is
        -- with a neighbour, a mirror (a free surface, a wall), an outflow -- and
        which flux it dissipates with, the face says in a few scalars
        (curvedFaceKind).

        A cell of the companion that is straight-sided takes the same path,
        with a metric and a J that are the same at every point; it computes
        what a cell of its configuration does, to rounding.
        """
        nodes = self.numNodes()
        nq = self.numQuantities()
        faceNodes = self.numFaceFluxPoints()

        # the reference coordinates of the nodes, at which the host evaluates
        # the metric (see initializer::CurvedCell): the points of the step
        self.operatorNodes = Tensor(
            "operatorNodes",
            self.nodeCoordinates.shape(),
            spp=dict(self.nodeCoordinates.values()),
            alignStride=self.alignStride("operatorNodes"),
        )
        # one per reference direction r, its rows the nodes and its columns
        # the physical directions d: (J^-1)_rd, and J (J^-1)_rd
        self.curvedGradients = [
            Tensor(f"curvedGradients({r})", (nodes, 3)) for r in range(3)
        ]
        self.curvedCofactor = [
            Tensor(f"curvedCofactor({r})", (nodes, 3)) for r in range(3)
        ]
        self.curvedWeight = Tensor("curvedWeight", (nodes,))
        self.curvedFaceNormal = Tensor("curvedFaceNormal", (faceNodes, 3))
        self.curvedFaceScale = Tensor("curvedFaceScale", (faceNodes,))
        # neighbour, own trace and own velocity, and what a mirror takes off the
        # traction, off its normal part, and off the normal velocity; the
        # weights of the jumps of the strain and of the velocity themselves, of
        # the strain rows and of the velocity rows of either family of the
        # upwind flux, and of the strain in the plane of the face; and the
        # inverse density of the cell (see traceCorrector)
        self.CurvedFaceKindNames = (
            "kindNeighbor",
            "kindOwn",
            "kindOwnVelocity",
            "kindMirror",
            "kindMirrorNormal",
            "kindMirrorVelocity",
            "kindRusanovStrain",
            "kindRusanovVelocity",
            "kindPressureStrain",
            "kindPressureVelocity",
            "kindShearStrain",
            "kindShearVelocity",
            "kindPlaneStrain",
            "kindPlaneTrace",
            "kindPlaneNormal",
            "kindDensity",
        )
        kinds = len(self.CurvedFaceKindNames)
        self.curvedFaceKind = Tensor("curvedFaceKind", (kinds,))
        self.curvedKindPicks = {
            name: Tensor(f"pick{name[0].upper()}{name[1:]}", (kinds,), unit(i, kinds))
            for i, name in enumerate(self.CurvedFaceKindNames)
        }
        self.curvedKindValues = {
            name: Tensor(name, (), temporary=True) for name in self.CurvedFaceKindNames
        }

        # a Voigt vector of tensor components as the tensor, and a tensor --
        # symmetrised -- as its Voigt vector
        voigtPairs = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))
        toTensor = np.zeros((6, 3, 3))
        toVoigt = np.zeros((3, 3, 6))
        for c, (a, b) in enumerate(voigtPairs):
            toTensor[c, a, b] = 1.0
            toTensor[c, b, a] = 1.0
            if a == b:
                toVoigt[a, b, c] = 1.0
            else:
                toVoigt[a, b, c] = 0.5
                toVoigt[b, a, c] = 0.5
        self.voigtToTensor = Tensor("voigtToTensor", (6, 3, 3), toTensor)
        self.tensorToVoigt = Tensor("tensorToVoigt", (3, 3, 6), toVoigt)
        # the strain and the velocity rows of the state, from their components
        self.strainRows = Tensor("strainRows", (6, nq), strainSelector(nq).T)
        self.velocityRowsLift = Tensor("velocityRowsLift", (3, nq), velocityLift(nq))
        # where the stress the recursion carries in the columns of the strain
        # (recursionOperand) drives the momentum of direction d: the tangent of
        # a straight cell in addTransport with a unit drive
        momentum = np.einsum(
            "qc,dci,ip->dqp", strainSelector(nq), momentumMap(), velocityLift(nq)
        )
        self.momentumFlux = Tensor("momentumFlux", (3, nq, nq), momentum)

    def _curvedTensors(self):
        """The temporaries of the kernels of a cell that may be curved, made
        once for all the kernels that use them."""
        if not hasattr(self, "_curved"):
            nodes = self.numNodes()
            nq = self.numQuantities()
            nt = self.numTransportQuantities()
            faceNodes = self.numFaceFluxPoints()

            def nodal(name, shape):
                return Tensor(name, (nodes,) + shape, temporary=True)

            def face(name, shape=()):
                return Tensor(name, (faceNodes,) + shape, temporary=True)

            def modal(name, columns):
                return OptionalDimTensor(
                    name,
                    self.Q.optName(),
                    self.Q.optSize(),
                    self.Q.optPos(),
                    (self.num3DBasisFunctions(), columns),
                    alignStride=True,
                    temporary=True,
                )

            self._curved = {
                # the recursion
                "reference": [nodal(f"curvedReference{r}", (nq,)) for r in range(3)],
                "physical": nodal("curvedPhysical", (3, nq)),
                # the volume term
                "velocity": nodal("curvedVelocity", (3,)),
                "stress": nodal("curvedStress", (6,)),
                "flux": nodal("curvedFlux", (3, nq)),
                "against": [nodal(f"curvedAgainst{r}", (nq,)) for r in range(3)],
                "volume": modal("curvedVolume", nq),
                "weighted": nodal("curvedWeighted", (nq,)),
                # the faces
                "own": face("curvedOwn", (nt,)),
                "reflected": face("curvedReflected", (nt,)),
                "normalNormal": face("curvedNormalNormal", (6,)),
                "strainNormal": face("curvedStrainNormal", (3,)),
                "strainNormalNormal": face("curvedStrainNormalNormal"),
                "stressNormal": face("curvedStressNormal", (3,)),
                "stressNormalNormal": face("curvedStressNormalNormal"),
                "ownVelocityNormal": face("curvedOwnVelocityNormal"),
                "otherStrain": face("curvedOtherStrain", (6,)),
                "otherVelocity": face("curvedOtherVelocity", (3,)),
                "otherStress": face("curvedOtherStress", (6,)),
                "jumpNormal": face("curvedJumpNormal", (3,)),
                "jumpNormalNormal": face("curvedJumpNormalNormal"),
                "jumpPlaneTrace": face("curvedJumpPlaneTrace"),
                "traction": face("curvedTraction", (3,)),
                "tractionNormal": face("curvedTractionNormal"),
                "velocityNormal": face("curvedVelocityNormal"),
                "shearTraction": face("curvedShearTraction", (3,)),
                "faceFlux": face("curvedFaceFlux", (nq,)),
                "pressureSpeed": Tensor("curvedPressureSpeed", (), temporary=True),
                "shearSpeed": Tensor("curvedShearSpeed", (), temporary=True),
            }
        return self._curved

    def transportStrainOffset(self):
        return self.transportGroupSlice("eps")[0]

    def materialParameterNames(self):
        return self.parameterNames

    def parameterStatements(self):
        """Pulls every material parameter out of the cell's parameter tensor."""
        return [
            self.parameterValues[name][""]
            <= self.materialParameters["z"] * self.parameterPicks[name]["z"]
            for name in self.parameterNames
        ]

    def pointwiseParameterStatements(self):
        """Pulls the parameters the pointwise response reads: those of the
        cell, and where the material varies inside it, its value at every
        node as well."""
        statements = self.parameterStatements()
        if self.nodalParameters:
            statements += self.nodalParameterStatements(self.parameterNames)
        return statements

    def nodalParameterStatements(self, names):
        """Pulls the parameters `names` at every node, where the material
        varies inside the cell."""
        return [
            self.nodalParameterValues[name]["l"]
            <= self.materialParametersNodal["lz"] * self.parameterPicks[name]["z"]
            for name in names
        ]

    def parameter(self, name):
        """The parameter `name` as the pointwise response reads it: at every
        node where the material varies inside the cell, else the one of the
        cell."""
        if self.nodalParameters:
            return self.nodalParameterValues[name]["l"]
        return self.parameterValues[name][""]

    def scaled(self, factor, term):
        """`factor` times `term`, where at least one of them is a parameter as
        parameter() gives it: elementwise where that is a value per node, a
        product with a value of rank zero otherwise."""
        if self.nodalParameters:
            return yf.mul(factor, term)
        return factor * term

    def initialStrain(self):
        """The initial strain the pointwise response adds, per node where the
        material varies inside the cell."""
        if self.nodalParameters:
            return self.epsInitNodal["lc"]
        return self.epsInit["c"]

    def _recursionTensors(self):
        """The temporaries of the recursion where the material varies inside
        the cell (recursionPrologue, recursionOperand), made once for all the
        kernels that use them."""
        if not hasattr(self, "_recursion"):
            nq = self.numQuantities()

            def nodal(name, columns=None):
                return self.nodalTensor(name, columns, temporary=True)

            def modal(name, columns):
                return OptionalDimTensor(
                    name,
                    self.Q.optName(),
                    self.Q.optSize(),
                    self.Q.optPos(),
                    (self.num3DBasisFunctions(), columns),
                    alignStride=True,
                    temporary=True,
                )

            self._recursion = {
                "mean": Tensor("recursionMean", (nq,), temporary=True),
                "meanStrain": Tensor("recursionMeanStrain", (6,), temporary=True),
                "alpha": Tensor("recursionAlpha", (), temporary=True),
                "breakage": Tensor("recursionBreakage", (), temporary=True),
                "intact": Tensor("recursionIntact", (), temporary=True),
                "strain": nodal("recursionStrain", 6),
                "i1": nodal("recursionI1"),
                "i2": nodal("recursionI2"),
                "moving": nodal("recursionMoving"),
                "scale": nodal("recursionScale"),
                "ratio": nodal("recursionXi"),
                "direction": nodal("recursionDirection", 6),
                "coupling": nodal("recursionCoupling"),
                "shear": nodal("recursionShear"),
                "across": nodal("recursionAcross"),
                "granularShear": nodal("recursionGranularShear"),
                "granularVolume": nodal("recursionGranularVolume"),
                "volumetric": nodal("recursionVolumetric"),
                "isotropic": nodal("recursionIsotropic"),
                "mixed": nodal("recursionMixed"),
                "directional": nodal("recursionDirectional"),
                "drive": nodal("recursionDrive", 6),
                "trace": nodal("recursionTrace"),
                "along": nodal("recursionAlong"),
                "stress": nodal("recursionStress", 6),
                "stressModal": modal("recursionStressModal", 6),
                "operand": modal("recursionOperand", nq),
            }
        return self._recursion

    def recursionPrologue(self, state):
        """The tangent of the stress at every node, where the material varies
        inside the cell: at the mean of the state of the cell, as addTransport
        takes it, but with the material and the initial strain of the node --
        the four scalars of its groups and the direction of the strain, as
        addTransport forms them for the cell. Where the material does not vary,
        every node has the tangent of the cell."""
        if not self.nodalParameters:
            return []
        t = self._recursionTensors()
        P = self.parameter
        floor = self.floor

        def mul(a, b):
            return yf.mul(a, b)

        statements = self.nodalParameterStatements(
            ["lambda0", "mu0", "gammaR", "xi0", "aB0", "aB1", "aB2", "aB3"]
        )
        if self.curvedCells:
            # the density of the cell, which the operator of a curved cell
            # applies at the nodes itself (recursionDerivative)
            statements += [
                self.parameterValues["rhoInv"][""]
                <= self.materialParameters["z"] * self.parameterPicks["rhoInv"]["z"]
            ]
        statements += [
            t["mean"]["p"] <= self.cellMean["k"] * state["kp"],
            t["meanStrain"]["c"] <= t["mean"]["p"] * self.pickStrain["pc"],
            t["alpha"][""] <= t["mean"]["p"] * self.pickAlpha["p"],
            t["breakage"][""] <= t["mean"]["p"] * self.pickBreakage["p"],
            t["intact"][""] <= 1.0 - t["breakage"][""],
            t["strain"]["lc"]
            <= self.initialStrain() + self.nodeOnes["l"] * t["meanStrain"]["c"],
            t["i1"]["l"] <= t["strain"]["lc"] * self.trace["c"],
            t["i2"]["l"] <= mul(t["strain"]["lc"], t["strain"]["lc"]) * self.voigt["c"],
            # as for the cell: a node at rest has no direction, and there the
            # material is the undamaged one
            t["moving"]["l"]
            <= yf.cast(yf.greater(t["i2"]["l"], floor), self.workingType),
            t["scale"]["l"]
            <= yf.div(t["moving"]["l"], yf.sqrt(yf.maximum(t["i2"]["l"], floor))),
            t["ratio"]["l"] <= mul(t["scale"]["l"], t["i1"]["l"]),
            t["direction"]["lc"] <= mul(t["scale"]["l"], t["strain"]["lc"]),
            t["coupling"]["l"]
            <= mul(t["moving"]["l"], mul(P("gammaR"), t["alpha"][""])),
            t["shear"]["l"]
            <= 2.0 * P("mu0")
            - 2.0 * mul(t["coupling"]["l"], P("xi0"))
            - mul(t["coupling"]["l"], t["ratio"]["l"]),
            t["across"]["l"]
            <= P("aB1") - 3.0 * mul(P("aB3"), mul(t["ratio"]["l"], t["ratio"]["l"])),
            t["granularShear"]["l"]
            <= 2.0 * P("aB0")
            + mul(P("aB1"), t["ratio"]["l"])
            - mul(
                P("aB3"),
                mul(t["ratio"]["l"], mul(t["ratio"]["l"], t["ratio"]["l"])),
            ),
            t["granularVolume"]["l"]
            <= 2.0 * P("aB2") + 6.0 * mul(P("aB3"), t["ratio"]["l"]),
            t["volumetric"]["l"]
            <= mul(t["intact"][""], P("lambda0"))
            + mul(t["breakage"][""], t["granularVolume"]["l"]),
            t["isotropic"]["l"]
            <= mul(t["intact"][""], t["shear"]["l"])
            + mul(t["breakage"][""], t["granularShear"]["l"]),
            t["mixed"]["l"]
            <= mul(t["breakage"][""], t["across"]["l"])
            - mul(t["intact"][""], t["coupling"]["l"]),
            t["directional"]["l"]
            <= mul(t["intact"][""], mul(t["coupling"]["l"], t["ratio"]["l"]))
            - mul(t["breakage"][""], mul(t["ratio"]["l"], t["across"]["l"])),
        ]
        return statements

    def recursionOperand(self, derivative):
        """Where the material varies inside the cell, the recursion transports
        conservatively: the stress of the derivative `derivative` is formed at
        the nodes, with the tangent of each (recursionPrologue), projected, and
        handed to the operator in the columns of the strain, which carries it
        on into the velocity as it is (addTransport). The divergence of the
        stress so takes the variation of the material along, which a tangent
        of the cell applied to the gradient of the strain leaves out. Where the
        material does not vary, the projection gives back the tangent of the
        cell times the derivative, to rounding."""
        if not self.nodalParameters:
            return [], derivative
        t = self._recursionTensors()

        def mul(a, b):
            return yf.mul(a, b)

        statements = [
            # the strain of the derivative at the nodes, its shear pairs twice
            t["drive"]["le"]
            <= self.db.evalAtNodes[self.t("lk")]
            * derivative["kq"]
            * self.voigtDiagonal["eq"],
            t["trace"]["l"] <= t["drive"]["le"] * self.deltaVoigt["e"],
            t["along"]["l"]
            <= mul(t["direction"]["le"], t["drive"]["le"]) * self.voigtSum["e"],
            # the four groups of the tangent applied to it, as addTransport
            # writes them into a matrix for the cell
            t["stress"]["lc"]
            <= (
                mul(t["volumetric"]["l"], t["trace"]["l"])
                + mul(t["mixed"]["l"], t["along"]["l"])
            )
            * self.deltaVoigt["c"]
            + mul(t["isotropic"]["l"], t["drive"]["le"] * self.isotropicVoigt["ce"])
            + mul(
                mul(t["mixed"]["l"], t["trace"]["l"])
                + mul(t["directional"]["l"], t["along"]["l"]),
                t["direction"]["lc"],
            ),
            t["stressModal"]["kc"]
            <= self.db.projectNodes[self.t("kl")] * t["stress"]["lc"],
            t["operand"]["kq"]
            <= derivative["kp"] * self.keepVelocity["pq"]
            + t["stressModal"]["kc"] * self.pickStrain["qc"],
        ]
        return statements, t["operand"]

    def recursionDerivative(self, operand):
        """Where a cell may be curved, its metric varies inside it, and the
        recursion applies it at the nodes: the derivative of `operand` along
        each reference direction, read at the nodes, turned into the derivative
        along each physical direction with the rows of the inverse Jacobian
        there (curvedGradients), against the flux of that direction -- the
        velocity into the strain, the stress the operand carries in the columns
        of the strain (recursionOperand) over the density into the velocity --
        and projected back. With a metric that is the same at every node, that
        is the operator of a straight-sided cell (addTransport), to rounding."""
        if not self.curvedCells:
            return super().recursionDerivative(operand)
        t = self._curvedTensors()
        nodalFlux = Tensor(
            "curvedRecursionFlux",
            (self.numNodes(), self.numQuantities()),
            temporary=True,
        )
        statements = [
            t["reference"][r]["nq"]
            <= self.db.evalAtNodes[self.t("nk")]
            * self.db.kDivMT[r][self.t("kl")]
            * operand["lq"]
            for r in range(3)
        ]
        physical = self.curvedGradients[0]["nd"] * t["reference"][0]["nq"]
        for r in range(1, 3):
            physical = (
                physical + self.curvedGradients[r]["nd"] * t["reference"][r]["nq"]
            )
        statements += [
            t["physical"]["ndq"] <= physical,
            nodalFlux["np"]
            <= t["physical"]["ndq"] * self.strainFlux["dqp"]
            - self.rhoInv * t["physical"]["ndq"] * self.momentumFlux["dqp"],
        ]
        return statements, self.db.projectNodes[self.t("kn")] * nodalFlux["np"]

    def constitutiveStatements(self):
        """The material response at the nodes of :attr:`nodalState`.

        Everything that is a function of the state at one instant: the
        invariants, the effective moduli and the stress. Nothing marches and
        nothing is integrated, so the same block serves a timestep node and a
        single evaluation of the state.

        Expects `alphaNodal` and `breakageNodal` to hold the internal
        variables of the instant.
        """
        eps, i1, i2 = self.eps, self.i1, self.i2
        rootI2, xi, intact = self.rootI2, self.xi, self.intact
        alpha, breakage = self.alphaNodal, self.breakageNodal
        trace, floor = self.trace, self.floor
        P, S = self.parameter, self.scaled
        mu0, lambda0, gammaR, xi0 = P("mu0"), P("lambda0"), P("gammaR"), P("xi0")
        aB = [P(f"aB{i}") for i in range(4)]

        statements = []
        statements += [
            eps["lc"]
            <= yf.add(self.nodalState["lc"].subslice("c", 0, 6), self.initialStrain()),
            i1["l"] <= eps["lc"] * trace["c"],
            i2["l"] <= yf.mul(eps["lc"], eps["lc"]) * self.voigt["c"],
            rootI2["l"] <= yf.sqrt(yf.maximum(i2["l"], floor)),
            xi["l"]
            <= yf.where(
                yf.greater(i2["l"], floor),
                yf.div(i1["l"], rootI2["l"]),
                0.0,
            ),
            intact["l"] <= 1.0 - breakage["l"],
        ]

        # Stress: a convex blend of the solid and the granular branch. The
        # solid shear modulus degrades with alpha through gammaR; the granular
        # branch is the gradient of the potential
        #
        #     F = P(xi) I2,   P(xi) = aB0 + aB1 xi + aB2 xi^2 + aB3 xi^3,
        #
        # which is P'(xi) sqrt(I2) on the trace and 2 P(xi) - xi P'(xi) on the
        # strain. Written out with xi sqrt(I2) = I1, that is
        #
        #     (aB1 sqrt(I2) + 2 aB2 I1 + 3 aB3 xi I1) delta
        #       + (2 aB0 + aB1 xi - aB3 xi^3) eps,
        #
        # so the factors of aB0 and aB3 are the ones the differentiation puts
        # there and not the ones the polynomial carries.
        twoMuEff, sigma = self.twoMuEff, self.sigmaNodal
        statements += [
            twoMuEff["l"]
            <= 2.0 * mu0
            - 2.0 * S(S(gammaR, xi0), alpha["l"])
            - S(gammaR, yf.mul(alpha["l"], xi["l"])),
            sigma["lc"] <= yf.mul(twoMuEff["l"], eps["lc"]),
            sigma["lc"]
            <= sigma["lc"]
            + (S(lambda0, i1["l"]) - S(gammaR, yf.mul(alpha["l"], rootI2["l"])))
            * trace["c"],
            sigma["lc"]
            <= yf.mul(intact["l"], sigma["lc"])
            + yf.mul(
                breakage["l"],
                yf.mul(
                    2.0 * aB[0]
                    + S(aB[1], xi["l"])
                    - S(aB[3], yf.mul(xi["l"], yf.mul(xi["l"], xi["l"]))),
                    eps["lc"],
                ),
            ),
            sigma["lc"]
            <= sigma["lc"]
            + yf.mul(
                breakage["l"],
                2.0 * S(aB[2], i1["l"])
                + 3.0 * S(aB[3], yf.mul(xi["l"], i1["l"]))
                + S(aB[1], rootI2["l"]),
            )
            * trace["c"],
        ]
        statements += self.heldBackgroundStatements()

        # The isotropic pair of the tangent of the blended stress, which is what
        # the bounds a face scales its dissipation with are formed from. Both
        # branches are positively homogeneous of degree one in the strain, so
        # differentiating F = P(xi) I2 once more than the stress does gives the
        # granular pair as
        #
        #   2 mu = 2 P - xi P' = 2 aB0 + aB1 xi - aB3 xi^3,
        #   lambda = P''       = 2 aB2 + 6 aB3 xi,
        #
        # and the blend is the same convex one the stress is under. The two
        # coincide with the solid pair at a breakage of zero, which is the only
        # place the solid pair on its own was ever right.
        statements += [
            self.twoMuBlend["l"]
            <= yf.mul(intact["l"], twoMuEff["l"])
            + yf.mul(
                breakage["l"],
                2.0 * aB[0]
                + S(aB[1], xi["l"])
                - S(aB[3], yf.mul(xi["l"], yf.mul(xi["l"], xi["l"]))),
            ),
            self.lambdaBlend["l"]
            <= S(lambda0, intact["l"])
            + yf.mul(breakage["l"], 2.0 * aB[2] + 6.0 * S(aB[3], xi["l"])),
        ]

        return statements

    def heldBackgroundStatements(self):
        """Where the boundaries hold the background stress of the initial
        strain (backgroundHeld), the stress a cell transports is its
        perturbation of the stress the undamaged material has under that
        strain, lambda0 tr(eps0) delta + 2 mu0 eps0
        (DamageMaterial::backgroundStress): a free surface then frees the
        perturbation and leaves the background, and a fault takes it as its
        initial stress. Formed with the products and in the order the stress
        above forms the same two terms, so that a cell at rest in it, undamaged,
        transports a stress of zero and not one of rounding. The factor is zero
        elsewhere, and the stress is what it was."""
        P, S = self.parameter, self.scaled
        sigma, background = self.sigmaNodal, self.heldBackground
        strain, trace0 = self.heldStrain, self.heldTrace
        if self.nodalParameters:
            initial = self.epsInitNodal["lc"]
        else:
            initial = self.nodeOnes["l"] * self.epsInit["c"]
        return [
            strain["lc"] <= initial,
            trace0["l"] <= strain["lc"] * self.trace["c"],
            background["lc"]
            <= 2.0 * S(P("mu0"), strain["lc"])
            + S(P("lambda0"), trace0["l"]) * self.trace["c"],
            sigma["lc"] <= sigma["lc"] - S(P("backgroundHeld"), background["lc"]),
        ]

    def waveSpeedStatements(self):
        """The squares of the wave speeds of each family at this instant: a
        bound on the fastest wave the tangent carries for the compressional
        one, the isotropic shear speed for the other. The squares, because
        that is what the moduli are affine in; the root is taken once per
        face, by whoever reads a bound.

        Two of them, because a dissipation that scales every mode with the
        faster of the two spends the difference on the slower -- and a rupture
        is made of the slower ones. Both are speeds rather than impedances:
        each is formed with the density of the cell it belongs to, so a face
        may take the larger of what its two sides hand it without either
        needing the other's material.
        """
        # The tangent has four groups (see addTransport), and the last two --
        # the mixed one with the weight X and the directional one, which is
        # minus xi times it -- are what makes it anisotropic. In a direction e
        # that is an eigenvector of the strain direction n, with a = e.n.e,
        # the acoustic tensor has
        #
        #   rho c^2 = lambda + 2 mu + X (2 a - xi a^2),
        #
        # and its other two eigenvalues are mu. A unit n with the ratio xi
        # holds a within [(xi - r) / 3, (xi + r) / 3], r = sqrt(2 (3 - xi^2)),
        # and over the strain directions of that ratio the largest eigenvalue
        # is largest at such an e. So the largest of the quadratic in a over
        # that interval -- at its ends or at its vertex 1 / xi, clamped into
        # it -- is a bound on the fastest wave, for every direction a face can
        # have. The isotropic pair alone would be below that wherever the
        # damage or the granular branch is directional; X is zero for an
        # undamaged solid, and there the bound is the isotropic pair.
        P, S = self.parameter, self.scaled
        aB = [P(f"aB{i}") for i in range(4)]
        mixed = yf.mul(
            self.breakageNodal["l"],
            aB[1] - 3.0 * S(aB[3], yf.mul(self.xi["l"], self.xi["l"])),
        ) - S(P("gammaR"), yf.mul(self.intact["l"], self.alphaNodal["l"]))
        root = yf.sqrt(
            yf.maximum(2.0 * (3.0 - yf.mul(self.xi["l"], self.xi["l"])), 0.0)
        )
        lower = (1.0 / 3.0) * (self.xi["l"] - root)
        upper = (1.0 / 3.0) * (self.xi["l"] + root)
        # 1 / xi without a division by zero: a ratio this small has its vertex
        # far outside the interval, and the clamp puts it on an end either way
        vertex = yf.minimum(
            yf.maximum(
                yf.div(
                    self.xi["l"],
                    yf.maximum(yf.mul(self.xi["l"], self.xi["l"]), self.floor),
                ),
                lower,
            ),
            upper,
        )

        def directional(a):
            return yf.mul(mixed, 2.0 * a - yf.mul(self.xi["l"], yf.mul(a, a)))

        excess = yf.maximum(
            yf.maximum(directional(lower), directional(upper)), directional(vertex)
        )

        # Floored, because a face takes a root of these. The effective shear
        # modulus is affine in the damage and falls through zero at the point
        # where the solid branch stops describing anything -- and the shear
        # square reaches it first, at twice the damage the compressional one
        # needs. Past it a root is a NaN, and a NaN in a bound is a NaN in
        # every flux that face carries.
        #
        # Zero is not a repair: a mode with no bound is a mode with no
        # dissipation, which is the wrong side to err on. It is what keeps a
        # cell that has left the model from taking the run with it, and the
        # state that got there is the thing to look at.
        pSquared = yf.maximum(
            yf.maximum(
                S(P("rhoInv"), self.lambdaBlend["l"] + self.twoMuBlend["l"] + excess),
                0.5 * S(P("rhoInv"), self.twoMuBlend["l"]),
            ),
            0.0,
        )
        sSquared = yf.maximum(0.5 * S(P("rhoInv"), self.twoMuBlend["l"]), 0.0)
        return [
            self.nodeWave["u"] <= yf.mul(yf.max(pSquared, "l"), self.unitColumn["u"]),
            self.nodeShear["u"] <= yf.mul(yf.max(sSquared, "l"), self.unitColumn["u"]),
        ]

    def nodalColumnsAfterFirst(self):
        """The six strains, which the material response is formed from. The
        damage and the breakage march at the points from the values the first
        node takes, and the velocities enter neither the response nor the
        sources."""
        return (0, 6)

    def stepStatements(self, node, weight, width, atPoints):
        """The material response at one time node, and what it contributes.

        ``weight`` is the quadrature weight of the node and ``width`` the
        width of the whole step; how far the internal variables have travelled
        by this node follows from the time nodes alone and arrives as
        literals. ``atPoints`` says whether every node stops growing at its own
        bound (StepKernels).
        """
        first = node == 0
        i2 = self.i2
        xi, intact = self.xi, self.intact
        alpha, breakage = self.alphaNodal, self.breakageNodal
        floor = self.floor
        P, S = self.parameter, self.scaled
        mu0, lambda0, gammaR, xi0 = P("mu0"), P("lambda0"), P("gammaR"), P("xi0")
        sigma = self.sigmaNodal
        ratio = "l" if self.nodalParameters else ""

        statements = []

        if first:
            statements += self.pointwiseParameterStatements()
            statements += [
                self.gammaRatio[ratio] <= yf.div(gammaR, mu0),
                self.lambdaRatio[ratio] <= yf.div(lambda0, mu0),
            ]

        # The internal variables enter the step from the state and then march;
        # everything else is rebuilt at every node. Where every node stops on its
        # own, what it has beyond the polynomials of the state comes on top.
        if first and not atPoints:
            statements += [
                alpha["l"] <= self.nodalState["lp"] * self.pickAlpha["p"],
                breakage["l"] <= self.nodalState["lp"] * self.pickBreakage["p"],
            ]
        elif first:
            for value, start, pick, column in zip(
                (alpha, breakage),
                self.internalStart,
                (self.pickAlpha, self.pickBreakage),
                self.pickColumn,
            ):
                statements += [
                    start["l"] <= self.nodalState["lp"] * pick["p"],
                    value["l"]
                    <= start["l"] + self.internalDeviation["ln"] * column["n"],
                ]
        else:
            # The distance from the node before this one, which is the
            # difference of two rows of the rule. Written as a step from the
            # node before rather than as a reach from the start of the step:
            # an addition onto the variable that travels is one accumulation
            # into the place it lives, where a sum that begins somewhere else
            # would accumulate into that somewhere else instead.
            travel = self.timeMarch()
            step = travel[node] - travel[node - 1]
            for q in range(node):
                if step[q] == 0.0:
                    continue
                scale = float(step[q]) * width
                statements += [
                    alpha["l"] <= alpha["l"] + scale * self.sourceAlpha[q]["l"],
                    breakage["l"]
                    <= breakage["l"] + scale * self.sourceBreakage[q]["l"],
                ]

        statements += self.constitutiveStatements()

        # The cell as a whole: the largest damage and breakage in it, which the
        # source guard asks for unless every node stops on its own, and the
        # square of its fastest wave at this node. The square, because that is
        # what the moduli are affine in; the root is taken once per face, by
        # whoever reads the integral.
        if not atPoints:
            statements += [
                self.maxAlpha["u"]
                <= yf.mul(yf.max(alpha["l"], "l"), self.unitColumn["u"]),
                self.maxBreakage["u"]
                <= yf.mul(yf.max(breakage["l"], "l"), self.unitColumn["u"]),
            ]
        statements += self.waveSpeedStatements()
        statements += [
            (
                accumulator["u"] <= node["u"]
                if first
                else accumulator["u"] <= yf.maximum(accumulator["u"], node["u"])
            )
            for accumulator, node in (
                (self.waveIntegral, self.nodeWave),
                (self.shearIntegral, self.nodeShear),
            )
        ]

        # The critical damage at which breakage sets in: the smaller root of a
        # quadratic in alpha, capped against the modulus ratio and against one.
        #
        # The quadratic is written in moduli relative to mu0, which divides all
        # three coefficients by mu0 squared and leaves the root where it is. In
        # the moduli themselves the coefficients would be some 1e22 and the
        # discriminant some 1e44, past what single precision holds, and the
        # root would not be finite there. Relative to mu0 the coefficients are
        # of order one in either precision.
        g, lam = self.gammaRatio[ratio], self.lambdaRatio[ratio]
        gg = S(g, g)
        quadA = (
            3.0 * S(gg, yf.mul(xi["l"], xi["l"]))
            - 3.0 * gg
            + 6.0 * S(S(gg, xi0), xi["l"])
            + 4.0 * S(gg, S(xi0, xi0))
        )
        quadB = (
            -S(S(8.0 + 6.0 * lam, g), xi0)
            - S(S(g, lam), yf.mul(xi["l"], yf.mul(xi["l"], xi["l"])))
            - 6.0 * S(g, xi["l"])
        )
        quadC = 4.0 + 6.0 * lam
        fromRoot = yf.div(
            -quadB
            - yf.sqrt(yf.maximum(yf.mul(quadB, quadB) - 4.0 * S(quadA, quadC), floor)),
            2.0 * quadA,
        )
        fromModuli = yf.div(2.0, S(g, xi["l"] + 2.0 * xi0))

        critical = self.critical
        statements += [
            critical["l"]
            <= yf.minimum(
                yf.minimum(
                    yf.where(yf.greater(fromRoot, floor), fromRoot, 1.0),
                    yf.where(yf.greater(fromModuli, floor), fromModuli, 1.0),
                ),
                1.0,
            ),
        ]

        # Damage and breakage grow with the strain energy above the onset
        # threshold, until either variable saturates in the cell; below it the
        # damage heals at its own rate, until a point has none left.
        #
        # Saturation of the damage is the critical damage and not one. One is
        # where the variable runs out of room; the critical damage is where the
        # model says the solid branch stops describing anything and the breakage
        # takes over, and it is the smaller of the two -- the three-way minimum
        # above caps against one itself. A guard at one would let the damage
        # pass the point where the tangent of its own stress is no longer
        # positive, and there the medium carries no waves: a uniform state grows
        # roundoff instead of staying put, at a rate that does not care what the
        # timestep is, because what it has left is well-posedness and not
        # accuracy. Where the critical damage is one -- every scenario with a
        # mild gammaR -- the two guards are the same, to the digit.
        #
        # It is the model's own bound rather than a bound on hyperbolicity: the
        # minimum caps against the damage at which the effective shear modulus
        # vanishes, which is a loss of ellipticity, but the compressional family
        # can reach zero earlier for a strain direction the cap does not look
        # at. A fourth term in the minimum would be where that goes.
        #
        # What reaches it is the largest damage at the nodes of the cell. The
        # mean of the cell comes too late: next to a fault, or at the front of a
        # wave, the damage varies inside a cell, and its largest value is past
        # the bound long before its mean is -- a run in which that happens grows
        # from that point until it overflows, the earlier the finer the mesh.
        # The damage of the point itself is too late as well where polynomials
        # are all that a cell carries: what grows at one node of it moves the
        # damage of the others along, those that have reached the bound included.
        # Where every node stops on its own (atPoints), the polynomials are
        # limited therefore, see internalUpdateStatements.
        #
        # The bound may be a fixed one instead (boundFixed, fixedBound). With
        # one, the rule of Niu et al., the damage passes the critical damage,
        # and the breakage that grows out of it past there is what keeps the
        # blend of the two branches carrying waves. With the smallest critical
        # damage of all strain directions, no strain that turns later leaves a
        # damage past the critical one. The parameter is zero or one and blends
        # the two bounds, so the kernel has no branch.
        fixed = self.parameterValues["boundFixed"][""]
        statements += [
            self.damageCap["l"]
            <= critical["l"] + fixed * (P("fixedBound") - critical["l"]),
        ]
        drive, growing = self.drive, self.growing

        # What is held against the bound: the largest value of the cell, or the
        # one of the node itself where every node stops on its own.
        if atPoints:
            reachedAlpha, reachedBreakage = alpha["l"], breakage["l"]
        else:
            reachedAlpha = yf.sum(self.maxAlpha["u"], "u")
            reachedBreakage = yf.sum(self.maxBreakage["u"], "u")

        damageGrowth = S(P("damageRate"), drive["l"])
        breakageGrowth = S(
            P("breakageRate"),
            yf.mul(
                yf.div(
                    1.0,
                    1.0 + yf.exp(yf.div(critical["l"] - alpha["l"], P("betaAlpha"))),
                ),
                drive["l"],
            ),
        )
        statements += [
            drive["l"]
            <= S(gammaR, yf.mul(intact["l"], yf.mul(i2["l"], xi["l"] + xi0))),
            growing["l"]
            <= yf.logical_and(
                yf.greater(xi["l"] + xi0, floor),
                yf.logical_and(
                    yf.less(reachedAlpha, self.damageCap["l"]),
                    yf.less(reachedBreakage, 1.0),
                ),
            ),
        ]
        if atPoints:
            # A node takes no more in the step than it has room for: its growth
            # is the smaller of the one the law gives and the one that would
            # close the gap to the bound within the step, for the damage and the
            # breakage alike, as either stops both. So no node passes its bound,
            # and how close it comes does not hang on the timestep.
            def room(bound, value, growth):
                return yf.div(bound - value["l"], yf.maximum(width * growth, floor))

            unlimited, share = self.breakageDrive, self.growthShare
            statements += [
                unlimited["l"] <= breakageGrowth,
                share["l"]
                <= yf.maximum(
                    yf.minimum(
                        yf.minimum(
                            room(self.damageCap["l"], alpha, damageGrowth),
                            room(1.0, breakage, unlimited["l"]),
                        ),
                        1.0,
                    ),
                    0.0,
                ),
            ]
            damageGrowth = yf.mul(share["l"], damageGrowth)
            breakageGrowth = yf.mul(share["l"], unlimited["l"])
        statements += [
            # Healing is the side of the onset where the drive is negative, and
            # nothing else that is not growth. A saturated cell under a load
            # above the onset has a positive drive and stops: the drive is
            # clamped at zero from above, so the healing rate never acts on it
            # as a second rate of growth. And a point heals only the damage it
            # has: a damage below zero is outside what the model describes.
            self.sourceAlpha[node]["l"]
            <= yf.where(
                growing["l"],
                damageGrowth,
                yf.where(
                    yf.greater(alpha["l"], 0.0),
                    S(P("healingRate"), yf.minimum(drive["l"], 0.0)),
                    0.0,
                ),
            ),
            # Selected rather than multiplied by. `growing` is a truth value,
            # and a truth value that is also a factor is a tensor with two
            # datatypes: the host path promotes it and the device path derives
            # one type per occurrence, so the two occurrences disagree and the
            # generator refuses the kernel. Every reader of it is a condition.
            self.sourceBreakage[node]["l"]
            <= yf.where(
                growing["l"],
                breakageGrowth,
                0.0,
            ),
        ]

        # What leaves the node: the stress and the source under the quadrature
        # weight, and the two internal variables marched to the next node.
        accSigma = self.sigmaIntegral
        projection = self.timeProjection()
        statements += [
            (
                accSigma["lc"] <= weight * sigma["lc"]
                if first
                else accSigma["lc"] <= accSigma["lc"] + weight * sigma["lc"]
            )
        ]
        for accumulator, source in (
            (self.alphaIntegral, self.sourceAlpha[node]),
            (self.breakageIntegral, self.sourceBreakage[node]),
            (self.alphaValueIntegral, alpha),
            (self.breakageValueIntegral, breakage),
        ):
            statements += [
                (
                    accumulator["ln"] <= weight * source["l"] * self.unitColumn["n"]
                    if first
                    else accumulator["ln"]
                    <= accumulator["ln"] + weight * source["l"] * self.unitColumn["n"]
                )
            ]
        # The expansion of what the cell carries beyond its state, one
        # weighted sum per coefficient. The weights are the projection onto
        # the Legendre basis and constant, so they arrive as literals.
        modal = self.db.projectNodes[self.t("kl")]
        statements += [
            self.sigmaModal["kc"] <= modal * sigma["lc"],
            # The two internal variables ride along, because the moduli a wave
            # sees at a face follow them and a face cannot see the state.
            self.alphaModal["k"] <= modal * alpha["l"],
            self.breakageModal["k"] <= modal * breakage["l"],
        ]

        # Relative to the carried block, which begins where the columns shared
        # with the state end.
        base = self.transportStateExtent()

        def carried(name):
            start, stop = self.transportGroupSlice(name)
            return (start - base, stop - base)

        stress = carried("sigma")
        internalColumns = (
            (carried("alpha"), self.alphaModal),
            (carried("breakage"), self.breakageModal),
        )
        for i in range(self.order):
            # a numpy scalar is not a Python float, and yateto takes the latter
            weightOf = float(projection[i, node])
            if weightOf == 0.0:
                # A node this coefficient does not weigh contributes nothing to
                # it, and the way to say so is to leave the statement out. A
                # term scaled by zero is one the generator is entitled to drop,
                # and a dropped statement that was going to write leaves its
                # target partly unwritten -- which the generator then refuses,
                # having been told to write a region it no longer covers.
                continue
            # Whichever node this coefficient is first weighed at opens it; the
            # ones after add to it. Not the first node as such, because that
            # one may be a node the coefficient does not weigh.
            opens = not any(projection[i, q] != 0.0 for q in range(node))
            target = self.transportDer[i]
            statements += [
                (
                    target["kc"].subslice("c", *stress)
                    <= weightOf * self.sigmaModal["kc"]
                    if opens
                    else target["kc"].subslice("c", *stress)
                    <= target["kc"].subslice("c", *stress)
                    + weightOf * self.sigmaModal["kc"]
                )
            ]
            for columns, value in internalColumns:
                statements += [
                    (
                        target["kc"].subslice("c", *columns)
                        <= weightOf * value["k"] * self.unitColumn["c"]
                        if opens
                        else target["kc"].subslice("c", *columns)
                        <= target["kc"].subslice("c", *columns)
                        + weightOf * value["k"] * self.unitColumn["c"]
                    )
                ]

        return statements

    def finishStatements(self, atPoints):
        """What the step leaves behind, projected back to modal form once."""
        stress = self.transportGroupSlice("sigma")
        shared = self.transportStateExtent()
        bounds = (
            (self.transportGroupSlice("waveIntegral"), self.waveIntegral),
            (self.transportGroupSlice("shearIntegral"), self.shearIntegral),
        )
        projection = self.db.projectNodes[self.t("kl")]
        if atPoints:
            sources = self.internalUpdateStatements()
        else:
            # The two columns meet on the way out, where the target is a real
            # buffer and a subslice of it is a place rather than a binding.
            sources = [
                self.sourceI["kn"].subslice("n", 0, 1)
                <= projection * self.alphaIntegral["ln"],
                self.sourceI["kn"].subslice("n", 1, 2)
                <= projection * self.breakageIntegral["ln"],
            ]
        return (
            [
                self.I["kc"].subslice("c", *stress)
                <= projection * self.sigmaIntegral["lc"],
                self.I["kc"].subslice("c", *self.transportGroupSlice("alpha"))
                <= projection * self.alphaValueIntegral["lc"],
                self.I["kc"].subslice("c", *self.transportGroupSlice("breakage"))
                <= projection * self.breakageValueIntegral["lc"],
            ]
            + sources
            + [
                # A cell value in a modal column is a constant function and
                # nothing else.
                self.I["kc"].subslice("c", *columns)
                <= self.constantMode["k"] * value["c"]
                for columns, value in bounds
            ]
            + [
                # The bound is one number for the whole step, not a function of
                # time within it: a maximum does not restrict to a subinterval the
                # way an integral does. So it stands in the first member of the
                # carried expansion. The rest have no column for one --
                # their layout says so, rather than a statement writing a zero
                # into it -- so a neighbour reconstructing a subinterval reads
                # the step's bound, which overestimates, which is the side
                # Rusanov may err on.
                self.transportDer[0]["kc"].subslice(
                    "c", columns[0] - shared, columns[1] - shared
                )
                <= self.constantMode["k"] * value["c"]
                for columns, value in bounds
            ]
        )

    def internalUpdateStatements(self):
        """What the damage and the breakage of the cell gain in the step where
        every node grows up to its own bound (sourceI, which the corrector adds
        to the state).

        The field has stopped at some of the nodes then and grows at others,
        which no polynomial follows: the projection of the integrals of the
        sources at the nodes swings past the bound on one side and below zero on
        the other. So the polynomial p that comes out of the step is limited,
        compressed towards its mean m over the cell where its largest value t at
        the nodes is past the largest bound u in the cell,

            p + (t - u) / (t - m) (m - p),

        and likewise where its smallest value is below zero. That keeps the
        mean, and ends at u. No value it had at a node at the beginning of the
        step counts as past a bound: the bound of the damage follows the strain,
        and damage does not heal because the bound falls.

        The nodes the limiter lowers grow again in the next step, and what it
        adds to the others stays there. In a cell that is driven at some of its
        nodes only, the damage so spreads over the whole cell. Therefore every
        node may keep its own damage as well (pointsKept, one or zero): what the
        polynomial does not hold of it goes into internalDeviation (by
        deviationI, which the corrector adds to it). The next step adds it to
        the polynomial again, so that the damage of a node is the integral of
        its own source, to rounding; and it projects it anew with what the step
        adds, so that the polynomial is always the limited projection of the
        damage at the nodes. Without it, internalDeviation is zero after the
        step, whatever it was."""
        projection = self.db.projectNodes[self.t("kl")]
        evaluation = self.db.evalAtNodes[self.t("lk")]
        bounds = (yf.max(self.damageCap["l"], "l"), 1.0)
        kept = self.parameterValues["pointsKept"][""]

        def share(excess, reach):
            """How far a value goes to the mean to lose `excess`, of the
            distance `reach` between the two; zero without an excess."""
            return yf.where(
                yf.greater(excess, 0.0),
                yf.minimum(yf.div(excess, yf.maximum(reach, self.floor)), 1.0),
                0.0,
            )

        statements = []
        for i, (integral, pick) in enumerate(
            (
                (self.alphaIntegral, self.pickAlpha),
                (self.breakageIntegral, self.pickBreakage),
            )
        ):
            start, growth = self.internalStart[i], self.internalGrowth[i]
            nodal, reached = self.internalGrowthNodal[i], self.internalReached[i]
            top, bottom = self.internalTop[i], self.internalBottom[i]
            upper, lower = self.internalUpper[i], self.internalLower[i]
            mean, limit = self.internalMean[i], self.internalLimit[i]
            one = self.unitColumn
            before = self.dQs[0]["kp"] * pick["p"] * one["n"]
            beyond = self.internalDeviation["lm"] * self.pickColumn[i]["m"] * one["n"]
            towardsMean = yf.sum(limit["u"], "u")
            statements += [
                growth["kn"] <= projection * (integral["ln"] + beyond),
                nodal["ln"] <= evaluation * growth["kn"],
                reached["l"] <= start["l"] + nodal["ln"] * one["n"],
                top["u"] <= yf.mul(yf.max(reached["l"], "l"), one["u"]),
                bottom["u"] <= yf.mul(yf.min(reached["l"], "l"), one["u"]),
                upper["u"]
                <= yf.mul(yf.maximum(bounds[i], yf.max(start["l"], "l")), one["u"]),
                lower["u"]
                <= yf.mul(yf.minimum(0.0, yf.min(start["l"], "l")), one["u"]),
                mean["u"]
                <= self.cellMean["k"] * self.dQs[0]["kp"] * pick["p"] * one["u"]
                + self.cellMean["k"] * growth["ku"],
                limit["u"]
                <= yf.maximum(
                    share(top["u"] - upper["u"], top["u"] - mean["u"]),
                    share(lower["u"] - bottom["u"], mean["u"] - bottom["u"]),
                ),
                self.deviationI["ln"].subslice("n", i, i + 1)
                <= kept
                * (
                    integral["ln"]
                    - nodal["ln"]
                    - towardsMean
                    * (self.nodeOnes["l"] * mean["n"] - reached["l"] * one["n"])
                )
                - (1.0 - kept) * beyond,
                # The two columns meet on the way out, where the target is a real
                # buffer and a subslice of it is a place rather than a binding.
                self.sourceI["kn"].subslice("n", i, i + 1)
                <= growth["kn"]
                + towardsMean
                * (self.constantMode["k"] * mean["n"] - before - growth["kn"]),
            ]
        return statements

    def addTransport(self, generator, targets):
        """The operator the derivative recursion transports by, per step.

        The moduli of this material follow the state, so what the recursion
        carries is a linearisation about where the cell currently is. It is
        taken at the cell mean, which is one modal coefficient away, and it is
        the tangent of the stress rather than its ratio to the strain -- a
        wave travels at the former.

        With n the mean strain normalised in the Frobenius norm, xi = tr(n)
        and g = gammaR alpha, the tangent of the solid branch is

          C = lambda0 d(x)d + (2 mu0 - 2 g xi0 - g xi) Isym
                - g (d(x)n + n(x)d) + g xi n(x)n,

        which is not isotropic: the last two groups have no pair of Lame
        parameters behind them.

        The stress is a convex blend of that branch and a granular one, so the
        tangent is the same blend of the two tangents. The granular branch is
        the gradient of F = P(xi) I2, and differentiating it once more than the
        stress does gives

          C_gr = (2P - xi P') Isym + P'' d(x)d
                   + (P' - xi P'') (d(x)n + n(x)d) - xi (P' - xi P'') n(x)n,

        which has the same four groups -- so the blend costs four scalars and
        not a second matrix. With aB1 = aB3 = 0 it reduces to 2 aB0 Isym +
        2 aB2 d(x)d, an isotropic pair, and the granular case of the plane wave
        is the statement that those two are Hooke's law.

        The solid branch alone would be wrong wherever the breakage is not
        zero: the recursion would transport at speeds the medium does not have,
        which a uniform state at breakage one shows as a growth of roundoff
        rather than as an error.

        Written in Voigt it is a plain 6 by 6, and the directional operator is
        that matrix placed in the rows where a stress feeds a velocity, plus the
        geometry where a velocity feeds a strain. The Jacobian of the cell
        weighs the three reference directions.
        """
        nq = self.numQuantities()
        mean = Tensor("meanState", (nq,), temporary=True)
        meanStrain = Tensor("meanStrain", (6,), temporary=True)
        meanAlpha = Tensor("meanAlpha", (), temporary=True)
        meanBreakage = Tensor("meanBreakageTangent", (), temporary=True)
        intactMean = Tensor("intactMean", (), temporary=True)
        across = Tensor("granularAcross", (), temporary=True)
        granularShear = Tensor("granularShear", (), temporary=True)
        granularVolume = Tensor("granularVolume", (), temporary=True)
        volumetric = Tensor("tangentVolumetric", (), temporary=True)
        isotropicPart = Tensor("tangentIsotropic", (), temporary=True)
        mixed = Tensor("tangentMixed", (), temporary=True)
        directional = Tensor("tangentDirectional", (), temporary=True)
        direction = Tensor("strainDirection", (6,), temporary=True)
        tangent = Tensor("tangent", (6, 6), temporary=True)
        invariantI1 = Tensor("meanI1", (), temporary=True)
        invariantI2 = Tensor("meanI2", (), temporary=True)
        ratio = Tensor("meanXi", (), temporary=True)
        moving = Tensor("meanMoving", (), temporary=True)
        coupling = Tensor("meanCoupling", (), temporary=True)
        shear = Tensor("meanShear", (), temporary=True)
        place = [Tensor(f"momentumRows{r}", (6, 3), temporary=True) for r in range(3)]
        # The chain below is spelled out one product at a time, into tensors
        # declared here. Left as one product of five, the generator orders the
        # contraction by cost, and in single precision it picks an order whose
        # intermediate it lays out again afterwards -- after it has decided
        # from the old layout which operand to transpose. The GEMM that results
        # then refuses to be generated. Declared tensors keep their layout.
        #
        # A declared tensor is dense unless it is told otherwise, and the
        # product of two dense ones would reach columns the operator does not
        # store. Their patterns are the columns the two lifts reach.
        strainColumns = np.tile(np.any(voigtLift(nq) != 0, axis=0), (6, 1))
        velocityColumns = np.tile(np.any(velocityLift(nq) != 0, axis=0), (6, 1))
        stressDrive = Tensor("stressDrive", (6, nq), spp=strainColumns, temporary=True)
        velocityPlace = [
            Tensor(f"velocityPlace{r}", (6, nq), spp=velocityColumns, temporary=True)
            for r in range(3)
        ]

        delta, isotropic = self.deltaVoigt, self.isotropicVoigt
        floor = self.floor

        statements = self.parameterStatements()
        if self.nodalParameters:
            # Where the material varies inside the cell, the recursion applies
            # the tangent at the nodes, with the material there
            # (recursionOperand), and hands the operator the stress that makes
            # in the columns of the strain: from there, the operator moves it
            # on into the velocity as it is.
            statements += [stressDrive["cq"] <= self.pickStrain["qc"]]
        else:
            statements += [
                mean["p"] <= self.cellMean["k"] * self.Q["kp"],
                meanStrain["c"]
                <= mean["p"] * self.pickStrain["pc"] + self.epsInit["c"],
                meanAlpha[""] <= mean["p"] * self.pickAlpha["p"],
                meanBreakage[""] <= mean["p"] * self.pickBreakage["p"],
                invariantI1[""] <= meanStrain["c"] * self.trace["c"],
                invariantI2[""]
                <= yf.mul(meanStrain["c"], meanStrain["c"]) * self.voigt["c"],
                # The direction of the strain, which is all the tangent asks of it.
                # A cell at rest has no direction to give, and there the material
                # is the undamaged one whatever the damage says.
                #
                # Written as a factor of one or zero rather than as a choice. A
                # choice between two cell values is two guarded regions on the
                # device, and there is nothing here for them to save: both
                # branches are one multiplication. The denominator is floored so
                # that what a resting cell discards is finite -- a zero factor on
                # an infinite value is not zero.
                moving[""]
                <= yf.cast(yf.greater(invariantI2[""], floor), self.workingType),
                ratio[""]
                <= yf.mul(
                    moving[""],
                    invariantI1[""] / yf.sqrt(yf.maximum(invariantI2[""], floor)),
                ),
                direction["c"]
                <= yf.mul(
                    moving[""],
                    meanStrain["c"] / yf.sqrt(yf.maximum(invariantI2[""], floor)),
                ),
                coupling[""] <= yf.mul(moving[""], self.gammaR * meanAlpha[""]),
                # What the solid branch puts on each of the four groups.
                shear[""]
                <= 2.0 * self.mu0
                - 2.0 * yf.mul(coupling[""], self.xi0)
                - yf.mul(coupling[""], ratio[""]),
                # And the granular one. `across` is P' - xi P'' = aB1 - 3 aB3 xi^2,
                # which is what both the mixed group and the directional one are
                # built from; with aB1 = aB3 = 0 it is zero and the branch is the
                # isotropic pair alone.
                across[""]
                <= self.aB[1] - 3.0 * self.aB[3] * yf.mul(ratio[""], ratio[""]),
                granularShear[""]
                <= 2.0 * self.aB[0]
                + self.aB[1] * ratio[""]
                - self.aB[3] * yf.mul(ratio[""], yf.mul(ratio[""], ratio[""])),
                granularVolume[""] <= 2.0 * self.aB[2] + 6.0 * self.aB[3] * ratio[""],
                # The blend, one scalar per group.
                intactMean[""] <= 1.0 - meanBreakage[""],
                volumetric[""]
                <= yf.mul(intactMean[""], self.lambda0)
                + yf.mul(meanBreakage[""], granularVolume[""]),
                isotropicPart[""]
                <= yf.mul(intactMean[""], shear[""])
                + yf.mul(meanBreakage[""], granularShear[""]),
                mixed[""]
                <= -yf.mul(intactMean[""], coupling[""])
                + yf.mul(meanBreakage[""], across[""]),
                directional[""]
                <= yf.mul(intactMean[""], yf.mul(coupling[""], ratio[""]))
                - yf.mul(meanBreakage[""], yf.mul(ratio[""], across[""])),
                tangent["cd"]
                <= yf.mul(volumetric[""], delta["c"] * delta["d"])
                + yf.mul(isotropicPart[""], isotropic["cd"])
                + yf.mul(mixed[""], delta["c"] * direction["d"])
                + yf.mul(mixed[""], direction["c"] * delta["d"])
                + yf.mul(directional[""], direction["c"] * direction["d"]),
            ]
            # What a unit of each quantity drives in the momentum equations: the
            # tangent, from the strain columns. The Voigt pair of a shear row
            # counts twice in the contraction the recursion performs, so the
            # weight rides along; it does not depend on the direction, so it is
            # formed once.
            statements += [
                stressDrive["cq"] <= tangent["ce"] * self.voigtDiagonal["eq"]
            ]
        for r in range(3):
            statements += [
                place[r]["ci"] <= self.db.star[r]["d"] * self.momentumPlace["dci"],
                velocityPlace[r]["cp"] <= place[r]["ci"] * self.liftVelocity["ip"],
                # Both lifts are constants, which is what keeps this inside
                # the pattern the operator is stored by.
                self.db.transport[r]["qp"]
                <= self.db.star[r]["d"] * self.strainFlux["dqp"]
                - self.rhoInv * stressDrive["cq"] * velocityPlace[r]["cp"],
            ]

        for target in targets:
            prefix = generate_kernel_name_prefix(target)
            generator.add(f"{prefix}damageTransport", statements, target=target)

    def addStateToTransport(self, generator, targets):
        """What a damaged cell transports, at one instant, from its state.

        The strain, the velocity and the two internal variables are the
        state's own columns, moved into the places the transport layout keeps
        them. The stress is not: it is a function of the state, so it is
        evaluated at the nodes and projected back -- an interpolation rather
        than a projection, because a nonlinear function of a polynomial is
        not one, which is the approximation the step makes as well.

        The bound a face scales its dissipation with is the speed of this
        instant, which is what a step would leave behind if it were the only
        node in it.
        """
        coupled = (0, self.transportStateExtent())
        stress = self.transportGroupSlice("sigma")
        wave = self.transportGroupSlice("waveIntegral")
        projection = self.db.projectNodes[self.t("kl")]

        statements = self.pointwiseParameterStatements()
        statements += [
            self.nodalState["lp"] <= self.db.evalAtNodes[self.t("lk")] * self.Q["kp"],
            self.alphaNodal["l"] <= self.nodalState["lp"] * self.pickAlpha["p"],
            self.breakageNodal["l"] <= self.nodalState["lp"] * self.pickBreakage["p"],
        ]
        statements += self.constitutiveStatements()
        statements += self.waveSpeedStatements()
        statements += [
            self.sigmaModal["kc"] <= projection * self.sigmaNodal["lc"],
            self.I["kc"].subslice("c", *coupled)
            <= self.Q["kc"].subslice("c", *coupled),
            self.I["kc"].subslice("c", *stress) <= self.sigmaModal["kc"],
            self.I["kc"].subslice("c", *self.transportGroupSlice("alpha"))
            <= self.Q["kc"].subslice("c", ALPHA, ALPHA + 1),
            self.I["kc"].subslice("c", *self.transportGroupSlice("breakage"))
            <= self.Q["kc"].subslice("c", BREAKAGE, BREAKAGE + 1),
            self.I["kc"].subslice("c", *wave)
            <= self.constantMode["k"] * self.nodeWave["c"],
            self.I["kc"].subslice("c", *self.transportGroupSlice("shearIntegral"))
            <= self.constantMode["k"] * self.nodeShear["c"],
        ]

        for target in targets:
            prefix = generate_kernel_name_prefix(target)
            generator.add(f"{prefix}stateToTransport", statements, target=target)

    def addCellIntegral(self, generator, target, prefix):
        """What the cell adds to its own state, from its own integrals.

        The flux is linear in the velocity and the stress, and both are
        transported, so the volume term is a constant map in the quantities: no
        nodal detour and nothing to evaluate. It is not a constant map in the
        cell, though -- the derivative it integrates is taken along a reference
        direction, and which physical direction that is, is what the cell was
        meshed with. So each reference direction carries the row of the
        Jacobian that belongs to it, exactly as the operator the recursion
        transports by does; a flux table read at the reference index instead
        would be the flux of a cell whose Jacobian is the identity, which is
        no cell of a real mesh.

        The source integral of the internal variables rides along, because it
        is the other half of the same update and it is addition.
        """
        velocity = self.transportGroupSlice("v")
        stress = self.transportGroupSlice("sigma")
        internal = (self.transportStateExtent(), self.numQuantities())
        nq = self.numQuantities()

        # The same two tables the face flux is built from, read along the
        # physical direction the Jacobian names rather than along the
        # reference direction the stiffness matrix does.
        velocityMap = Tensor(
            "velocityFluxMap",
            (3, 3, nq),
            np.stack([fluxMap(VELOCITY_FLUX[d], 3, nq) for d in range(3)]),
        )
        stressMap = Tensor(
            "stressFluxMap",
            (3, 6, nq),
            np.stack([fluxMap(STRESS_FLUX[d], 6, nq) for d in range(3)]),
        )

        if self.curvedCells:
            self._addCurvedCellIntegral(
                generator, target, prefix, velocityMap, stressMap, internal
            )
            return

        # One contracted table per reference direction. Temporaries rather
        # than a single product, so that the geometry meets the tables once
        # per direction and not once per basis function. Each is written only
        # where one of the three directions' tables reaches, and has to say so:
        # a temporary declared dense is read where nothing wrote it.
        velocityReach = np.any(velocityMap.values_as_ndarray() != 0, axis=0)
        stressReach = np.any(stressMap.values_as_ndarray() != 0, axis=0)
        velocityRows = [
            Tensor(f"volumeVelocityRows{r}", (3, nq), spp=velocityReach, temporary=True)
            for r in range(3)
        ]
        stressRows = [
            Tensor(f"volumeStressRows{r}", (6, nq), spp=stressReach, temporary=True)
            for r in range(3)
        ]

        statements = list(self.parameterStatements())
        volume = self.Q["kp"]
        for r in range(3):
            statements += [
                velocityRows[r]["mp"] <= self.db.star[r]["d"] * velocityMap["dmp"],
                stressRows[r]["cp"] <= self.db.star[r]["d"] * stressMap["dcp"],
            ]
            volume = volume + self.db.kDivM[r][self.t("kl")] * (
                self.I["lm"].subslice("m", *velocity) * velocityRows[r]["mp"]
                + self.rhoInv
                * self.I["lc"].subslice("c", *stress)
                * stressRows[r]["cp"]
            )

        generator.add(
            f"{prefix}damageCellIntegral",
            statements
            + [
                self.Q["kp"] <= volume,
                self.Q["kn"].subslice("n", *internal)
                <= self.Q["kn"].subslice("n", *internal) + self.sourceI["kn"],
            ],
            target=target,
        )

    def _addCurvedCellIntegral(
        self, generator, target, prefix, velocityMap, stressMap, internal
    ):
        """The cell integral of a cell that may be curved (_configureCurved):
        the volume term in the weak form, as on a straight-sided cell, but with
        the metric at the nodes -- the flux of each physical direction at the
        nodes, against the cofactor there, integrated against the derivative of
        the test functions along each reference direction with the weights of
        the rule of the nodes (kDivM P) -- through the inverse of the mass
        matrix weighed with J (weightAdjustStatements); the sources of the
        internal variables as on a straight-sided cell, which are formed at the
        nodes and projected with the mass matrix of the reference cell. A
        source is no flux, and a projection of it is consistent with either.

        And the kernel the corrector of a curved cell finishes with
        (damageWeightAdjust): the same inverse mass matrix applied to what the
        faces of the cell lifted, which the host collects apart.
        """
        t = self._curvedTensors()
        velocity = self.transportGroupSlice("v")
        stress = self.transportGroupSlice("sigma")
        evaluate = self.db.evalAtNodes[self.t("nl")]
        statements = list(self.parameterStatements())
        statements += [
            t["velocity"]["na"] <= evaluate * self.I["la"].subslice("a", *velocity),
            t["stress"]["nc"] <= evaluate * self.I["lc"].subslice("c", *stress),
            t["flux"]["ndp"]
            <= t["velocity"]["na"] * velocityMap["dap"]
            + self.rhoInv * t["stress"]["nc"] * stressMap["dcp"],
        ]
        volume = None
        for r in range(3):
            statements.append(
                t["against"][r]["np"] <= self.curvedCofactor[r]["nd"] * t["flux"]["ndp"]
            )
            term = (
                self.db.kDivM[r][self.t("kl")]
                * self.db.projectNodes[self.t("ln")]
                * t["against"][r]["np"]
            )
            volume = term if volume is None else volume + term
        statements.append(t["volume"]["kp"] <= volume)
        statements += self.weightAdjustStatements(t["volume"], self.Q)
        statements.append(
            self.Q["kn"].subslice("n", *internal)
            <= self.Q["kn"].subslice("n", *internal) + self.sourceI["kn"]
        )
        generator.add(f"{prefix}damageCellIntegral", statements, target=target)

        self.curvedUpdate = OptionalDimTensor(
            "curvedUpdate",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (self.num3DBasisFunctions(), self.numQuantities()),
            alignStride=True,
        )
        generator.add(
            f"{prefix}damageWeightAdjust",
            self.weightAdjustStatements(self.curvedUpdate, self.Q),
            target=target,
        )

    def weightAdjustStatements(self, source, target):
        """Adds the inverse of the mass matrix of a cell weighed with its
        Jacobian determinant J, applied to `source`, to `target`: as
        M^-1 M_(1/J) M^-1 (weight-adjusted DG), `source` -- in which M^-1 is
        folded already -- read at the nodes, times 1 / J there, projected
        back. With a J that is the same at every node, that is `source` over
        J."""
        t = self._curvedTensors()
        return [
            t["weighted"]["np"]
            <= self.curvedWeight["n"]
            * self.db.evalAtNodes[self.t("nl")]
            * source["lp"],
            target["kp"]
            <= target["kp"] + self.db.projectNodes[self.t("kn")] * t["weighted"]["np"],
        ]

    def traceCorrector(self, face, ownTrace=None, neighborTrace=None, operands=None):
        """Where a cell may be curved (_configureCurved), the flux of a face is
        taken at the points of the rule it is integrated with, each with its
        own normal and scale, and lifted into the cell from there; otherwise
        the pair of the face, as for every cell of this solver
        (NonLinearCK.traceCorrector).

        At a point, the flux is the one the pair of a straight face with the
        normal of the point gives: half of the flux of the normal applied to
        the sum of the two sides -- the velocity into the strain, the stress
        over the density into the velocity -- and the dissipation applied to
        their difference, scaled with the larger of the bounds of the two
        sides as on a straight face. The dissipation is the identity on the
        strain and the velocity (Rusanov), or the two families of the upwind
        flux (writeUpwindDissipation on the host), formed from the normal of
        the point: the normal strain from the normal traction over the P
        modulus of the cell, and the normal velocity; the shear strain from
        the shear traction over twice the shear modulus, and the tangential
        velocity. The Rusanov flux between two materials takes the two families
        as well, and the jump e of the strain in the plane of the face: with n
        the normal, e - (n (x) en + en (x) n) + (n.en) n (x) n, whose trace, tr e
        - n.en, it damps with a weight of its own (rusanovWeights on the host).

        The other side is the neighbour's trace, read through the reflection of
        the face, which is a trace of zeros for an outflow face, as for any face
        without a neighbour (assembleTabulatedFaceFlux on the host); or a mirror
        image of the cell's own trace, with the traction of both of its tensors
        negated in the frame of the point where the solid moves freely, as at a
        free surface, and the velocity where it is held, as at a wall: both in
        the plane of the face and along its normal (model::FaceMirror on the
        host). Which, the face says in curvedFaceKind, as it says which flux and
        the moduli and the density it scales with.
        """
        if not self.curvedCells:
            return super().traceCorrector(face, ownTrace, neighborTrace, operands)
        if operands:
            raise ValueError("the corrector of this solver takes one face at a time")
        own = self.faceTrace if ownTrace is None else ownTrace
        neighbor = self.faceTraceNeighbor if neighborTrace is None else neighborTrace
        reflected = self.definedOnce(self.reflectedTraceTemporary())
        t = self._curvedTensors()
        nq = self.numQuantities()
        kind = {
            name: self.curvedKindValues[name][""] for name in self.CurvedFaceKindNames
        }
        normal = self.curvedFaceNormal
        scale = self.curvedFaceScale
        toFace = self.db.V2mToFaceQuad[self.t("im")]
        strain = self.transportGroupSlice("eps")
        velocity = self.transportGroupSlice("v")
        stress = self.transportGroupSlice("sigma")
        velocityMap = Tensor(
            "velocityFluxMap",
            (3, 3, nq),
            np.stack([fluxMap(VELOCITY_FLUX[d], 3, nq) for d in range(3)]),
        )
        stressMap = Tensor(
            "stressFluxMap",
            (3, 6, nq),
            np.stack([fluxMap(STRESS_FLUX[d], 6, nq) for d in range(3)]),
        )
        toTensor = self.voigtToTensor
        toVoigt = self.tensorToVoigt

        def ownAt(group, indices):
            # the own trace at the points in the columns of `group`, indexed by
            # the point and `indices`
            return t["own"]["i" + indices].subslice(indices, *group)

        def reflectedAt(group, indices):
            return t["reflected"]["i" + indices].subslice(indices, *group)

        def speed(selector):
            bound = lambda trace: trace["mc"] * selector["mc"]
            return yf.sqrt(yf.maximum(bound(own), bound(reflected)))

        statements = [reflected["mq"] <= self.reflectedTrace(neighbor)]
        statements += [
            self.curvedKindValues[name][""]
            <= self.curvedFaceKind["z"] * self.curvedKindPicks[name]["z"]
            for name in self.CurvedFaceKindNames
        ]
        sumVelocity = Tensor(
            "curvedSumVelocity", (self.numFaceFluxPoints(), 3), temporary=True
        )
        sumStress = Tensor(
            "curvedSumStress", (self.numFaceFluxPoints(), 6), temporary=True
        )
        diffStrain = Tensor(
            "curvedDiffStrain", (self.numFaceFluxPoints(), 6), temporary=True
        )
        diffVelocity = Tensor(
            "curvedDiffVelocity", (self.numFaceFluxPoints(), 3), temporary=True
        )
        diffStress = Tensor(
            "curvedDiffStress", (self.numFaceFluxPoints(), 6), temporary=True
        )
        statements += [
            t["pressureSpeed"][""] <= speed(self.pickWave),
            t["shearSpeed"][""] <= speed(self.pickShear),
            t["own"]["iq"] <= toFace * own["mq"],
            t["reflected"]["iq"] <= toFace * reflected["mq"],
            t["normalNormal"]["ic"] <= toVoigt["abc"] * normal["ia"] * normal["ib"],
            # the traction of the own strain and stress on the face of the point,
            # and the own velocity along its normal: what a mirror negates
            t["strainNormal"]["ib"]
            <= ownAt(strain, "c") * toTensor["cab"] * normal["ia"],
            t["strainNormalNormal"]["i"] <= t["strainNormal"]["ib"] * normal["ib"],
            t["stressNormal"]["ib"]
            <= ownAt(stress, "c") * toTensor["cab"] * normal["ia"],
            t["stressNormalNormal"]["i"] <= t["stressNormal"]["ib"] * normal["ib"],
            t["ownVelocityNormal"]["i"] <= ownAt(velocity, "a") * normal["ia"],
            # the other side: the neighbour, or a mirror image of the own trace, as
            # X - 2 f (n (x) Xn + Xn (x) n) + 2 f' (n.Xn) n (x) n and
            # (1 - 2 h) v + 2 h' (n.v) n (initializeCurvedFace on the host)
            t["otherStrain"]["ic"]
            <= kind["kindNeighbor"] * reflectedAt(strain, "c")
            + kind["kindOwn"] * ownAt(strain, "c")
            - 4.0
            * kind["kindMirror"]
            * toVoigt["abc"]
            * normal["ia"]
            * t["strainNormal"]["ib"]
            + 2.0
            * kind["kindMirrorNormal"]
            * t["strainNormalNormal"]["i"]
            * t["normalNormal"]["ic"],
            t["otherVelocity"]["ia"]
            <= kind["kindNeighbor"] * reflectedAt(velocity, "a")
            + kind["kindOwnVelocity"] * ownAt(velocity, "a")
            + 2.0
            * kind["kindMirrorVelocity"]
            * t["ownVelocityNormal"]["i"]
            * normal["ia"],
            t["otherStress"]["ic"]
            <= kind["kindNeighbor"] * reflectedAt(stress, "c")
            + kind["kindOwn"] * ownAt(stress, "c")
            - 4.0
            * kind["kindMirror"]
            * toVoigt["abc"]
            * normal["ia"]
            * t["stressNormal"]["ib"]
            + 2.0
            * kind["kindMirrorNormal"]
            * t["stressNormalNormal"]["i"]
            * t["normalNormal"]["ic"],
            sumVelocity["ia"] <= ownAt(velocity, "a") + t["otherVelocity"]["ia"],
            sumStress["ic"] <= ownAt(stress, "c") + t["otherStress"]["ic"],
            diffStrain["ic"] <= ownAt(strain, "c") - t["otherStrain"]["ic"],
            diffVelocity["ia"] <= ownAt(velocity, "a") - t["otherVelocity"]["ia"],
            diffStress["ic"] <= ownAt(stress, "c") - t["otherStress"]["ic"],
            # the upwind families, from the normal of the point
            t["traction"]["ib"] <= diffStress["ic"] * toTensor["cab"] * normal["ia"],
            t["tractionNormal"]["i"] <= t["traction"]["ib"] * normal["ib"],
            t["velocityNormal"]["i"] <= diffVelocity["ia"] * normal["ia"],
            t["shearTraction"]["ib"]
            <= t["traction"]["ib"] - normal["ib"] * t["tractionNormal"]["i"],
            # the strain in the plane of the face: its parts at the normal, and
            # its trace
            t["jumpNormal"]["ib"] <= diffStrain["ic"] * toTensor["cab"] * normal["ia"],
            t["jumpNormalNormal"]["i"] <= t["jumpNormal"]["ib"] * normal["ib"],
            t["jumpPlaneTrace"]["i"]
            <= diffStrain["ic"] * self.trace["c"] - t["jumpNormalNormal"]["i"],
        ]
        pressure = t["pressureSpeed"][""]
        shear = t["shearSpeed"][""]
        flux = t["faceFlux"]
        strainRows = self.strainRows
        velocityRows = self.velocityRowsLift
        statements += [
            # half the flux of the normal applied to the sum of the two sides
            flux["ip"]
            <= scale["i"] * normal["id"] * sumVelocity["ia"] * velocityMap["dap"]
            + kind["kindDensity"]
            * scale["i"]
            * normal["id"]
            * sumStress["ic"]
            * stressMap["dcp"],
            # the dissipation, applied to their difference
            flux["ip"]
            <= flux["ip"]
            + pressure
            * kind["kindRusanovStrain"]
            * scale["i"]
            * diffStrain["ic"]
            * strainRows["cp"]
            + pressure
            * kind["kindRusanovVelocity"]
            * scale["i"]
            * diffVelocity["ia"]
            * velocityRows["ap"]
            - 2.0
            * pressure
            * kind["kindPlaneStrain"]
            * scale["i"]
            * toVoigt["abc"]
            * normal["ia"]
            * t["jumpNormal"]["ib"]
            * strainRows["cp"]
            + pressure
            * kind["kindPlaneStrain"]
            * scale["i"]
            * t["jumpNormalNormal"]["i"]
            * t["normalNormal"]["ic"]
            * strainRows["cp"]
            + pressure
            * kind["kindPlaneTrace"]
            * scale["i"]
            * t["jumpPlaneTrace"]["i"]
            * self.trace["c"]
            * strainRows["cp"]
            - pressure
            * kind["kindPlaneNormal"]
            * scale["i"]
            * t["jumpPlaneTrace"]["i"]
            * t["normalNormal"]["ic"]
            * strainRows["cp"]
            + pressure
            * kind["kindPressureStrain"]
            * scale["i"]
            * t["tractionNormal"]["i"]
            * t["normalNormal"]["ic"]
            * strainRows["cp"]
            + pressure
            * kind["kindPressureVelocity"]
            * scale["i"]
            * t["velocityNormal"]["i"]
            * normal["ia"]
            * velocityRows["ap"]
            + 2.0
            * shear
            * kind["kindShearStrain"]
            * scale["i"]
            * toVoigt["abc"]
            * normal["ia"]
            * t["shearTraction"]["ib"]
            * strainRows["cp"]
            + shear
            * kind["kindShearVelocity"]
            * scale["i"]
            * diffVelocity["ia"]
            * velocityRows["ap"]
            - shear
            * kind["kindShearVelocity"]
            * scale["i"]
            * t["velocityNormal"]["i"]
            * normal["ia"]
            * velocityRows["ap"],
            # integrated against the face basis and lifted into the cell
            self.Q["kp"]
            <= self.Q["kp"] + self.db.projectFaceQuadTo3m[face]["ki"] * flux["ip"],
        ]
        return statements

    def fluxPattern(self):
        """Which transported quantity feeds which equation across a face.

        The strain equations transport the velocity, the momentum equations
        the stress, and the two internal variables neither. Those are the same
        two tables the volume term uses, read with the transport layout's
        offsets.
        """
        velocity = self.transportGroupSlice("v")[0]
        stress = self.transportGroupSlice("sigma")[0]
        pairs = []
        for direction in range(3):
            for row in VELOCITY_FLUX[direction]:
                pairs.append((velocity + row[0], row[1]))
            for row in STRESS_FLUX[direction]:
                pairs.append((stress + row[0], row[1]))
        return pairs

    def drFluxSolverStatements(self, fluxScale, fluxSolver):
        """A fault's flux solver: the flux of what the friction imposed.

        The imposed state arrives in the frame of the face, so the normal is
        the first axis and the tables reduce to their normal slice; what comes
        out is rotated back by the quantity rotation, as the star-matrix
        version does. The rows it lands on are the ones the flux of this system
        has: an imposed traction enters the momentum of the cell, an imposed
        velocity enters its strain -- which is why this cannot be the flux of a
        state, where the traction is a state variable and lands on itself.
        """
        nq = self.numQuantities()
        velocityTable = np.stack([fluxMap(VELOCITY_FLUX[d], 3, nq) for d in range(3)])
        stressTable = np.stack([fluxMap(STRESS_FLUX[d], 6, nq) for d in range(3)])
        velocityMap = Tensor("velocityFluxMap", (3, 3, nq), velocityTable)
        stressMap = Tensor("stressFluxMap", (3, 6, nq), stressTable)
        faceNormal = Tensor("faceFrameNormal", (3,), np.array([1.0, 0.0, 0.0]))
        rhoInv = Scalar("rhoInv")
        # Both tables land in the rows of their group of what the cell transports (picked by
        # matrices) and in one temporary before the rotation, which so reads T by the columns of
        # both: yateto checks the sparse layout of T against the block of it a product reads and
        # fails (by an assertion) where that block does not begin at the first row, as the block of
        # the velocity alone does. The temporary has the pattern of what the tables reach, so that
        # the rotated flux stays within that of the flux solver.
        rows = self.numTransportQuantities()

        def rowsOf(group):
            start, stop = self.transportGroupSlice(group)
            pick = np.zeros((rows, stop - start))
            for k in range(stop - start):
                pick[start + k, k] = 1.0
            return pick

        velocityPick = rowsOf("v")
        stressPick = rowsOf("sigma")
        velocityRows = Tensor("fluxVelocityRows", velocityPick.shape, velocityPick)
        stressRows = Tensor("fluxStressRows", stressPick.shape, stressPick)
        reach = (
            velocityPick @ np.abs(velocityTable[0])
            + stressPick @ np.abs(stressTable[0])
        ) != 0
        imposedFlux = Tensor("faultImposedFlux", (rows, nq), spp=reach, temporary=True)

        return [
            imposedFlux["qk"]
            <= fluxScale * velocityRows["qa"] * velocityMap["dak"] * faceNormal["d"]
            + fluxScale
            * rhoInv
            * stressRows["qb"]
            * stressMap["dbk"]
            * faceNormal["d"],
            fluxSolver["qp"] <= imposedFlux["qk"] * self.T["pk"],
        ]

    def pointwiseFaultFlux(self, numPoints):
        """The lift of a fault face per point, where a cell may be curved.

        The flux of the imposed state is the one drFluxSolverStatements forms,
        in the frame of the face: the imposed velocity into the strain rows,
        the imposed traction over the density into the momentum rows. On a
        curved face the frame and the scale turn from point to point, so the
        face carries the two scales of each point -- the surface Jacobian there
        for the velocity, and the same over the density of the cell for the
        traction, as in its volume and on its other faces -- with its rotation
        per point, and the two structures are constants (see the codegen
        dynamic_rupture.py, pointwiseLift). No inverse Jacobian determinant:
        the cell is weight-adjusted with it after its faces have lifted
        (damageWeightAdjust).
        """
        if not self.curvedCells:
            return None
        nq = self.numQuantities()
        rows = self.numTransportQuantities()

        def pick(group):
            start, stop = self.transportGroupSlice(group)
            matrix = np.zeros((rows, stop - start))
            for k in range(stop - start):
                matrix[start + k, k] = 1.0
            return matrix

        # the normal slice of the tables: the frame of the face has the normal first
        velocity = pick("v") @ fluxMap(VELOCITY_FLUX[0], 3, nq)
        stress = pick("sigma") @ fluxMap(STRESS_FLUX[0], 6, nq)
        structures = [
            Tensor(
                f"faultFluxStructure({position})",
                (rows, nq),
                spp={
                    index: repr(float(matrix[index]))
                    for index in zip(*np.nonzero(matrix))
                },
                addressing=AddressingMode.IMMEDIATE,
            )
            for position, matrix in enumerate((velocity, stress))
        ]
        coefficients = [
            Tensor(f"faultFluxCoefficients({position})", (numPoints,))
            for position in range(len(structures))
        ]
        product = self.nodalTemporary("faultFluxProduct", (numPoints, nq))
        return {
            "structures": structures,
            "coefficients": coefficients,
            "product": product,
        }

    def pointwiseFaultFluxCount(self):
        """The scale of a point for the velocity, and the same over the density
        of the cell for the traction, where a fault face carries its lift per
        point."""
        return 2 if self.curvedCells else 0

    def fluxSolverStatements(self, fluxScale, normal):
        """The constant half of the flux solver: the flux of the face normal.

        Half the flux of each side, which is the average the numerical flux
        takes; the jump that goes with it is the dissipation, and it is added
        per timestep. The velocity block is the material's only by the inverse
        density, which the stress block carries.
        """
        nq = self.numQuantities()
        velocityMap = Tensor(
            "velocityFluxMap",
            (3, 3, nq),
            np.stack([fluxMap(VELOCITY_FLUX[d], 3, nq) for d in range(3)]),
        )
        stressMap = Tensor(
            "stressFluxMap",
            (3, 6, nq),
            np.stack([fluxMap(STRESS_FLUX[d], 6, nq) for d in range(3)]),
        )
        rhoInv = Scalar("rhoInv")
        velocity = self.transportGroupSlice("v")
        stress = self.transportGroupSlice("sigma")

        return [
            self.fluxConstant["qp"].subslice("q", *velocity)
            <= 0.5 * fluxScale * velocityMap["dqp"] * normal["d"],
            self.fluxConstant["qp"].subslice("q", *stress)
            <= 0.5 * fluxScale * rhoInv * stressMap["dqp"] * normal["d"],
        ]


def kernel_class(**kwargs):
    """The class for the solver that the options ask for; so far, there is only one."""
    solver = kwargs["solver"].lower()
    if solver == "nonlinearck":
        return DamageADERDG
    raise NotImplementedError(f"{solver} cannot advance a material with damage.")

# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Cauchy-Kovalevskaya predictor for materials whose flux is nonlinear in Q.

The predictor keeps the derivative recursion of :class:`LinearCK`, run on star
matrices that linearise the material about the cell average. What differs is
everything downstream of it: the flux is evaluated pointwise at the time
quadrature nodes rather than applied as a constant operator, and the faces are
coupled through a Rusanov flux instead of a Riemann solver. Those parts are not
in this class yet; they arrive with the constitutive law that defines them.
"""

from dataclasses import replace

import numpy as np
import yateto.functions as yf
from kernels import interfaceflux
from kernels.basis import dense, withoutRounding
from kernels.common import cold_kernel_attrs, generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from kernels.quantities import (
    FaceRole,
    QuantityGroup,
    QuantityKind,
    layout,
    rotation_spp,
    total_extent,
)
from yateto import Scalar, Tensor, ops, simpleParameterSpace
from yateto.ast.node import Accumulate
from yateto.ast.transformer import DeduceIndices, EquivalentSparsityPattern
from yateto.input import parseJSONMatrixFile

from .aderdg import ADERDGBase


class NonLinearCK(ADERDGBase):
    """The parts of the solver that do not depend on the law of the material, which a
    subclass adds."""

    def name(self):
        return "nonlinearck"

    def sourceMatrix(self):
        """There is no linear source term."""
        return None

    def extendedQTensor(self):
        return self.Q

    def numExtendedQuantities(self):
        return self.numQuantities()

    def transportGroups(self):
        """Groups of the transported integrals.

        The face-coupled groups of the state, then the stress and the
        dissipation coefficient. The stress takes the traction role here: it is
        the mechanical traction, and it is present rather than derived, so the
        group that stands in for it in the state layout gives the role up.

        Groups without a face role are left out. They evolve through source
        terms local to the cell, so no neighbour ever reads them, and their
        own time integral stays where it is computed.
        """
        coupled = [
            (
                replace(group, role=FaceRole.NONE)
                if group.role is FaceRole.TRACTION
                else group
            )
            for group in self.primaryGroups()
            if group.role is not FaceRole.NONE
        ]
        return (
            coupled
            + [
                QuantityGroup("sigma", QuantityKind.SYM_TENSOR2, FaceRole.TRACTION),
                # What the state keeps to itself is transported after all: a face
                # needs the moduli a wave sees there, and those follow the
                # internal variables. They are carried rather than shared with the
                # state, because their own expansion is the projected one -- they
                # march through the step from a source, which no Taylor sum of the
                # state describes.
            ]
            + [
                replace(group, role=FaceRole.NONE)
                for group in self.primaryGroups()
                if group.role is FaceRole.NONE
            ]
            + [
                # The dissipation is scaled with a wave speed, and Rusanov wants
                # an upper bound on the instantaneous one. So what is carried is
                # the largest square of it over the step: the square, because
                # that is what the moduli are affine in, and the largest rather
                # than a mean, because a mean is below the bound at every
                # instant where the speed is above it. A maximum also survives
                # accumulation, which a mean does not -- a coarser cluster takes
                # the larger of what it has and what it reads.
                QuantityGroup("waveIntegral", QuantityKind.INVARIANT),
                QuantityGroup("shearIntegral", QuantityKind.INVARIANT),
            ]
        )

    def transportBlocks(self):
        return layout(self.transportGroups())

    def accumulateStatements(self):
        """Every column is a time integral and therefore a sum -- except the
        one that carries the bound a face scales its dissipation with, which
        is a maximum over the step. The larger of two bounds is a bound; their
        sum is not one, and it would grow with the cluster ratio."""
        bound = self.transportBoundColumn()
        last = bound + self.transportBoundCount()
        total = self.numTransportQuantities()
        statements = []
        if bound > 0:
            statements += [
                self.IAccumulated["kc"].subslice("c", 0, bound)
                <= self.IAccumulated["kc"].subslice("c", 0, bound)
                + self.I["kc"].subslice("c", 0, bound)
            ]
        statements += [
            self.IAccumulated["kc"].subslice("c", bound, last)
            <= yf.maximum(
                self.IAccumulated["kc"].subslice("c", bound, last),
                self.I["kc"].subslice("c", bound, last),
            )
        ]
        if last < total:
            statements += [
                self.IAccumulated["kc"].subslice("c", last, total)
                <= self.IAccumulated["kc"].subslice("c", last, total)
                + self.I["kc"].subslice("c", last, total)
            ]
        return statements

    def transportBoundColumn(self):
        """The first of the columns that carry a bound. They are adjacent, so
        whoever treats them differently from a time integral treats a run of
        columns rather than one and then another."""
        return self.transportGroupSlice("waveIntegral")[0]

    def transportBoundCount(self):
        """How many columns carry a bound: one per wave family the dissipation
        is scaled with separately."""
        return 2

    def transportStateExtent(self):
        """Quantities the transported tensor shares with the state, and in the
        same order: the Taylor expansion writes exactly these."""
        # The leading blocks only. A group of the state may appear further
        # back as well -- the internal variables are carried there, with an
        # expansion of their own -- and the Taylor sum writes a prefix, not a
        # selection.
        names = [group.name for group in self.primaryGroups()]
        prefix = []
        for block, name in zip(self.transportBlocks(), names):
            if block.group.name != name:
                break
            prefix.append(block)
        return total_extent(prefix)

    #: The point sets the step can evaluate the material at, as the matrix
    #: files name them; the first one is the default.
    NodeSets = ("sq3", "sq")

    def configure(self, matricesDir, memLayout, kwargs, extra=()):
        """Reads the points the step evaluates the material at as well, before
        the memory layout is resolved over everything.

        They are the points of a quadrature rule, the nodes of :attr:`QNodal`:
        the step reads the state there, forms what the material makes of it,
        and projects that back with the weights of the rule. Which rule the
        build decides (DAMAGE_POINTS); nothing downstream depends on the choice
        beyond the two matrices that read and project. The initial state and
        the error norms keep the points of the conical-product rule, which the
        host computes them at.
        """
        nodeSet = kwargs.get("damage_points") or self.NodeSets[0]
        if nodeSet not in self.NodeSets:
            raise ValueError(f"no point set {nodeSet} for the step")
        self.nodeSet = nodeSet
        nodes = parseJSONMatrixFile(
            f"{matricesDir}/plasticity-{nodeSet}-matrices-{self.order}.json",
            {"v": ["evalAtNodes"], "vInv": ["projectNodes"]},
            transpose=self.transpose,
            alignStride=self.alignStride,
        )
        # the two matrices alone: the file carries more, under names the
        # matrices of the quadrature points have taken already
        for name in ("evalAtNodes", "projectNodes"):
            self.db[name] = nodes[name]
        # and where the nodes are, which a cell that may be curved evaluates
        # its metric at (kept out of the database: its name is taken as well)
        self.nodeCoordinates = nodes["vNodes"]
        # what integrates the product of three functions of the basis exactly
        # (addEnergyProducts), whichever points the step takes
        if nodeSet != "sq3":
            nodes = parseJSONMatrixFile(
                f"{matricesDir}/plasticity-sq3-matrices-{self.order}.json",
                {"v": ["evalAtTriplePoints"], "vInv": ["projectTriplePoints"]},
                transpose=self.transpose,
                alignStride=self.alignStride,
            )
            self.tripleProducts = nodes.evalAtTriplePoints, nodes.projectTriplePoints
        else:
            self.tripleProducts = self.db.evalAtNodes, self.db.projectNodes
        return super().configure(matricesDir, memLayout, kwargs, extra)

    def nodeMatrix(self, tensor):
        """The values of a matrix of the nodes, rows and columns as the
        mathematics has them: a build that bundles simulations stores them the
        other way round."""
        values = np.zeros(tensor.shape())
        for entry, value in tensor.values().items():
            values[entry] = float(value)
        return values.T if self.transpose(tensor.name()) else values

    def numNodes(self):
        """How many nodes :attr:`QNodal` has."""
        return self.nodeMatrix(self.db.evalAtNodes).shape[0]

    def nodalMeanWeights(self):
        """Weights that average a nodal field over the cell.

        The projection onto the basis keeps the integral, so that they are the
        integrals of the functions applied to it: the quadrature weights,
        normalised. Reading them off the matrix that is there anyway keeps one
        definition of where the nodes are. In a hierarchical basis, only the
        first function has an integral.
        """
        return self.meanWeights(self.db.projectNodes)

    def meanWeights(self, projection):
        """The weights of the rule that `projection` projects onto the basis
        with, normalised (see nodalMeanWeights)."""
        rows = self.nodeMatrix(projection)
        if self.basis.hierarchical:
            weights = rows[0, :]
        else:
            weights = dense(self.db.basisIntegrals)[0, :] @ rows
        return weights / weights.sum()

    def modalMeanWeights(self):
        """Weights that average a modal field over the cell.

        The nodal average of the evaluation of a modal field is that field's
        average, so the two matrices that are there anyway compose into it.
        For an orthogonal basis only the constant coefficient survives, which
        is the same statement read from the other side.
        """
        return self.nodalMeanWeights() @ self.nodeMatrix(self.db.evalAtNodes)

    def transportGroupSlice(self, name):
        """``(start, stop)`` of a transport group along the quantity axis."""
        for block in self.transportBlocks():
            if block.group.name == name:
                return block.offset, block.offset + block.extent
        raise ValueError(f"no transport group named {name}")

    def cellValueModes(self):
        """The modes of a number per cell that sits in a modal column, for the
        number one: those of a constant function, so that the trace on any face
        is one number as well. In a hierarchical basis, that is a multiple of
        the first function, whatever its scale; in the Bernstein basis, whose
        functions add up to one, all of them hold the number."""
        modes = self.num3DBasisFunctions()
        if self.basis.hierarchical:
            return np.eye(modes)[0]
        # (the layout of what a cell transports asks for them before the nodes of
        # the step are read)
        constant = self.nodeMatrix(self.db.projectQP).sum(axis=1)
        return withoutRounding(constant, 1e-12)

    def transportSpp(self):
        """The two scalars of the step are one number per cell each, so their
        columns carry the modes of a constant alone."""
        spp = np.ones(
            (self.num3DBasisFunctions(), self.numTransportQuantities()), dtype=bool
        )
        for name in ("waveIntegral", "shearIntegral"):
            start, _ = self.transportGroupSlice(name)
            spp[:, start] = self.cellValueModes() != 0
        return spp

    def addEnergyProducts(self, generator):
        """The moments of the base, and the second ones weighted by a field, for
        a material that weighs its energy with a column of what it transports
        (EnergyWeightColumn on the host):

        momentQQweighted[I,J]  == \\int_{T_ref} w I_I I_J

        with w in the modal basis: a damage variable that scales a strain energy
        is integrated exactly rather than by its cell mean. The product of three
        functions of the basis is of degree 3 (order - 1), up to which the rule
        of the points sq3 is exact. In double precision, as the other moments.
        """
        super().addEnergyProducts(generator)

        widening = self.widening()
        evaluate, project = self.tripleProducts
        volume = 1.0 / 6.0
        weights = volume * self.meanWeights(project)
        points = len(weights)
        extent = self.numTransportQuantities()

        # all of them differ per fused simulation, as the state does
        def tensor(name, *shape, temporary=False):
            return OptionalDimTensor(
                name,
                self.I.optName(),
                self.I.optSize(),
                self.I.optPos(),
                shape,
                alignStride=name != "momentQQweighted",
                temporary=temporary,
                datatype=widening.datatype,
            )

        weight = tensor("energyWeight", self.num3DBasisFunctions())
        moments = tensor("momentQQweighted", extent, extent)
        weightAtPoints = tensor("energyWeightAtPoints", points, temporary=True)
        atPoints = tensor("transportAtPoints", points, extent, temporary=True)
        weighted = tensor("weightedAtPoints", points, extent, temporary=True)
        rule = Tensor(
            "energyPointWeights", (points,), weights, datatype=widening.datatype
        )
        evaluate = widening.constant(evaluate)
        I, copyI = widening.copy(self.I)
        generator.add(
            "momentQQweightedCompute",
            copyI
            + [
                atPoints["qJ"] <= evaluate[self.t("qj")] * I["jJ"],
                weightAtPoints["q"] <= evaluate[self.t("qi")] * weight["i"],
                weighted["qJ"] <= rule["q"] * weightAtPoints["q"] * atPoints["qJ"],
                moments["IJ"] <= weighted["qI"] * atPoints["qJ"],
            ],
            attrs=cold_kernel_attrs(),
        )

    def addInit(self, generator):
        super().addInit(generator)

        iniShape = (
            self.num3DQuadraturePoints(),
            self.numQuantities(),
        )
        iniCond = OptionalDimTensor(
            "iniCond",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            iniShape,
            alignStride=True,
        )
        widening = self.widening()
        dofsQP = OptionalDimTensor(
            "dofsQP",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            iniShape,
            alignStride=True,
            datatype=widening.datatype,
        )

        generator.add(
            "projectIniCond",
            self.Q["kp"] <= self.db.projectQP[self.t("kl")] * iniCond["lp"],
            attrs=cold_kernel_attrs(),
        )
        generator.add(
            "evalAtQP",
            dofsQP["kp"]
            <= widening.constant(self.db.evalAtQP)[self.t("kl")]
            * widening.term(self.Q["lp"]),
            attrs=cold_kernel_attrs(),
        )
        # the same of what a cell transports, of which its energies are taken
        transportQP = OptionalDimTensor(
            "transportQP",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (self.num3DQuadraturePoints(), self.numTransportQuantities()),
            alignStride=True,
            datatype=widening.datatype,
        )
        generator.add(
            "evalTransportAtQP",
            transportQP["kp"]
            <= widening.constant(self.db.evalAtQP)[self.t("kl")]
            * widening.term(self.I["lp"]),
            attrs=cold_kernel_attrs(),
        )

        self.addStepTensors()

        nodalShape = (
            self.numNodes(),
            self.numQuantities(),
        )

        # The time-integrated source of the internal variables. They carry no
        # flux, so this never leaves the cell; it is the only thing the
        # corrector needs besides the transported tensor.
        self.sourceI = OptionalDimTensor(
            "sourceI",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (self.num3DBasisFunctions(), self.numInternalVariables()),
            alignStride=True,
        )

        # The far side of a face hands over a tensor of the same shape. It is
        # an argument of its own rather than a second use of I, because a face
        # reads both at once.
        self.INeighbor = OptionalDimTensor(
            "INeighbor",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (self.num3DBasisFunctions(), self.numTransportQuantities()),
            spp=self.transportSpp(),
            alignStride=True,
        )

        # The expansion in time of everything the transported tensor carries
        # beyond the state: the stress and the two scalars. The state has the
        # derivative family; this is its counterpart, and it is what a
        # neighbour on a coarser cluster reconstructs a subinterval from.
        carried = self.numTransportQuantities() - self.transportStateExtent()

        # The bounds a face scales its dissipation with are a maximum over the
        # step, and a maximum has no derivative: the first member carries them
        # and the rest have nowhere to put one. Said as a layout rather than
        # written as a zero -- a zero has to be assigned by somebody, and an
        # assignment of zero is the kind of statement that survives reading and
        # not optimisation.
        def carriedSpp(member):
            spp = np.ones((self.num3DBasisFunctions(), carried), dtype=bool)
            bound = self.transportBoundColumn() - self.transportStateExtent()
            last = bound + self.transportBoundCount()
            if member > 0:
                spp[:, bound:last] = False
            else:
                # One number per bound and per cell, the same as in the
                # transported tensor it is read back into: a maximum over a
                # cell has no shape over that cell to expand.
                spp[:, bound:last] = (self.cellValueModes() != 0)[:, None]
            return spp

        self.transportDer = [
            OptionalDimTensor(
                f"transportDer({i})",
                self.Q.optName(),
                self.Q.optSize(),
                self.Q.optPos(),
                (self.num3DBasisFunctions(), carried),
                spp=carriedSpp(i),
                alignStride=True,
            )
            for i in range(self.order)
        ]

        self.QNodal = OptionalDimTensor(
            "QNodal",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            nodalShape,
            alignStride=True,
        )

    def numInternalVariables(self):
        """Quantities of the state that no face reads: the difference between
        the state and what the cell hands over."""
        return self.numQuantities() - self.transportStateExtent()

    def flux_solver_spp(self):
        """Sparsity of the face flux solvers.

        A flux solver here maps the transported quantities onto the rows of
        the state, so it is as wide as the transport layout. Its pattern is
        the flux's, plus the diagonal of the coupled quantities: that is where
        the dissipation sits, and it is not where the flux is -- a strain row
        is fed by a velocity and a velocity row by a stress, never by itself.
        """
        shape = (self.numTransportQuantities(), self.numQuantities())
        spp = np.zeros(shape, dtype=bool)
        for source, target in self.fluxPattern():
            spp[source, target] = True
        for column in range(self.transportStateExtent()):
            spp[column, column] = True

        # A face without a neighbour folds its ghost rule into the pair, and a
        # ghost rule is a rotation: it mixes the rows of a group among
        # themselves. The pattern has to be closed under that, or the folding
        # would write where the layout says there is nothing.
        rotation = rotation_spp(self.transportBlocks())
        return spp | (rotation.T.astype(int) @ spp.astype(int)).astype(bool)

    def fluxPattern(self):
        """(transport quantity, state row) pairs the face flux connects.

        Empty here: which quantity feeds which equation is the constitutive
        law's business.
        """
        return []

    def timeNodes(self):
        """The nodes the step samples at, in time scaled onto [0, 1].

        Gauss-Lobatto with one node more than the basis has functions. The
        same rule the launch code asks its time basis for -- the two are
        derived independently and agree to 4e-16 at order six, which is the
        one coupling in this construction that no compiler checks.
        """
        points = self.numTimeNodes()
        if points == 2:
            reference = np.array([-1.0, 1.0])
        else:
            # (all roots are real, but numpy returns complex numbers from 2.5 on)
            inner = np.polynomial.legendre.legroots(
                np.polynomial.legendre.legder([0] * (points - 1) + [1])
            ).real
            reference = np.concatenate(([-1.0], inner, [1.0]))
        return 0.5 * (reference + 1.0)

    def timeWeights(self):
        """Quadrature weights of :meth:`timeNodes`, in time scaled onto
        [0, 1].

        Gauss-Lobatto, so the weight of a node follows from the Legendre
        polynomial of the rule's degree there. They sum to one, because the
        interval they cover is the scaled step -- which is the same rule the
        launch code asks its time basis for, scaled by the timestep.
        """
        points = self.numTimeNodes()
        reference = 2.0 * self.timeNodes() - 1.0
        legendre = np.polynomial.legendre.legval(reference, [0] * (points - 1) + [1])
        return 1.0 / (points * (points - 1) * legendre * legendre)

    def timeMarch(self):
        """How far an internal variable carried across the time nodes has
        travelled by each of them, as weights on the sources already sampled.

        Row q holds the integral from the start of the step to node q of the
        polynomial through the sources at the nodes before q, in time scaled
        onto [0, 1]. It is strictly lower triangular, because a node can only
        be reached with what has already been evaluated -- which is what keeps
        the step a single sweep. The rule is of one order higher per node, so
        the last row is of the order of the scheme; a rule built from every
        node would be the quadrature itself, and would cost a second sweep to
        know the sources it weighs.
        """
        nodes = self.timeNodes()
        points = self.numTimeNodes()
        march = np.zeros((points, points))
        for q in range(1, points):
            known = nodes[:q]
            for p in range(q):
                unit = np.zeros(q)
                unit[p] = 1.0
                basis = np.polynomial.polynomial.polyfit(known, unit, q - 1)
                integral = np.polynomial.polynomial.polyint(basis)
                march[q, p] = np.polynomial.polynomial.polyval(nodes[q], integral)
        return march

    def timeProjection(self):
        """Coefficients of the shifted Legendre expansion, from the values at
        the time nodes.

        What a cell transports beyond its state has no recursion to come out
        of, so its expansion in time is won from the samples -- and won in a
        Legendre basis, because the monomial one loses five digits at order
        six and leaves two of them in single precision.

        There is one sample more than there are coefficients, so the fit is a
        least-squares one, and which inner product it minimises in decides
        what it answers. The one the nodes carry is the quadrature's: under it
        the coefficient of the constant is the rule's own integral, so
        reconstructing the whole step reproduces the integral the step
        accumulates. An unweighted fit minimises in an inner product the nodes
        do not have and lands on a different number -- at order two, the plain
        mean of three samples where the rule is Simpson's.

        The result is constant: the nodes are in scaled time, and so is the
        expansion, which is also the convention LegendreBasis::integrate
        reads.
        """
        nodes = self.timeNodes()
        vandermonde = np.array(
            [
                [
                    np.polynomial.legendre.legval(2.0 * node - 1.0, [0] * i + [1])
                    for i in range(self.order)
                ]
                for node in nodes
            ]
        )
        weighted = vandermonde.T * self.timeWeights()
        return np.linalg.solve(weighted @ vandermonde, weighted)

    def numTimeNodes(self):
        """Time nodes the step kernel samples at.

        One more than the basis has functions, because the rule includes the
        ends of the timestep: a predictor that carries an internal variable
        across the nodes cannot account for an interval that no node sits in,
        and a rule whose nodes are all interior leaves the first one out. With
        the ends, the extra node costs its own arithmetic and nothing in
        accuracy -- Lobatto with n nodes integrates as far as Gauss-Legendre
        with n-1.
        """
        return self.order + 1

    #: The step kernels of the material by their names, each with the keywords
    #: its stepStatements() and finishStatements() take: a material whose
    #: response follows one of several rules has a kernel for each of them.
    StepKernels = {"damageStep": {}}

    def addStepTensors(self):
        """Tensors the step kernels need. Filled in by the material."""

    def finishStatements(self):
        """What the step leaves behind once all nodes are done. Filled in by
        the material."""
        return []

    def addStep(self, generator, target, prefix, name, variant):
        """One kernel for the whole nonlinear part of a timestep: the one of
        StepKernels with the name `name` and the keywords `variant`.

        The time nodes are written out rather than looped over: how many there
        are is fixed at generation time, and writing them out lets one set of
        temporaries serve all of them, so the scratch the kernel needs does not
        grow with the number of nodes. What the nodes do not share is the
        coefficients, and those are scalars the launch code sets.

        The state at a node comes from the stored expansion, the material
        response from the constitutive law, and the integrals accumulate here
        rather than in a pass of their own -- there is nothing to be gained
        from writing a nodal stress out only to read it back and weigh it. At
        the nodes after the first, the state is expanded and read at the points
        only in the columns :meth:`nodalColumnsAfterFirst` names.
        """
        nodes = self.numTimeNodes()
        evaluate = [
            [Scalar(f"evaluate({q},{i})") for i in range(self.order)]
            for q in range(nodes)
        ]
        weights = [Scalar(f"weight({q})") for q in range(nodes)]
        # The rule the internal variables travel by is a constant of the time
        # nodes, so it arrives as literals; what the launch code still says is
        # how wide the step those nodes span is.
        width = Scalar("stepWidth")

        # The nodal state at a time node lives inside the kernel: the step is
        # the only thing that looks at it.
        self.nodalState = self.nodalTensor(
            "QNodalAtTime", self.numQuantities(), temporary=True
        )

        state = OptionalDimTensor(
            "QAtTime",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (self.num3DBasisFunctions(), self.numQuantities()),
            alignStride=True,
            temporary=True,
        )

        statements = []
        for q in range(nodes):
            columns = None if q == 0 else self.nodalColumnsAfterFirst()
            if columns is None:
                expansion = evaluate[q][0] * self.dQs[0]["kp"]
                for i in range(1, self.order):
                    expansion = expansion + evaluate[q][i] * self.dQs[i]["kp"]
                statements += [
                    state["kp"] <= expansion,
                    self.nodalState["lp"]
                    <= self.db.evalAtNodes[self.t("lk")] * state["kp"],
                ]
            else:
                start, stop = columns
                expansion = evaluate[q][0] * self.dQs[0]["kc"].subslice(
                    "c", start, stop
                )
                for i in range(1, self.order):
                    expansion = expansion + evaluate[q][i] * self.dQs[i]["kc"].subslice(
                        "c", start, stop
                    )
                statements += [
                    state["kc"].subslice("c", start, stop) <= expansion,
                    self.nodalState["lc"].subslice("c", start, stop)
                    <= self.db.evalAtNodes[self.t("lk")]
                    * state["kc"].subslice("c", start, stop),
                ]
            statements += self.stepStatements(q, weights[q], width, **variant)

        statements += self.finishStatements(**variant)
        generator.add(f"{prefix}{name}", statements, target=target)

    def nodalColumnsAfterFirst(self):
        """The columns of the state the step reads at the points at the time
        nodes after the first, as ``(start, stop)``, or None for all of them.

        The first node takes from the state whatever the step carries through
        it; what marches from there on stays at the points, so the later nodes
        may need fewer columns of the state than there are.
        """
        return None

    def addConstitutive(self, generator, target, prefix):
        """Pointwise material response at the nodes of :attr:`QNodal`.

        Empty here: what the flux and the source terms look like is a
        property of the constitutive law, so the material fills this in.
        """

    def nodalTensor(self, name, columns=None, temporary=False, datatype=None):
        """A tensor over the nodes of :attr:`QNodal`, optionally with a
        second axis of ``columns`` entries.

        ``datatype`` for a temporary that does not hold a number: a tensor
        without one is the working precision, and a truth value written into
        it is then one type where it is written and another where it is read.
        """
        shape = (self.numNodes(),)
        if columns is not None:
            shape = shape + (columns,)
        return OptionalDimTensor(
            name,
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            shape,
            alignStride=True,
            temporary=temporary,
            datatype=datatype,
        )

    def faceTensor(self, name, columns=None):
        """A tensor over the nodes of one face."""
        shape = (self.num2DBasisFunctions(),)
        if columns is not None:
            shape = shape + (columns,)
        return OptionalDimTensor(
            name,
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            shape,
            alignStride=True,
        )

    def addCellIntegral(self, generator, target, prefix):
        """What the cell adds to its own state from its own integrals.

        Empty here: which map that is follows from the flux, so the material
        fills it in.
        """

    def boundPick(self, name):
        """What reads the bound of the group `name` off a face trace.

        A bound is one number per cell (transportSpp), so its trace is a
        constant on the face, whose first mode holds it, scaled by what the
        trace makes of the modes of the cell; the reflected trace of the other
        side keeps it.
        """
        values = np.zeros((self.num2DBasisFunctions(), self.numTransportQuantities()))
        constantTrace = self.nodeMatrix(self.db.rT[0])[0, :] @ self.cellValueModes()
        values[0, self.transportGroupSlice(name)[0]] = 1.0 / constantTrace
        return values

    def addFluxSolver(self, generator, target, prefix):
        """The face flux, as two matrices per face and a scalar per step.

        The numerical flux is the average of the two sides plus a jump scaled
        with a wave speed, and both halves are linear in what a cell
        transports. So each half is a matrix, and the two differ only in the
        sign of the dissipation:

            Aplus  = C + lambda * D,   Aminus = C - lambda * D

        C carries the face geometry and the material, and is built once. D is
        the dissipation, and it is neither: it is the identity on the
        quantities the two cells couple through, so it is a constant of the
        layout. What is left per timestep is a scalar and an addition over the
        pattern of D -- nine entries, against rebuilding a flux solver.
        """
        fluxScale = Scalar("fluxScale")
        normal = Tensor("fluxNormal", (3,))

        # The bounds of the two wave families, read off a face trace (boundPick).
        # A wave speed is a property of an element, and a scalar argument is
        # uniform over a batch, so the speed of a face is read out of the traces
        # and formed inside the kernel that needs it.
        wave, shear = self.boundPick("waveIntegral"), self.boundPick("shearIntegral")
        self.pickWave = Tensor("pickWaveTrace", wave.shape, wave)
        self.pickShear = Tensor("pickShearTrace", shear.shape, shear)

        # Both halves of the pair are per cell and face. The dissipation is
        # the identity on the coupled quantities for a face with a neighbour,
        # but a face without one has a ghost rule, and folding that rule into
        # the pair is what makes a boundary condition the same two matrices
        # and the same scalar as everything else.
        self.fluxConstant = Tensor(
            "fluxConstant", self.flux_solver_spp().shape, spp=self.flux_solver_spp()
        )
        # One per wave family. What is in them is what decides which flux this
        # is: the identity on the coupled quantities in the first and nothing
        # in the second is Rusanov, because the first bound is the larger; the
        # two rotated projectors of the face frame is an upwind flux. The
        # kernel never learns which, so there is no case to distinguish here.
        self.fluxDissipation = Tensor(
            "fluxDissipation", self.flux_solver_spp().shape, spp=self.flux_solver_spp()
        )
        self.fluxDissipationShear = Tensor(
            "fluxDissipationShear",
            self.flux_solver_spp().shape,
            spp=self.flux_solver_spp(),
        )

        self.ghostMap = Tensor(
            "ghostMap",
            (self.numTransportQuantities(), self.numTransportQuantities()),
            spp=rotation_spp(self.transportBlocks()),
        )
        self.fluxSource = Tensor(
            "fluxSource", self.flux_solver_spp().shape, spp=self.flux_solver_spp()
        )
        self.fluxFolded = Tensor(
            "fluxFolded", self.flux_solver_spp().shape, spp=self.flux_solver_spp()
        )
        ghostSign = Scalar("ghostSign")

        generator.add(
            f"{prefix}damageFluxGhost",
            self.fluxFolded["rp"]
            <= self.fluxSource["rp"]
            + ghostSign * self.ghostMap["qr"] * self.fluxSource["qp"],
            target=target,
        )

        generator.add(
            f"{prefix}damageFluxSolver",
            self.fluxSolverStatements(fluxScale, normal),
            target=target,
        )
        # The pair is assembled inside the corrector of a face rather than
        # stored: a matrix that crosses a kernel boundary is a matrix the
        # batched path has to hold per element, and building it costs a
        # hundred flops against the thousands the corrector itself costs.
        # Temporaries of their own rather than the declared pair: the pair is
        # what a cell stores per face, and the C++ sizes those arrays with it,
        # so it is a tensor even though no kernel takes it as an argument.
        self.fluxPlus = Tensor(
            "fluxPlus",
            self.flux_solver_spp().shape,
            spp=self.flux_solver_spp(),
            temporary=True,
        )
        self.fluxMinus = Tensor(
            "fluxMinus",
            self.flux_solver_spp().shape,
            spp=self.flux_solver_spp(),
            temporary=True,
        )

    def dissipation(self, own, other):
        """The dissipation of a face: the larger of the two sides' bounds, per
        wave family, on the matrix that family is scaled with. Read out of the
        two traces rather than passed in: a scalar argument is uniform over a
        batch and a wave speed is not."""

        def speed(selector):
            bound = lambda trace: trace["mc"] * selector["mc"]
            return yf.sqrt(yf.maximum(bound(own), bound(other)))

        return (
            speed(self.pickWave) * self.fluxDissipation["qp"]
            + speed(self.pickShear) * self.fluxDissipationShear["qp"]
        )

    def addTransportToState(self, generator, targets):
        """The state of a cell, read back out of what it transports.

        Two blocks rather than one: the quantities a face couples through sit
        at the front of both layouts, and the rest of the state sits where the
        transport layout keeps the groups that carry no flux. Reading the
        transported tensor through the state's view would take the first
        component of the stress for the first internal variable.
        """
        shared = self.transportStateExtent()
        internal = self.transportInternalOffset()
        carried = self.numQuantities() - shared

        for target in targets:
            prefix = generate_kernel_name_prefix(target)
            generator.add(
                f"{prefix}transportToState",
                [
                    self.Q["kp"].subslice("p", 0, shared)
                    <= self.I["kp"].subslice("p", 0, shared),
                    self.Q["kp"].subslice("p", shared, self.numQuantities())
                    <= self.I["kp"].subslice("p", internal, internal + carried),
                ],
                target=target,
            )

    def fusedInterpolationStatements(self, coeffs, extraCoeffs):
        """Both sums, into the tensor a face then reads.

        The columns a face shares with the state come out of the state's
        expansion and its coefficients; the rest out of the expansion
        projected for them and the coefficients of that basis. Which is the
        same pair of sums the serial evaluation performs -- here they land in
        one tensor first, because what follows contracts it as a whole.
        """
        shared = self.transportStateExtent()
        carried = (shared, self.numTransportQuantities())

        state = Accumulate(ops.Add())
        for i, coefficient in enumerate(coeffs):
            state = state + coefficient * self.dQs[i]["lq"].subslice("q", 0, shared)

        rest = Accumulate(ops.Add())
        for i, coefficient in enumerate(extraCoeffs):
            rest = rest + coefficient * self.transportDer[i]["lq"]

        return [
            self.I["lq"].subslice("q", 0, shared) <= state,
            self.I["lq"].subslice("q", *carried) <= rest,
        ]

    def fluxSolverStatements(self, fluxScale, normal):
        """How the constant half of the flux solver is built from a face
        normal. Empty here: it is the flux, so the material writes it."""
        return []

    def addFaceProjection(self, generator, target, prefix):
        """Face-nodal values of the time-integrated state, and the way back.

        The local side reads its own face directly. The neighbour is restricted
        to its face and re-parameterised to ours before being evaluated at the
        nodes, which is the chain LinearCK walks for the neighbouring flux, cut
        short of the lift. Evaluating nodally decouples the two halves: the
        neighbour projection no longer depends on which of our faces it lands
        on, so the family is twelve rather than forty-eight, and the lift that
        does depend on it is four on its own.
        """
        atFace = self.faceTensor("QAtFace", self.numTransportQuantities())
        fromNeighbor = self.faceTensor("QAtFaceNeighbor", self.numTransportQuantities())
        flux = self.faceTensor("fluxAtFace", self.numQuantities())

        generator.addFamily(
            f"{prefix}projectToFace",
            simpleParameterSpace(4),
            lambda i: atFace["kp"]
            <= self.db.V3mTo2nFace[i][self.t("kl")] * self.I["lp"],
            target=target,
        )
        generator.addFamily(
            f"{prefix}projectNeighborToFace",
            simpleParameterSpace(3, 4),
            lambda h, j: fromNeighbor["kp"]
            <= self.db.V2mTo2n[self.t("km")]
            * self.db.fP[h][self.t("mn")]
            * self.db.rT[j][self.t("nl")]
            * self.I["lp"],
            target=target,
        )
        generator.addFamily(
            f"{prefix}faceIntegral",
            simpleParameterSpace(4),
            lambda i: self.Q["kp"]
            <= self.Q["kp"] + self.db.project2nFaceTo3m[i]["kn"] * flux["np"],
            target=target,
        )

        self.QAtFace = atFace
        self.QAtFaceNeighbor = fromNeighbor
        self.fluxAtFace = flux

    def addFaceFlux(self, generator, target, prefix):
        """The numerical flux at the face nodes.

        Empty here: which flux couples two cells follows from the constitutive
        law, so the material fills this in. It runs after
        :meth:`addFaceProjection`, whose tensors it reads.
        """

    def addLocal(self, generator, targets):
        for target in targets:
            prefix = generate_kernel_name_prefix(target)
            generator.add(
                f"{prefix}convertToNodal",
                self.QNodal["lp"] <= self.db.evalAtNodes[self.t("lk")] * self.Q["kp"],
                target=target,
            )
            generator.add(
                f"{prefix}convertToModal",
                self.Q["kp"] <= self.db.projectNodes[self.t("kl")] * self.QNodal["lp"],
                target=target,
            )
            self.addCellIntegral(generator, target, prefix)
            self.addFluxSolver(generator, target, prefix)

    def addNeighbor(self, generator, targets):
        pass

    def recursionPrologue(self, state):
        """Statements the derivative recursion begins with, once per step,
        from the state `state`. None here; a material whose operator varies
        inside a cell forms there what it applies at the points."""
        return []

    def recursionOperand(self, derivative):
        """What the operator of the step (:meth:`starMatrix`) is applied to
        for the next derivative, out of the last one, `derivative`, and the
        statements that form it: the derivative itself here."""
        return [], derivative

    def recursionDerivative(self, operand):
        """The next derivative of the recursion out of `operand`
        (:meth:`recursionOperand`), as statements and the expression that
        sums it: the derivative along each reference direction against the
        operator of that direction (:meth:`starMatrix`), which carries the
        metric of the cell. A cell whose metric varies inside it applies it at
        points instead."""
        derivativeSum = Accumulate(ops.Add())
        for j in range(3):
            derivativeSum += (
                self.db.kDivMT[j][self.t("kl")]
                * operand["lq"]
                * self.starMatrix(j)["qp"]
            )
        return [], derivativeSum

    def addTime(self, generator, targets):
        powers = [Scalar(f"power({i})") for i in range(self.order)]
        for target in targets:
            name_prefix = generate_kernel_name_prefix(target)

            qShape = (
                self.num3DBasisFunctions(),
                self.numQuantities(),
            )
            dQ0 = OptionalDimTensor(
                "dQ(0)",
                self.Q.optName(),
                self.Q.optSize(),
                self.Q.optPos(),
                qShape,
                alignStride=True,
            )
            power = powers[0]

            dQ0True = self.Q if target == "gpu" else dQ0

            derivatives = [dQ0True]

            # The transported tensor is wider than the state and shares its
            # first columns; the stress and the dissipation coefficient are
            # filled where they are computed.
            shared = self.transportStateExtent()

            def state(tensor):
                return tensor["kp"].subslice("p", 0, shared)

            derivativeExpr = [state(self.I) <= power * state(dQ0True)]
            derivativeTaylorExpansion = power * state(dQ0)

            if target == "gpu":
                derivativeExpr += [dQ0["kp"] <= self.Q["kp"]]

            self.dQs = [dQ0]
            derivativeExpr += self.recursionPrologue(dQ0True)

            for i in range(1, self.order):
                power = powers[i]
                derivativeSum = Accumulate(ops.Add())
                if self.sourceMatrix():
                    derivativeSum += derivatives[-1]["kq"] * self.sourceMatrix()["qp"]
                prelude, operand = self.recursionOperand(derivatives[-1])
                derivativeExpr += prelude
                prelude, transported = self.recursionDerivative(operand)
                derivativeExpr += prelude
                derivativeSum += transported

                derivativeSum = DeduceIndices(self.Q["kp"].indices).visit(derivativeSum)
                derivativeSum = EquivalentSparsityPattern().visit(derivativeSum)
                dQ = OptionalDimTensor(
                    "dQ({})".format(i),
                    self.Q.optName(),
                    self.Q.optSize(),
                    self.Q.optPos(),
                    qShape,
                    spp=derivativeSum.eqspp(),
                    alignStride=True,
                )
                self.dQs.append(dQ)

                derivativeExpr += [
                    dQ["kp"] <= derivativeSum,
                    state(self.I) <= state(self.I) + power * state(dQ),
                ]
                derivativeTaylorExpansion += power * state(dQ)

                derivatives.append(dQ)

            derivativeTaylorExpansionExpr = state(self.I) <= derivativeTaylorExpansion
            generator.add(f"{name_prefix}derivative", derivativeExpr, target=target)
            generator.add(
                f"{name_prefix}derivativeTaylorExpansion",
                derivativeTaylorExpansionExpr,
                target=target,
            )

            # The other half of a reconstruction: the columns that are not the
            # state, out of the expansion that was projected for them. The
            # coefficients are of the other basis, and they are scalars
            # because an interval is a property of a cluster and not of a
            # cell.
            #
            # Only the columns that are time integrals go through it. A bound
            # is the largest the step got, and the largest an interval inside
            # that step got is no larger, so an interval reads the same number
            # the step wrote. Weighing it with the length of the interval
            # would hand a face a squared speed scaled by a time, which is not
            # one -- and a face that scales its dissipation with it would then
            # dissipate by the square root of the timestep too little.
            extraPowers = [Scalar(f"extraPower({i})") for i in range(self.order)]
            shared = self.transportStateExtent()
            bound = self.transportBoundColumn()
            total = self.numTransportQuantities()
            # The same two columns, counted from the start of what the
            # expansion carries rather than from the start of the layout.
            derBound = bound - shared
            derTotal = total - shared

            carriedExpansion = Accumulate(ops.Add())
            for i in range(self.order):
                carriedExpansion += extraPowers[i] * self.transportDer[i][
                    "kp"
                ].subslice("p", 0, derBound)
            statements = [self.I["kp"].subslice("p", shared, bound) <= carriedExpansion]
            if bound < total:
                statements += [
                    self.I["kp"].subslice("p", bound, total)
                    <= self.transportDer[0]["kp"].subslice("p", derBound, derTotal)
                ]
            generator.add(
                f"{name_prefix}carriedTaylorExpansion",
                statements,
                target=target,
            )
            for name, variant in self.StepKernels.items():
                self.addStep(generator, target, name_prefix, name, variant)

    # The face traces (see ADERDGBase._configureTraces). A cell writes the
    # trace of what it transports on each of its faces, in its own
    # parametrisation of the face, and the corrector of a face forms the flux
    # of the face from the cell's own trace and the one its neighbour wrote
    # there, read through the reflection of the face: the pair of the face
    # (addFluxSolver), its dissipation scaled with the larger of the two
    # sides' bounds, applied to the two traces and lifted into the cell. The
    # volume term stays in the weak form (damageCellIntegral), so the corrector
    # applies the whole flux of the face, not the flux less the normal flux of
    # the cell's own trace. A face without a neighbour reads a trace of zeros
    # as the neighbour's: its ghost rule is folded into its pair, and the
    # larger of its own bound and zero is its own. A fault face takes no
    # corrector; the fault lifts the flux it imposes (the nodal flux of the
    # dynamic rupture).

    def fusesFaces(self, target):
        """The four faces of a cell in one kernel are not written for the
        corrector of this solver; its device kernels take one face at a time,
        as its host kernels do."""
        return False

    def _configureTraces(self):
        """The traces of the base, and the corrector of a face towards a medium
        of another kind, in the interface variables of the face at its points
        (interfaceflux.py): the pair of a face knows neighbours of this solver
        alone, since the one side of it applies to all that they transport."""
        super()._configureTraces()
        self._configureTraceToFace()
        self.interface = interfaceflux.InterfaceFlux(self)

    def reflectedTraceTemporary(self):
        """Where the corrector keeps the neighbour's trace read through the
        reflection of the face, which it reads three times: twice for the
        bounds of the dissipation and once for the flux."""
        if not hasattr(self, "_traceReflected"):
            self._traceReflected = self.nodalTemporary(
                "traceReflected",
                (self.num2DBasisFunctions(), self.numTransportQuantities()),
            )
        return self._traceReflected

    def traceCorrector(self, face, ownTrace=None, neighborTrace=None, operands=None):
        """What the corrector of one face adds to the state: the pair of the
        face applied to the cell's own trace and to the neighbour's, read
        through the reflection of the face (reflectedTrace), lifted into the
        cell. The bounds of the reflected trace are those of the neighbour:
        they are constants on the face, which the reflection keeps."""
        if operands:
            raise ValueError("the corrector of this solver takes one face at a time")
        own = self.faceTrace if ownTrace is None else ownTrace
        neighbor = self.faceTraceNeighbor if neighborTrace is None else neighborTrace
        reflected = self.definedOnce(self.reflectedTraceTemporary())
        plus = self.definedOnce(self.fluxPlus)
        minus = self.definedOnce(self.fluxMinus)
        product = self.definedOnce(self.traceProduct)
        target = self.extendedQTensor()
        return [
            reflected["mq"] <= self.reflectedTrace(neighbor),
            plus["qp"] <= self.fluxConstant["qp"] + self.dissipation(own, reflected),
            minus["qp"] <= self.fluxConstant["qp"] - self.dissipation(own, reflected),
            product["mp"] <= own["mq"] * plus["qp"] + reflected["mq"] * minus["qp"],
            target["kp"]
            <= target["kp"] + self.traceLift[face][self.t("km")] * product["mp"],
        ]

    def faceDerivativeTraces(self):
        """What a cell writes on a face whose neighbour evaluates it over an
        interval of its own: the traces of the time derivatives of its state,
        in the columns the transported tensor shares with the state; the
        traces of the coefficients of the expansion of what it carries beyond
        its state, in theirs; and the trace of the bounds of the step, which
        an interval inside the step reads unscaled (see carriedTaylorExpansion).
        All as wide as the transported tensor, each with the columns it fills,
        so that their sum over an interval is one expression
        (faceTraceAtTime)."""
        if not hasattr(self, "_faceDerivatives"):
            modes = self.num2DBasisFunctions()
            total = self.numTransportQuantities()
            shared = self.transportStateExtent()
            bound = self.transportBoundColumn()
            last = bound + self.transportBoundCount()

            def columns(name, start, stop, rows=modes):
                pattern = np.zeros((modes, total), dtype=bool)
                pattern[:rows, start:stop] = True
                return OptionalDimTensor(
                    name,
                    self.Q.optName(),
                    self.Q.optSize(),
                    self.Q.optPos(),
                    (modes, total),
                    spp=pattern,
                )

            # The trace of a time derivative of the state has the face modes
            # its derivative reaches, as for a linear solver (see
            # ADERDGBase.faceDerivativeTraces): a member stated with more would
            # be written only where its trace reaches -- on the host with zeros
            # beyond, on the device not at all -- and read in full.
            def reached(k):
                if self.derivativesByDegree() and k > 0:
                    return modes
                return self._traceModesOf(self.dQs[k])

            members = [
                columns(f"faceDerivatives({k})", 0, shared, reached(k))
                for k in range(self.order)
            ]
            members += [
                columns(f"faceDerivatives({self.order + k})", shared, bound)
                for k in range(self.order)
            ]
            # the bounds are one number per cell, a constant on the face
            constant = 1 if self.basis.hierarchical else modes
            members.append(
                columns(f"faceDerivatives({2 * self.order})", bound, last, constant)
            )
            if last < total:
                raise ValueError(
                    "the bounds are the last columns of the transported tensor"
                )
            self._faceDerivatives = members
        return self._faceDerivatives

    def faceDerivativeStatements(self, face):
        """The traces of faceDerivativeTraces on one face, in the cell's own
        parametrisation of the face."""
        shared = self.transportStateExtent()
        bound = self.transportBoundColumn()
        last = bound + self.transportBoundCount()
        derBound = bound - shared
        derLast = last - shared
        matrix = self.traceMatrix[face][self.t("ml")]
        traces = self.faceDerivativeTraces()
        statements = []
        for k, derivative in enumerate(self.dQs):
            statements.append(
                traces[k]["mq"].subslice("q", 0, shared)
                <= matrix * derivative["lq"].subslice("q", 0, shared)
            )
        for k, carried in enumerate(self.transportDer):
            statements.append(
                traces[self.order + k]["mq"].subslice("q", shared, bound)
                <= matrix * carried["lq"].subslice("q", 0, derBound)
            )
        statements.append(
            traces[2 * self.order]["mq"].subslice("q", bound, last)
            <= matrix * self.transportDer[0]["lq"].subslice("q", derBound, derLast)
        )
        return statements

    def faceTraceAtTime(self, coefficients, extraCoefficients=None):
        """The trace of what the cell transports over an interval, from the
        traces of faceDerivativeTraces: the state with the scalars of its
        basis, what it carries beyond it with those of the other one
        (`extraCoefficients`), and the bounds as they are."""
        if extraCoefficients is None:
            raise ValueError("this solver evaluates two expansions in two bases")
        traces = self.faceDerivativeTraces()
        expansion = traces[2 * self.order]["mq"]
        for k in range(self.order):
            expansion = expansion + coefficients[k] * traces[k]["mq"]
            expansion = expansion + extraCoefficients[k] * traces[self.order + k]["mq"]
        return expansion

    def faceDerivativesAtTimeStatements(self):
        """The trace over an interval into the trace a corrector reads as the
        neighbour's, with the scalars power(k) of the state's basis and
        extraPower(k) of the other one."""
        powers = [Scalar(f"power({k})") for k in range(self.order)]
        extraPowers = [Scalar(f"extraPower({k})") for k in range(self.order)]
        return [
            self.faceTraceNeighbor["mq"] <= self.faceTraceAtTime(powers, extraPowers)
        ]

    def accumulateTraceStatements(self, accumulated, trace):
        """How the trace of one step folds into what a coarser neighbour reads:
        a sum, except for the bounds, which are a maximum (see
        accumulateStatements)."""
        bound = self.transportBoundColumn()
        last = bound + self.transportBoundCount()
        total = self.numTransportQuantities()
        statements = []
        if bound > 0:
            statements.append(
                accumulated["mc"].subslice("c", 0, bound)
                <= accumulated["mc"].subslice("c", 0, bound)
                + trace["mc"].subslice("c", 0, bound)
            )
        statements.append(
            accumulated["mc"].subslice("c", bound, last)
            <= yf.maximum(
                accumulated["mc"].subslice("c", bound, last),
                trace["mc"].subslice("c", bound, last),
            )
        )
        if last < total:
            statements.append(
                accumulated["mc"].subslice("c", last, total)
                <= accumulated["mc"].subslice("c", last, total)
                + trace["mc"].subslice("c", last, total)
            )
        return statements

    def addTraces(self, generator, targets):
        """The kernels of the face traces of the base, the accumulation of the
        trace of a step into the buffer of a coarser neighbour
        (accumulateFaceTrace), which is not a plain sum here, and what a cell at
        rest transports (backgroundTransport)."""
        super().addTraces(generator, targets)
        self.addBackgroundTransport(generator)
        accumulated = OptionalDimTensor(
            "faceTraceAccumulated",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (self.num2DBasisFunctions(), self.numTransportQuantities()),
        )
        for target in targets:
            prefix = generate_kernel_name_prefix(target)
            generator.add(
                f"{prefix}accumulateFaceTrace",
                self.accumulateTraceStatements(accumulated, self.faceTrace),
                target=target,
            )

    def addBackgroundTransport(self, generator):
        """What a cell transports per unit of time where nothing moves in it: the
        stress of its initial strain, `backgroundNodal` at the nodes the step
        evaluates its response at, projected as the step projects its stress.
        The columns besides the stress are left as they are (zero). The setup of
        a face towards another material reads the trace of it, so that the face
        takes off exactly what the cell writes there (see
        configboundary.carries_background)."""
        background = self.nodalTensor("backgroundNodal", 6)
        generator.add(
            "backgroundTransport",
            self.I["kc"].subslice("c", *self.transportGroupSlice("sigma"))
            <= self.db.projectNodes[self.t("kl")] * background["lc"],
            target="cpu",
        )

    def add_include_tensors(self, include_tensors):
        super().add_include_tensors(include_tensors)
        include_tensors.add(self.db.nodes2D)
        # A cell stores the pair of a face and the C++ sizes those arrays with
        # it. No kernel of this solver takes it as an argument -- each half
        # assembles what it applies -- so nothing would pull it in by use.
        include_tensors.add(self.AplusT)
        include_tensors.add(self.AminusT)
        # and the two halves of the dissipation, which the host writes into them, also where a
        # corrector forms the flux of a face at its points instead (a cell that may be curved)
        include_tensors.add(self.fluxDissipation)
        include_tensors.add(self.fluxDissipationShear)

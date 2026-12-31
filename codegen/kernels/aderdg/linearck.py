# SPDX-FileCopyrightText: 2019 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff

"""The solver for linear equations: a predictor after Cauchy and Kovalevskaya, for
materials without a stiff source term."""

import numpy as np
from kernels import material
from kernels.basis import count
from kernels.common import cold_kernel_attrs, generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from yateto import Scalar, ops, simpleParameterSpace
from yateto.ast.node import Accumulate
from yateto.ast.transformer import DeduceIndices, EquivalentSparsityPattern

from .aderdg import SUBSTEPS_OF_KERNELS, ADERDGBase


class LinearCK(ADERDGBase):
    """The predictor writes the derivatives in time as derivatives in space, one order
    after the other, and sums up the Taylor series."""

    def name(self):
        return "linearck"

    def sourceMatrix(self):
        """The matrix of the source term, or None if the equation has none."""
        return None

    def chainDropsDegree(self):
        """A constant operator without a source term drops a degree with every
        derivative."""
        return not self.nodalMaterial and self.sourceMatrix() is None

    def narrowsDerivatives(self):
        """A constant operator drops a degree with every derivative, so its
        k-th time derivative has the degree order - 1 - k. One that varies
        inside the cell raises the degree again, by as much as it varies. The
        field is accurate to the order of the scheme and its k-th derivative
        to k orders less, which the degree order - 1 - k resolves already: the
        modes above it are of the size of that error, and in the predictor
        they come with the k-th power of the time step, which brings them to
        the order of the scheme. Where the build asks for it
        (MATERIAL_NARROW_DERIVATIVES), the k-th derivative keeps the modes up
        to that degree, projected onto those alone.

        A source term keeps the degree of what it acts on, and its derivatives
        then have every mode even where the operator is constant, so a solver
        with one keeps them all."""
        return (
            self.nodalMaterial
            and self.narrowDerivatives
            and self.sourceMatrix() is None
        )

    def fusesVolume(self, target):
        """Whether the predictor of a target hands the corrector its volume term
        (LocalTmp::volumeFused), so that the volume kernel only adds it: on the
        host, where the derivative chain forms it (chainFormsVolume). The
        device has no volume kernel (predictorAppliesVolume)."""
        return target == "cpu" and self.chainFormsVolume()

    def chainFormsVolume(self):
        """Whether the derivative chain forms the volume term of the corrector
        as well.

        The volume term is the operator applied to the time integral of the
        predictor, the sum of power(k) A dQ(k), projected onto every mode. The
        chain forms A dQ(k) at the sample points for every k but the last, and
        projects it onto the modes the next derivative keeps. Where the chain
        narrows, the last derivative is constant and A dQ(last) vanishes, so the
        products the chain forms are all the volume term needs: summed at the
        points with the weights of the time integral and projected once onto
        every mode, they are the volume term, and the time integral is not read
        at the points again. The host hands the result from the predictor to
        the corrector of the same cell (LocalTmp::volumeFused); the device adds
        it to the field in the predictor (predictorAppliesVolume).

        Where the operator is one per cell and there is no source term
        (chainDropsDegree), every derivative the chain forms is exact: A dQ(k)
        is dQ(k + 1), and the volume term is the sum of power(k) dQ(k + 1), the
        time integral of the time derivative -- the Taylor expansion at the end
        of the step less the field at its start.

        A cell that may be curved takes another form of the volume term, which
        no chain forms (addSplitVolume)."""
        return not self.curvilinear and (
            self.narrowsDerivatives() or self.chainDropsDegree()
        )

    def predictorKeepsDerivatives(self, target):
        """Whether the predictor of a target has a second member that keeps the
        time derivatives as temporaries, for the cells whose derivatives nobody
        reads: where the temporaries of a kernel cost no traffic to the memory.
        On the host, they lie on its stack. On a device, TensorForge keeps them
        on the chip; the old interface (gemmforge and chainforge) puts them into
        the memory of the device, where a member of their own gains nothing. The
        members run over some cells of a layer each, given by their numbers
        (overCells), which is up to the code generator as well."""
        return target == "cpu" or self.kwargs.get("own_addressing", False)

    def volumeStatements(self):
        """The volume term, applied to the time integral and added to the
        field: a step of the chain (volumeDerivatives) and the source term,
        which a cell carries as one matrix where its material does not vary and
        puts together at its sample points where it does. The operators are the
        ones the chain applies, assembled by starAssembly. A predictor that
        applies the volume term (predictorAppliesVolume) adds these where its
        chain does not form the term (chainFormsVolume)."""
        if self.nodalMaterial:
            volumeUpdate = self.fieldUpdate("volumeUpdate", self.numQuantities())
            statements = self.nodalApply(self.I, volumeUpdate, self.volumeDerivatives())
            statements += [self.Q["kp"] <= self.Q["kp"] + volumeUpdate["kp"]]
            return statements + self.sourceTerm(self.I, self.Q)
        statements, terms = self.modalDerivative(self.I)
        volumeSum = self.Q["kp"]
        for term in terms:
            volumeSum += term
        if self.sourceMatrix() is not None:
            volumeSum += self.I["kq"] * self.sourceMatrix()["qp"]
        return statements + [self.Q["kp"] <= volumeSum]

    def chainVolume(self, target, first, derivatives, powers, volumeAtPoints):
        """target = first (where there is one) + the volume term the chain
        forms (chainFormsVolume): the sum at the points projected onto every
        mode where the chain narrows, and the time integral of the time
        derivative, power(k - 1) dQ(k) summed, where it drops a degree with
        every derivative -- by Horner's scheme where the derivatives are kept in
        the bases of their degrees.

        The terms of the sum come together before they are added to `first`. In
        single precision, the later ones lie below the last place of the field:
        added to it one by one they would be lost in every step, and the waves
        would lose 1e-8 of their size with them."""
        if self.nodalMaterial:
            projected = self.operatorProject["kn"] * volumeAtPoints["np"]
            return [target["kp"] <= (projected if first is None else first + projected)]
        shifted = [None] + powers[:-1]
        if self.derivativesByDegree():
            return self.hornerTaylor(target, first, derivatives, shifted, "volumeSum")
        volumeSum = None
        for k in range(1, len(derivatives)):
            term = shifted[k] * derivatives[k]["kp"]
            volumeSum = term if volumeSum is None else volumeSum + term
        if first is None:
            return [target["kp"] <= volumeSum]
        update = self.definedOnce(
            self.fieldUpdate("volumeUpdate", self.numQuantities())
        )
        return [update["kp"] <= volumeSum, target["kp"] <= first + update["kp"]]

    def volumeFused(self):
        """The volume term the predictor hands to the corrector, and the sum at
        the points the chain projects it from; see fusesVolume."""
        if not hasattr(self, "_volumeFused"):
            self._volumeFused = OptionalDimTensor(
                "volumeFused",
                self.Q.optName(),
                self.Q.optSize(),
                self.Q.optPos(),
                (self.num3DBasisFunctions(), self.numQuantities()),
                alignStride=True,
            )
            # the chain of a varying operator sums its products at the points
            self._volumeAtPoints = (
                self.nodalTemporary("volumeAtPoints", self.nodalProductShape)
                if self.nodalMaterial
                else None
            )
        return self._volumeFused, self._volumeAtPoints

    def derivativeModes(self, k):
        """How many modes the k-th time derivative of the predictor keeps where
        the operator varies inside the cell, see narrowsDerivatives: in a
        hierarchical basis the ones up to its degree, in another one all of
        them, since the polynomials of a lower degree have entries in every
        function of the cell there."""
        if not self.narrowsDerivatives() or not self.basis.hierarchical:
            return self.num3DBasisFunctions()
        degrees = self.order - k
        return degrees * (degrees + 1) * (degrees + 2) // 6

    def derivativeProjection(self, k):
        """The projection the k-th time derivative of the predictor comes back
        with: onto the polynomials of the degree it keeps, in the basis of the
        cell (material.projectionOntoDegree)."""
        if not self.narrowsDerivatives():
            return self.operatorProject
        # one tensor per member, however many targets ask for it
        if not hasattr(self, "_derivativeProjections"):
            self._derivativeProjections = {}
        if k not in self._derivativeProjections:
            self._derivativeProjections[k] = material.projectionOntoDegree(
                self._matricesDir,
                self,
                self.materialPoints,
                self.order - 1 - k,
                f"derivativeProject({k})",
            )
        return self._derivativeProjections[k]

    def derivativePattern(self, k):
        """Where the k-th time derivative of the predictor has entries where the
        operator varies inside the cell: the modes it keeps, every quantity.
        None where it keeps every mode."""
        modes = self.derivativeModes(k)
        if modes == self.num3DBasisFunctions():
            return None
        rows = self.Q.insertOptDim((slice(0, modes), slice(None)), (slice(None),))
        pattern = np.zeros(self.Q.shape(), dtype=bool)
        pattern[rows] = True
        return pattern

    def extendedQTensor(self):
        return self.Q

    def numExtendedQuantities(self):
        return self.numQuantities()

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

    def addLocal(self, generator, targets):
        self.addSplitVolume(generator, targets, lambda: self.sourceTerm(self.I, self.Q))

        for target in targets:
            name_prefix = generate_kernel_name_prefix(target)
            if target == "cpu":
                # the device has none: its predictor applies the volume term
                # (predictorAppliesVolume), or a kernel of its own does where a
                # cell may be curved (addSplitVolume)
                if self.fusesVolume(target):
                    # the derivative kernel formed the volume term already
                    volumeFused, _ = self.volumeFused()
                    volumeExpr = [self.Q["kp"] <= self.Q["kp"] + volumeFused["kp"]]
                else:
                    volumeExpr = self.starAssembly() + self.volumeStatements()
                generator.add(f"{name_prefix}volume", volumeExpr, target=target)

            localFluxNodalPrefetch = lambda i: (
                self.I if i == 0 else (self.Q if i == 1 else None)
            )
            with self.singleDefinitions(target == "gpu"):
                generator.addFamily(
                    f"{name_prefix}localFluxNodal",
                    simpleParameterSpace(4),
                    self.prescribedStateFlux,
                    localFluxNodalPrefetch,
                    target=target,
                )

    def addNeighbor(self, generator, targets):
        if self.weightAdjustable():
            # the end of the neighbour phase, where a cell that lifts its fluxes
            # without material has them all (see _configureWeightAdjust)
            generator.add(
                "weightAdjust",
                self.weightAdjust(self.fluxBuffer, self.Q),
                target="cpu",
            )
            if "gpu" in targets:
                # a device kernel writes each temporary once, see
                # singleDefinitions
                with self.singleDefinitions():
                    generator.add(
                        "gpu_weightAdjust",
                        self.weightAdjust(self.fluxBuffer, self.Q),
                        target="gpu",
                    )

    def predictor(self, target, powers, written, field=None, outputs=None):
        """The predictor of a target: the statements that form the time
        derivatives dQ of a cell and, interleaved with them or by Horner's scheme
        at the end (derivativesByDegree), their Taylor expansion, the time
        integral I; and what of the volume term comes with them (fusesVolume,
        predictorAppliesVolume). Returned along with the tensors of the
        derivatives.

        The first `written` derivatives leave the kernel, and the others are
        temporaries of it, for the cells whose derivatives nobody reads
        (needsDerivatives in the C++ code). `field` is a temporary that takes the
        place of the field at the start of the step (joinedStep). `outputs` makes
        the statements of what else the kernel writes from the derivatives: they
        come once these and the time integral are there, and before the field
        changes, which is the first derivative (predictorWithSubsteps)."""
        qShape = (
            self.num3DBasisFunctions(),
            self.numQuantities(),
        )

        def derivativeTensor(k, spp):
            return OptionalDimTensor(
                f"dQ({k})",
                self.Q.optName(),
                self.Q.optSize(),
                self.Q.optPos(),
                qShape,
                spp=spp,
                alignStride=True,
                temporary=k > 0 and k >= written,
            )

        dQ0 = derivativeTensor(0, None)

        # the device reads the field as it is, and copies it into dQ(0) only
        # where it writes the derivatives
        onDevice = target == "gpu"
        dQ0True = field or (self.Q if onDevice else dQ0)

        derivatives = [dQ0True]
        dQs = [dQ0]

        # derivatives in the bases of their degrees, summed by Horner's
        # scheme once the chain is done (derivativesByDegree); else
        # the Taylor expansion is interleaved with the chain
        byDegree = self.derivativesByDegree()

        statements = self.starAssembly()
        if not byDegree:
            statements += [self.I["kp"] <= powers[0] * dQ0True["kp"]]

        if onDevice and written > 0:
            statements += [dQ0["kp"] <= dQ0True["kp"]]

        fused = self.chainFormsVolume()
        volumeFused, volumeAtPoints = self.volumeFused() if fused else (None, None)

        for i in range(1, self.order):
            power = powers[i]
            if self.nodalMaterial:
                # The operator varies inside the cell, so the degree of
                # a derivative is what the build lets it keep, not what
                # the generator can deduce (narrowsDerivatives).
                dQ = derivativeTensor(i, self.derivativePattern(i))
                # the product at the points enters the volume term
                # with the weight of the derivative it is formed from
                statements += self.nodalApply(
                    derivatives[-1],
                    dQ,
                    self.db.kDivMT,
                    project=self.derivativeProjection(i),
                    pointSum=(
                        (volumeAtPoints, powers[i - 1], i == 1) if fused else None
                    ),
                )
                statements += self.sourceTerm(derivatives[-1], dQ)
                statements += [self.I["kp"] <= self.I["kp"] + power * dQ["kp"]]
            elif byDegree:
                # derivative i in the basis of its degree, from the one
                # before, of one degree more (derivativesByDegree)
                degree = self.order - i
                dQ = derivativeTensor(i, self.leadingRows(count(degree - 1)))
                derivativeSum = None
                for j in range(3):
                    term = (
                        self.derivativeOfDegree(degree, j)[self.t("kl")]
                        * derivatives[-1]["lq"]
                        * self.starMatrix(j)["qp"]
                    )
                    derivativeSum = (
                        term if derivativeSum is None else derivativeSum + term
                    )
                statements += [dQ["kp"] <= derivativeSum]
            else:
                lowerStatements, terms = self.modalDerivative(derivatives[-1])
                derivativeSum = Accumulate(ops.Add())
                if self.sourceMatrix():
                    derivativeSum += derivatives[-1]["kq"] * self.sourceMatrix()["qp"]
                for term in terms:
                    derivativeSum += term

                derivativeSum = DeduceIndices(self.Q["kp"].indices).visit(derivativeSum)
                derivativeSum = EquivalentSparsityPattern().visit(derivativeSum)
                dQ = derivativeTensor(i, derivativeSum.eqspp())

                # for now, we interleave derivative
                # and derivativeTaylorExpansion kernels.
                statements += lowerStatements + [
                    dQ["kp"] <= derivativeSum,
                    self.I["kp"] <= self.I["kp"] + power * dQ["kp"],
                ]
            derivatives.append(dQ)
            dQs.append(dQ)

        if fused and not self.predictorAppliesVolume(target):
            # into the buffer the host hands its corrector
            statements += self.chainVolume(
                volumeFused, None, derivatives, powers, volumeAtPoints
            )

        if byDegree:
            statements += self.hornerTaylor(
                self.I,
                powers[0] * dQ0True["kp"],
                derivatives,
                powers,
                "taylorSum",
            )

        if outputs is not None:
            statements += outputs(derivatives)

        if self.predictorAppliesVolume(target):
            # into the field, last: the chain reads the field as its
            # first derivative
            if not fused:
                statements += self.volumeStatements()
            elif field is None:
                statements += self.chainVolume(
                    self.Q, self.Q["kp"], derivatives, powers, volumeAtPoints
                )
            else:
                # (where the kernel has read the field before, TensorForge
                # writes it as a sum of products and then what is added to it)
                statements += self.chainVolume(
                    self.Q, None, derivatives, powers, volumeAtPoints
                )
                statements += [self.Q["kp"] <= self.Q["kp"] + field["kp"]]

        return statements, dQs

    def joinsSteps(self, target):
        """See the base class. On the device, where the corrector and the
        predictor are kernels over many cells each, which read and write the
        field on their own; where the code generator keeps the temporaries of a
        kernel on the chip (predictorKeepsDerivatives); and where the four faces
        lift into the field, which the predictor starts from, as they are:
        without a weight to come (weightAdjustable), and without a further
        corrector for some cells (ownTraceFluxes)."""
        return (
            target == "gpu"
            and self.fusesFaces(target)
            and self.predictorKeepsDerivatives(target)
            and self.predictorAppliesVolume(target)
            and self.chainFormsVolume()
            and not self.nodalMaterial
            and not self.ownTraceFluxes()
            and self.extendedQTensor() is self.Q
        )

    def joinedStep(self, target, powers, written):
        """The correctors of the four faces of a cell, and the predictor of its
        next step, as one kernel. The field the faces leave stays on the chip: the
        kernel reads the field of the last step, and writes the one that waits
        for the faces of the next. For `written`, see predictor; the first
        derivative is the corrected field itself, for whoever works on it
        although the prediction is done. In a build with factorsFlux, the
        correctors take the flux from the numbers of the waves: the few cells
        without such numbers keep the two kernels."""
        corrected = OptionalDimTensor(
            "correctedField",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (self.num3DBasisFunctions(), self.numQuantities()),
            alignStride=True,
            temporary=True,
        )
        correctors = self.faceCorrectorsStatements(
            into=corrected, numbers=self.waveFlux is not None
        )
        prediction, dQs = self.predictor(target, powers, written, field=corrected)
        return correctors + prediction, dQs + self.faceCorrectorTables()

    def padsOutputs(self):
        """See the base class: where the code generator of the device makes use of
        it (padded_outputs). Several simulations fill whole blocks as it is."""
        return (
            bool(self.kwargs.get("padded_outputs", False))
            and self.fusesFaces("gpu")
            and self.multipleSimulations == 1
        )

    def predictorWithSubsteps(self, powers, count):
        """The predictor of a cell on the device that keeps the derivatives, along
        with the time integrals over each of `count` steps of a neighbour
        (substepIntegralsStatements), with these."""
        statements, dQs = self.predictor(
            "gpu",
            powers,
            0,
            outputs=lambda derivatives: self.substepIntegralsStatements(
                derivatives, count
            ),
        )
        return statements, dQs + self.substepIntegrals[:count]

    def addTime(self, generator, targets):
        powers = [Scalar(f"power({i})") for i in range(self.order)]
        for target in targets:
            name_prefix = generate_kernel_name_prefix(target)
            # a device writes each temporary once, and has no room for the
            # operator of a curved cell at all of its points
            onDevice = target == "gpu"
            with (
                self.singleDefinitions(onDevice),
                self.factoredOperator(onDevice and self.curvilinear),
            ):
                # member 0 writes the derivatives, for whoever reads them;
                # member 1 leaves the time integral only; and where a neighbour
                # may read those over each of its own steps, further members
                # leave these along with it
                members = [self.predictor(target, powers, self.order)]
                self.dQs = members[0][1]
                if self.predictorKeepsDerivatives(target):
                    members.append(self.predictor(target, powers, 0))
                    if self.readsIntegrals():
                        members += [
                            self.predictorWithSubsteps(powers, count)
                            for count in SUBSTEPS_OF_KERNELS
                        ]
                generator.addFamily(
                    f"{name_prefix}derivative",
                    simpleParameterSpace(len(members)),
                    # (a cell that writes its derivatives has a place for them,
                    # but not every cell of a layer has one)
                    lambda i: self.overCells(target, *members[i]),
                    target=target,
                )
                if self.joinsSteps(target):
                    # with the members of the predictor
                    steps = [
                        self.joinedStep(target, powers, written)
                        for written in (self.order, 0)
                    ]
                    generator.addFamily(
                        f"{name_prefix}joinedStep",
                        simpleParameterSpace(len(steps)),
                        lambda i: self.overCells(target, *steps[i]),
                        target=target,
                    )
                generator.add(
                    f"{name_prefix}derivativeTaylorExpansion",
                    self.taylorSum(self.I, powers, self.dQs, "taylorExpansion"),
                    target=target,
                )

    def add_include_tensors(self, include_tensors):
        super().add_include_tensors(include_tensors)
        include_tensors.add(self.db.nodes2D)

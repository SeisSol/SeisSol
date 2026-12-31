# SPDX-FileCopyrightText: 2016 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff

"""The solver for attenuating media that keeps the relaxation mechanisms in a tensor of
their own."""

import numpy as np
from kernels.common import cold_kernel_attrs, generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from kernels.quantities import layout, total_extent
from yateto import Scalar, Tensor, ops, simpleParameterSpace
from yateto.ast.node import Accumulate
from yateto.input import parseJSONMatrixFile
from yateto.memory import CSCMemoryLayout

from .aderdg import ADERDGBase


class LinearCKAnelastic(ADERDGBase):
    """As LinearCK, but the anelastic quantities have a dimension for the mechanisms.

    The waves only see one set of anelastic quantities. The volume integral and the
    fluxes compute its change once (Qext), and every mechanism then takes it with its
    own relaxation frequency. So a mechanism costs little.
    """

    def __init__(
        self,
        order,
        multipleSimulations,
        matricesDir,
        memLayout,
        numMechanisms,
        **kwargs,
    ):
        super().__init__(order, multipleSimulations, matricesDir)

        self.numMechanisms = numMechanisms

        self._qShapeExtended = (
            self.num3DBasisFunctions(),
            self.numExtendedQuantities(),
        )
        self._qShapeAnelastic = (
            self.num3DBasisFunctions(),
            self.numAnelasticQuantities(),
            self.numMechanisms,
        )
        self.Qext = OptionalDimTensor(
            "Qext",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            self._qShapeExtended,
            alignStride=True,
        )
        self.Qane = OptionalDimTensor(
            "Qane",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            self._qShapeAnelastic,
            alignStride=True,
        )
        self.Iane = OptionalDimTensor(
            "Iane",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            self._qShapeAnelastic,
            alignStride=True,
        )

        self.E = Tensor(
            "E",
            (
                self.numAnelasticQuantities(),
                self.numMechanisms,
                self.numQuantities(),
            ),
        )
        self.w = Tensor("w", (self.numMechanisms,))

        self.W = Tensor(
            "W",
            (self.numMechanisms, self.numMechanisms),
            spp=np.eye(self.numMechanisms, dtype=bool),
            memoryLayoutClass=CSCMemoryLayout,
        )

        self.db.update(
            parseJSONMatrixFile(
                "{}/nodal/nodalBoundary_matrices_{}.json".format(
                    matricesDir, self.order
                ),
                {},
                alignStride=self.alignStride,
                transpose=self.transpose,
                namespace="nodal",
            )
        )

        self.kwargs = kwargs

    def extendedBlocks(self):
        """The face rotation sees one anelastic block, not one per mechanism:
        this solver keeps the mechanism index as a separate tensor dimension."""
        return layout(self.primaryGroups(), self.mechanismGroups(), 1)

    def inverseRotationBlocks(self):
        return layout(self.primaryGroups())

    def numAnelasticQuantities(self):
        """The number of anelastic quantities of one mechanism."""
        return total_extent(layout(self.mechanismGroups()))

    def anelasticSource(self, source, target):
        """The relaxation added to a target, in whichever shape this build
        forms it: from the tensor a cell carries, or from the scalars it
        carries at the sample points."""
        if self.sourceCoefficientCount() == 0:
            return [target["kp"] <= target["kp"] + source["kqm"] * self.E["qmp"]]
        return self.nodalSource(source, target, "nqm")

    def sourceStructurePrototype(self):
        """The relaxation, which this solver keeps in a tensor of its own with
        the mechanism as a dimension."""
        return self.E

    def numExtendedQuantities(self):
        """Return the number of quantities for fused computation of elastic and anelastic update."""
        return self.numQuantities() + self.numAnelasticQuantities()

    def numFullQuantities(self):
        """Return the number of quantities when unrolling anelastic tensor into a matrix."""
        return self.numQuantities() + self.numMechanisms * self.numAnelasticQuantities()

    def extendedQTensor(self):
        return self.Qext

    def name(self):
        return "linearckanelastic"

    def addInit(self, generator):
        super().addInit(generator)

        selectElaFullSpp = np.zeros((self.numFullQuantities(), self.numQuantities()))
        selectElaFullSpp[0 : self.numQuantities(), 0 : self.numQuantities()] = np.eye(
            self.numQuantities()
        )
        selectElaFull = Tensor(
            "selectElaFull",
            (self.numFullQuantities(), self.numQuantities()),
            selectElaFullSpp,
            CSCMemoryLayout,
        )

        selectAneFullSpp = np.zeros(
            (
                self.numFullQuantities(),
                self.numAnelasticQuantities(),
                self.numMechanisms,
            )
        )
        for mech in range(self.numMechanisms):
            q1 = self.numQuantities() + mech * self.numAnelasticQuantities()
            q2 = q1 + self.numAnelasticQuantities()
            selectAneFullSpp[q1:q2, :, mech] = np.eye(self.numAnelasticQuantities())
        selectAneFull = Tensor(
            "selectAneFull",
            (
                self.numFullQuantities(),
                self.numAnelasticQuantities(),
                self.numMechanisms,
            ),
            selectAneFullSpp,
        )

        iniShape = (
            self.num3DQuadraturePoints(),
            self.numFullQuantities(),
        )
        iniCond = OptionalDimTensor(
            "iniCond",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            iniShape,
            alignStride=True,
        )
        dofsShape = (
            self.num3DQuadraturePoints(),
            self.numQuantities(),
        )
        widening = self.widening()
        dofsQP = OptionalDimTensor(
            "dofsQP",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            dofsShape,
            alignStride=True,
            datatype=widening.datatype,
        )

        projectIniCondEla = (
            self.Q["kp"]
            <= self.db.projectQP[self.t("kl")] * iniCond["lq"] * selectElaFull["qp"]
        )
        projectIniCondAne = (
            self.Qane["kpm"]
            <= self.db.projectQP[self.t("kl")] * iniCond["lq"] * selectAneFull["qpm"]
        )
        generator.add(
            "projectIniCond",
            [projectIniCondEla, projectIniCondAne],
            attrs=cold_kernel_attrs(),
        )
        generator.add(
            "evalAtQP",
            dofsQP["kp"]
            <= widening.constant(self.db.evalAtQP)[self.t("kl")]
            * widening.term(self.Q["lp"]),
            attrs=cold_kernel_attrs(),
        )
        # the anelastic variables at the same points, which the energies of a
        # material varying inside the cell are integrated at
        dofsAneQP = OptionalDimTensor(
            "dofsAneQP",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (
                self.num3DQuadraturePoints(),
                self.numAnelasticQuantities(),
                self.numMechanisms,
            ),
            alignStride=True,
            datatype=widening.datatype,
        )
        generator.add(
            "evalAneAtQP",
            dofsAneQP["kpm"]
            <= widening.constant(self.db.evalAtQP)[self.t("kl")]
            * widening.term(self.Qane["lpm"]),
            attrs=cold_kernel_attrs(),
        )

        self.addAnelasticEnergyProducts(generator)

    def addAnelasticEnergyProducts(self, generator):
        """Mass-matrix moments involving the anelastic variables.

        The viscoelastic energies are quadratic forms in the combined state
        z = (sigma, vartheta^(1..L)). ADERDGBase.addEnergyProducts already covers
        the sigma-sigma block via momentQQCompute; these two add the remaining ones:

          momentQaneQane[I,J,m,n]  == \\int_{T_ref} Qane_{I,m} Qane_{J,n}
          momentQQane[I,J,m]  == \\int_{T_ref} Q_I Qane_{J,m}

        Cross-mechanism terms (m != n) are needed: the relaxed strain is
        eps = C_r^-1 (sigma - sum_l D^(l) Qane^(l) / omega_l), so squaring it
        couples every pair of mechanisms.

        Both are quadratic in an OptionalDimTensor, i.e. they rely on yateto
        handling the fused-simulation index as a batch index. They are in double
        precision, as the moments of the unknowns are.
        """
        widening = self.widening()
        M3 = widening.constant(self.db.M3)
        Q, copyQ = widening.copy(self.Q)
        Qane, copyQane = widening.copy(self.Qane)

        momentQaneQane = OptionalDimTensor(
            "momentQaneQane",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (
                self.numAnelasticQuantities(),
                self.numAnelasticQuantities(),
                self.numMechanisms,
                self.numMechanisms,
            ),
            datatype=widening.datatype,
        )
        generator.add(
            "momentQaneQaneCompute",
            copyQane + [momentQaneQane["IJmn"] <= M3["ij"] * Qane["iIm"] * Qane["jJn"]],
            attrs=cold_kernel_attrs(),
        )

        momentQQane = OptionalDimTensor(
            "momentQQane",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (
                self.numQuantities(),
                self.numAnelasticQuantities(),
                self.numMechanisms,
            ),
            datatype=widening.datatype,
        )
        generator.add(
            "momentQQaneCompute",
            copyQ + copyQane + [momentQQane["IJm"] <= M3["ij"] * Q["iI"] * Qane["jJm"]],
            attrs=cold_kernel_attrs(),
        )

    def volumeStatements(self):
        """The volume term, a step of the chain (volumeDerivatives) applied to
        the time integral, into the extended field, which the local kernel
        hands on to the field and the memory variables together with the
        fluxes of the faces. The operators are the ones the chain applies,
        assembled by starAssembly. A predictor that applies the volume term
        (predictorAppliesVolume) writes it there itself; nothing on the device
        uses the extended field between the predictor and the local kernel but
        the fluxes of the faces, which add to it."""
        if self.nodalMaterial:
            return self.nodalApply(self.I, self.Qext, self.volumeDerivatives())
        statements, terms = self.modalDerivative(self.I)
        volumeSum = Accumulate(ops.Add())
        for term in terms:
            volumeSum += term
        return statements + [self.Qext["kp"] <= volumeSum]

    def addLocal(self, generator, targets):
        # the relaxation, the source term of this solver, is in the local kernel
        self.addSplitVolume(generator, targets)

        for target in targets:
            # a device kernel writes each temporary once, see
            # singleDefinitions
            with self.singleDefinitions(target == "gpu"):
                name_prefix = generate_kernel_name_prefix(target)

                if target == "cpu":
                    # the device has none: its predictor applies the volume term
                    # (predictorAppliesVolume), or a kernel of its own does
                    # where a cell may be curved (addSplitVolume)
                    generator.add(
                        f"{name_prefix}volumeExt",
                        self.starAssembly() + self.volumeStatements(),
                        target=target,
                    )

                if self.curvilinear:
                    # the volume term and the fluxes of the faces of such a cell
                    # come with its flux buffer, in the neighbour integral
                    local_ops = [
                        self.Qane["kpm"]
                        <= self.Qane["kpm"] + self.Iane["kpl"] * self.W["lm"]
                    ]
                else:
                    local_ops = [
                        self.Qane["kpm"]
                        <= self.Qane["kpm"]
                        + self.w["m"]
                        * self.Qext["kp"].subslice(
                            "p",
                            self.numQuantities(),
                            self.numExtendedQuantities(),
                        )
                        + self.Iane["kpl"] * self.W["lm"],
                        self.Q["kp"]
                        <= self.Q["kp"]
                        + self.Qext["kp"].subslice("p", 0, self.numQuantities()),
                    ]
                local_ops += self.anelasticSource(self.Iane, self.Q)
                generator.add(
                    f"{name_prefix}local",
                    self.overLayer(target, local_ops),
                    target=target,
                )

        # The analytical boundary adds its flux where the local flux lands, in
        # the extended DOFs.
        for target in targets:
            name_prefix = generate_kernel_name_prefix(target)
            with self.singleDefinitions(target == "gpu"):
                generator.addFamily(
                    f"{name_prefix}localFluxNodal",
                    simpleParameterSpace(4),
                    self.prescribedStateFlux,
                    target=target,
                )

    def addNeighbor(self, generator, targets):
        for target in targets:
            # a device kernel writes each temporary once, see
            # singleDefinitions
            with self.singleDefinitions(target == "gpu"):
                name_prefix = generate_kernel_name_prefix(target)

                generator.add(
                    f"{name_prefix}neighbor",
                    [
                        self.Qane["kpm"]
                        <= self.Qane["kpm"]
                        + self.w["m"]
                        * self.Qext["kp"].subslice(
                            "p",
                            self.numQuantities(),
                            self.numExtendedQuantities(),
                        ),
                        self.Q["kp"]
                        <= self.Q["kp"]
                        + self.Qext["kp"].subslice("p", 0, self.numQuantities()),
                    ],
                    target=target,
                )

        if self.weightAdjustable():
            # the end of the neighbour phase, where a cell that lifts its fluxes
            # without material has them all (see _configureWeightAdjust); they
            # come back into the extended field, which the neighbour kernel then
            # hands to the field and the memory variables as it does a flux
            generator.add(
                "weightAdjust",
                self.weightAdjust(self.fluxBuffer, self.Qext),
                target="cpu",
            )
            if "gpu" in targets:
                # a device kernel writes each temporary once, see
                # singleDefinitions
                with self.singleDefinitions():
                    generator.add(
                        "gpu_weightAdjust",
                        self.weightAdjust(self.fluxBuffer, self.Qext),
                        target="gpu",
                    )

    def addTime(self, generator, targets):
        qShape = (self.num3DBasisFunctions(), self.numQuantities())
        dQ = [
            OptionalDimTensor(
                "dQ({})".format(d),
                self.Q.optName(),
                self.Q.optSize(),
                self.Q.optPos(),
                qShape,
                alignStride=True,
            )
            for d in range(self.order)
        ]
        self.dQs = dQ
        dQext = [
            OptionalDimTensor(
                "dQext({})".format(d),
                self.Q.optName(),
                self.Q.optSize(),
                self.Q.optPos(),
                self._qShapeExtended,
                alignStride=True,
                temporary=True,
            )
            for d in range(self.order)
        ]
        dQane = [
            OptionalDimTensor(
                "dQane({})".format(d),
                self.Q.optName(),
                self.Q.optSize(),
                self.Q.optPos(),
                self._qShapeAnelastic,
                alignStride=True,
                temporary=d > 0,
            )
            for d in range(self.order)
        ]

        powers = [Scalar(f"power({i})") for i in range(self.order)]

        for target in targets:
            # a device kernel writes each temporary once, see
            # singleDefinitions, and has no room for the operator of a curved
            # cell at all of its points
            onDevice = target == "gpu"
            with (
                self.singleDefinitions(onDevice),
                self.factoredOperator(onDevice and self.curvilinear),
            ):
                name_prefix = generate_kernel_name_prefix(target)

                derivativeTaylorExpansionEla = Accumulate(ops.Add())
                # derivativeTaylorExpansionAne = Accumulate(ops.Add())
                for d in range(0, self.order):
                    derivativeTaylorExpansionEla += powers[d] * dQ[d]["kp"]
                    # derivativeTaylorExpansionAne += powers[d] * dQane[d]['kpm']
                derivativeTaylorExpansionElaExpr = (
                    self.I["kp"] <= derivativeTaylorExpansionEla
                )
                # derivativeTaylorExpansionAneExpr = self.Iane['kpm'] <= derivativeTaylorExpansionAne

                def derivative(kthDer):
                    statements, terms = self.modalDerivative(dQ[kthDer - 1])
                    derivativeSum = Accumulate(ops.Add())
                    for term in terms:
                        derivativeSum += term
                    return statements, derivativeSum

                def derivativeStep(kthDer):
                    """One step of the chain, in whichever shape the operator has.

                    The relaxation keeps the degree of the field it acts on, so
                    every derivative here has as many modes as the field, whether
                    the operator is constant or varies inside the cell; where it
                    varies, it is read where its samples are.
                    """
                    if self.nodalMaterial:
                        return self.nodalApply(
                            dQ[kthDer - 1], dQext[kthDer], self.db.kDivMT
                        )
                    statements, derivativeSum = derivative(kthDer)
                    return statements + [dQext[kthDer]["kp"] <= derivativeSum]

                # WARNING: the following kernel may produce incorrect results,
                # if not executed in the order as specified here
                # the reason for that is that dQext, dQane (except dQane(0))
                # and potentially dQ (except dQ(0)) are allocated in temporary arrays
                # which are smaller than the whole tensor families
                # (even indices share the same buffer,
                # and odd indices share the same buffer)

                if target == "gpu":
                    derivativeExpr = self.starAssembly() + [
                        dQ[0]["kp"] <= self.Q["kp"],
                        self.I["kp"] <= powers[0] * self.Q["kp"],  # == dQ[0]
                    ]
                else:
                    derivativeExpr = self.starAssembly() + [
                        self.I["kp"] <= powers[0] * dQ[0]["kp"],
                    ]

                derivativeExpr += [
                    self.Iane["kpm"] <= powers[0] * dQane[0]["kpm"],
                ]

                for d in range(1, self.order):
                    derivativeExpr += derivativeStep(d)
                    derivativeExpr += [
                        dQ[d]["kp"]
                        <= dQext[d]["kp"].subslice("p", 0, self.numQuantities()),
                    ]
                    derivativeExpr += self.anelasticSource(dQane[d - 1], dQ[d])
                    derivativeExpr += [
                        dQane[d]["kpm"]
                        <= self.w["m"]
                        * dQext[d]["kp"].subslice(
                            "p",
                            self.numQuantities(),
                            self.numExtendedQuantities(),
                        )
                        + dQane[d - 1]["kpl"] * self.W["lm"],
                        self.I["kp"] <= self.I["kp"] + powers[d] * dQ[d]["kp"],
                        self.Iane["kpm"]
                        <= self.Iane["kpm"] + powers[d] * dQane[d]["kpm"],
                    ]
                # TODO(David): we'll need to add intermediate results to Yateto,
                # then the temporary storage needed can be reduced.
                # for now, we'll interleave the Taylor
                # expansion with the derivative computation
                # derivativeExpr += [
                #   derivativeTaylorExpansionElaExpr,
                #   derivativeTaylorExpansionAneExpr
                # ]

                if self.predictorAppliesVolume(target):
                    # once the time integral is complete
                    derivativeExpr += self.volumeStatements()

                generator.add(
                    f"{name_prefix}derivative",
                    self.overLayer(target, derivativeExpr),
                    target=target,
                )
                generator.add(
                    f"{name_prefix}derivativeTaylorExpansionEla",
                    derivativeTaylorExpansionElaExpr,
                    target=target,
                )

    def add_include_tensors(self, include_tensors):
        super().add_include_tensors(include_tensors)
        include_tensors.add(self.db.nodes2D)
        # the relaxation a cell carries, which no kernel names where the
        # material varies inside the cell and the term is formed at its samples
        include_tensors.add(self.E)
        # The nodal flux kernel (localFluxNodal, CPU only) uses this matrix
        include_tensors.update([self.db.project2nFaceTo3m[i] for i in range(4)])

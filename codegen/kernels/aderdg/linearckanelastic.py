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
from yateto.util import tensor_collection_from_constant_expression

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

    def numExtendedQuantities(self):
        """Return the number of quantities for fused computation of elastic and anelastic update."""
        return self.numQuantities() + self.numAnelasticQuantities()

    def numFullQuantities(self):
        """Return the number of quantities when unrolling anelastic tensor into a matrix."""
        return self.numQuantities() + self.numMechanisms * self.numAnelasticQuantities()

    def extendedQTensor(self):
        return self.Qext

    def starMatrix(self, dim):
        return self.db.star[dim]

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

    def addLocal(self, generator, targets):
        for target in targets:
            name_prefix = generate_kernel_name_prefix(target)

            volumeSum = Accumulate(ops.Add())
            for i in range(3):
                volumeSum += (
                    self.db.kDivM[i][self.t("kl")]
                    * self.I["lq"]
                    * self.db.star[i]["qp"]
                )
            volumeExt = self.Qext["kp"] <= volumeSum
            generator.add(f"{name_prefix}volumeExt", volumeExt, target=target)

            plusFluxMatrixAccessor = (
                lambda i: self.db.rDivM[i][self.t("km")] * self.db.fMrT[i][self.t("ml")]
            )
            if self.kwargs["enable_premultiply_flux"] and target == "gpu":
                contractionResult = tensor_collection_from_constant_expression(
                    "plusFluxMatrices",
                    plusFluxMatrixAccessor,
                    simpleParameterSpace(4),
                    target_indices="kl",
                )
                self.db.update(contractionResult)
                plusFluxMatrixAccessor = lambda i: self.db.plusFluxMatrices[i]["kl"]

            localFluxExt = (
                lambda i: self.Qext["kp"]
                <= self.Qext["kp"]
                + plusFluxMatrixAccessor(i) * self.I["lq"] * self.AplusT["qp"]
            )
            localFluxExtPrefetch = lambda i: (
                self.I if i == 0 else (self.Q if i == 1 else None)
            )
            generator.addFamily(
                f"{name_prefix}localFluxExt",
                simpleParameterSpace(4),
                localFluxExt,
                localFluxExtPrefetch,
                target=target,
            )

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
                + self.Qext["kp"].subslice("p", 0, self.numQuantities())
                + self.Iane["kqm"] * self.E["qmp"],
            ]
            generator.add(
                f"{name_prefix}local",
                local_ops,
                target=target,
            )

            flux_ops = [
                self.Qext["kp"]
                <= sum(
                    [
                        plusFluxMatrixAccessor(i)
                        * self.I["lq"]
                        * self.AplusTAll[i]["qp"]
                        for i in range(4)
                    ],
                    start=self.Qext["kp"],
                )
            ]
            generator.add(
                f"{name_prefix}fluxLocalAll",
                flux_ops + local_ops,
                target=target,
            )

        # The analytical boundary adds its flux where the local flux lands, in
        # the extended DOFs.
        localFluxNodal = (
            lambda i: self.Qext["kp"]
            <= self.Qext["kp"]
            + self.db.project2nFaceTo3m[i]["kn"]
            * self.INodal["no"]
            * self.AminusT["op"]
        )
        for target in targets:
            name_prefix = generate_kernel_name_prefix(target)
            generator.addFamily(
                f"{name_prefix}localFluxNodal",
                simpleParameterSpace(4),
                localFluxNodal,
                target=target,
            )

    def addNeighbor(self, generator, targets):
        for target in targets:
            name_prefix = generate_kernel_name_prefix(target)

            minusFluxMatrixAccessor = (
                lambda j, i: self.db.rDivM[i][self.t("km")]
                * self.db.fPrT[j][self.t("ml")]
            )
            if self.kwargs["enable_premultiply_flux"] and target == "gpu":
                contractionResult = tensor_collection_from_constant_expression(
                    "minusFluxMatrices",
                    minusFluxMatrixAccessor,
                    simpleParameterSpace(4, 4),
                    target_indices="kl",
                )
                self.db.update(contractionResult)
                minusFluxMatrixAccessor = lambda j, i: self.db.minusFluxMatrices[j, i][
                    "kl"
                ]

            neighborFluxExt = (
                lambda j, i: self.Qext["kp"]
                <= self.Qext["kp"]
                + minusFluxMatrixAccessor(j, i) * self.I["lq"] * self.AminusT["qp"]
            )
            neighborFluxExtPrefetch = lambda j, i: self.I
            generator.addFamily(
                f"{name_prefix}neighborFluxExt",
                simpleParameterSpace(4, 4),
                neighborFluxExt,
                neighborFluxExtPrefetch,
                target=target,
            )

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
                derivativeSum = Accumulate(ops.Add())
                for j in range(3):
                    derivativeSum += (
                        self.db.kDivMT[j][self.t("kl")]
                        * dQ[kthDer - 1]["lq"]
                        * self.db.star[j]["qp"]
                    )
                return derivativeSum

            # WARNING: the following kernel may produce incorrect results,
            # if not executed in the order as specified here
            # the reason for that is that dQext, dQane (except dQane(0))
            # and potentially dQ (except dQ(0)) are allocated in temporary arrays
            # which are smaller than the whole tensor families
            # (even indices share the same buffer,
            # and odd indices share the same buffer)

            if target == "gpu":
                derivativeExpr = [
                    dQ[0]["kp"] <= self.Q["kp"],
                    self.I["kp"] <= powers[0] * self.Q["kp"],  # == dQ[0]
                ]
            else:
                derivativeExpr = [
                    self.I["kp"] <= powers[0] * dQ[0]["kp"],
                ]

            derivativeExpr += [
                self.Iane["kpm"] <= powers[0] * dQane[0]["kpm"],
            ]

            for d in range(1, self.order):
                derivativeExpr += [
                    dQext[d]["kp"] <= derivative(d),
                    dQ[d]["kp"]
                    <= dQext[d]["kp"].subslice("p", 0, self.numQuantities())
                    + dQane[d - 1]["kqm"] * self.E["qmp"],
                    dQane[d]["kpm"]
                    <= self.w["m"]
                    * dQext[d]["kp"].subslice(
                        "p",
                        self.numQuantities(),
                        self.numExtendedQuantities(),
                    )
                    + dQane[d - 1]["kpl"] * self.W["lm"],
                    self.I["kp"] <= self.I["kp"] + powers[d] * dQ[d]["kp"],
                    self.Iane["kpm"] <= self.Iane["kpm"] + powers[d] * dQane[d]["kpm"],
                ]
            # TODO(David): for now, we'll interleave the Taylor
            # expansion with the derivative computation
            # derivativeExpr += [
            #   derivativeTaylorExpansionElaExpr,
            #   derivativeTaylorExpansionAneExpr
            # ]

            generator.add(f"{name_prefix}derivative", derivativeExpr, target=target)
            generator.add(
                f"{name_prefix}derivativeTaylorExpansionEla",
                derivativeTaylorExpansionElaExpr,
                target=target,
            )

    def add_include_tensors(self, include_tensors):
        super().add_include_tensors(include_tensors)
        include_tensors.add(self.db.nodes2D)
        # The nodal flux kernel (localFluxNodal) uses this matrix
        include_tensors.update([self.db.project2nFaceTo3m[i] for i in range(4)])

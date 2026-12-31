# SPDX-FileCopyrightText: 2019 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff

"""What the solvers of all equations have in common: the matrices of the reference cell,
the tensors of a cell and its faces, and the kernels that do not depend on the
predictor."""

from abc import ABC, abstractmethod

import numpy as np
from kernels.common import cold_kernel_attrs
from kernels.multsim import OptionalDimTensor
from kernels.quantities import (
    FaceRole,
    layout,
    role_offset,
    rotation_spp,
    total_extent,
    traction_selector,
    velocity_selector,
    well_formed,
)
from kernels.widening import Widening
from yateto import Scalar, Tensor, simpleParameterSpace
from yateto.input import (
    memoryLayoutFromFile,
    parseJSONMatrixFile,
    parseXMLMatrixFile,
)
from yateto.memory import CSCMemoryLayout
from yateto.util import (
    tensor_collection_from_constant_expression,
    tensor_from_constant_expression,
)


def negateFamily(db, baseName, alignStride):
    """Replaces a tensor family in `db` with its negation.

    The sparsity pattern is unaffected by a sign, so the rebuilt tensors carry
    the same pattern, shape and stride alignment and can take the place of the
    originals without anything downstream noticing. Values stay decimal text,
    the form the matrix files deliver them in and the form the emitter prints.
    """
    db[baseName] = {
        group: Tensor(
            tensor.name(),
            tensor.shape(),
            {index: repr(-float(value)) for index, value in tensor.values().items()},
            alignStride=alignStride(tensor.name()),
        )
        for group, tensor in db[baseName].items()
    }


class ADERDGBase(ABC):
    """The base class of all solvers.

    An equation derives from a solver, e.g. from LinearCK, and says which quantities it
    has. The solver adds the kernels of a time step. The polynomials have the degree
    ``order - 1``. With several simulations at once, the tensors of the unknowns get one
    more dimension, which comes first.
    """

    def __init__(self, order, multipleSimulations, matricesDir):
        self.order = order

        self.alignStride = lambda name: True
        self.multipleSimulations = multipleSimulations
        if multipleSimulations > 1:
            self.alignStride = lambda name: name.startswith("fP")
        transpose = multipleSimulations > 1
        self.transpose = lambda name: transpose
        self.t = (lambda x: x[::-1]) if transpose else (lambda x: x)

        self.db = parseXMLMatrixFile(
            f"{matricesDir}/aderdg-{order}.xml",
            transpose=self.transpose,
            alignStride=self.alignStride,
        )
        # The derivative kernels contract against -kDivMT throughout. Folding
        # the sign into the matrix here rather than scaling the operand keeps
        # the global matrices read-only, which is what lets them be shared and
        # placed wherever a target wants them. It has to happen before the
        # memory layout configuration is applied, since that mutates whatever
        # tensors are in the database at the time.
        negateFamily(self.db, "kDivMT", self.alignStride)

        clonesQP = {"v": ["evalAtQP"], "vInv": ["projectQP"]}
        self.db.update(
            parseJSONMatrixFile(
                f"{matricesDir}/plasticity-ip-matrices-{order}.json",
                clonesQP,
                transpose=self.transpose,
                alignStride=self.alignStride,
            )
        )
        self.db.update(parseJSONMatrixFile(f"{matricesDir}/sampling_directions.json"))
        self.db.update(parseJSONMatrixFile(f"{matricesDir}/mass-{order}.json"))

        # mass matrices are diagonal; treat them as sparse for now
        self.db.M2.setMemoryLayout(CSCMemoryLayout)
        self.db.M3.setMemoryLayout(CSCMemoryLayout)

        qShape = (self.num3DBasisFunctions(), self.numQuantities())
        self.Q = OptionalDimTensor(
            "Q", "s", multipleSimulations, 0, qShape, alignStride=True
        )

        self.I = OptionalDimTensor(
            "I", "s", multipleSimulations, 0, qShape, alignStride=True
        )

        Aplusminus_spp = self.flux_solver_spp()
        self.AplusT = Tensor("AplusT", Aplusminus_spp.shape, spp=Aplusminus_spp)
        self.AplusTAll = [
            Tensor(f"AplusTAll({i})", Aplusminus_spp.shape, spp=Aplusminus_spp)
            for i in range(4)
        ]
        self.AminusT = Tensor("AminusT", Aplusminus_spp.shape, spp=Aplusminus_spp)
        trans_spp = self.transformation_spp()
        self.T = Tensor("T", trans_spp.shape, spp=trans_spp)
        trans_inv_spp = self.transformation_inv_spp()
        self.Tinv = Tensor("Tinv", trans_inv_spp.shape, spp=trans_inv_spp)
        godunov_spp = self.godunov_spp()
        self.QgodLocal = Tensor("QgodLocal", godunov_spp.shape, spp=godunov_spp)
        self.QgodNeighbor = Tensor("QgodNeighbor", godunov_spp.shape, spp=godunov_spp)

        # Which simulation a point source acts on is set per source at run
        # time, so this is a pattern, not numbers: numbers would make it a
        # constant, held in the pool and bound by bindGlobals.
        self.oneSimToMultSim = Tensor(
            "oneSimToMultSim",
            (self.Q.optSize(),),
            spp={(i,): True for i in range(self.Q.optSize())},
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
        self.db.update(
            parseXMLMatrixFile(
                f"{matricesDir}/nodal/gravitational_energy_matrices_{self.order}.xml",
                alignStride=self.alignStride,
            )
        )

        # Note: MV2nTo2m is Vandermonde matrix from nodal
        # to modal representation WITHOUT mass matrix factor
        self.V2nTo2JacobiQuad = tensor_from_constant_expression(
            "V2nTo2JacobiQuad",
            self.db.V2mTo2JacobiQuad["ik"] * self.db.MV2nTo2m[self.t("kj")],
            target_indices="ij",
        )

        self.INodal = OptionalDimTensor(
            "INodal",
            "s",
            multipleSimulations,
            0,
            (self.num2DBasisFunctions(), self.numQuantities()),
            alignStride=True,
        )

        project2nFaceTo3m = tensor_collection_from_constant_expression(
            base_name="project2nFaceTo3m",
            expressions=lambda i: self.db.rDivM[i][self.t("jk")]
            * self.db.V2nTo2m[self.t("kl")],
            group_indices=simpleParameterSpace(4),
            target_indices="jl",
        )

        self.db.update(project2nFaceTo3m)

        selectVelocitySpp = self.mapToVelocities()[:, :3]
        self.selectVelocity = Tensor(
            "selectVelocity",
            selectVelocitySpp.shape,
            selectVelocitySpp,
            CSCMemoryLayout,
        )

        # The traction weights are computed per fault face from the impedances
        # (DynamicRuptureMatrices), so only their pattern is known here. Passed
        # as booleans: a float array would be taken for the values, which
        # would make them constants held in the pool and bound by bindGlobals.
        self.selectTractionSpp = self.tractionMatrixSpp() != 0
        self.tractionPlusMatrix = Tensor(
            "tractionPlusMatrix",
            self.selectTractionSpp.shape,
            self.selectTractionSpp,
            CSCMemoryLayout,
        )
        self.tractionMinusMatrix = Tensor(
            "tractionMinusMatrix",
            self.selectTractionSpp.shape,
            self.selectTractionSpp,
            CSCMemoryLayout,
        )

        # add an empty source matrix so that `ET` as name is defined
        if not self.db.containsName("ET"):
            self.db.ET = Tensor("ET", self.godunov_spp().shape)

        # The canonical vertex numbering forces the face orientation index to
        # zero on every interior face, so the neighbouring flux matrix is the
        # constant fP(0) and folds into the neighbour change of basis. The
        # stride alignment is given explicitly, since the name based rule would
        # key off the "fP" prefix, while this tensor takes the role, and hence
        # the alignment, of a change of basis matrix.
        self.db.update(
            tensor_collection_from_constant_expression(
                "fPrT",
                lambda j: self.db.fP[0][self.t("mn")] * self.db.rT[j][self.t("nl")],
                simpleParameterSpace(4),
                target_indices=self.t("ml"),
                tensor_args={"alignStride": self.multipleSimulations == 1},
                zero_tolerance=1e-14,
            )
        )

    def name(self):
        """The name of the equation, as in its matrix file ``equation-NAME.json``."""
        return ""

    def num2DBasisFunctions(self):
        """The number of basis functions of a face."""
        return self.order * (self.order + 1) // 2

    def num3DBasisFunctions(self):
        """The number of basis functions of a cell."""
        return self.order * (self.order + 1) * (self.order + 2) // 6

    def num3DQuadraturePoints(self):
        """The number of points of the quadrature rule of a cell."""
        return (self.order + 1) ** 3

    def godunov_spp(self):
        """The sparsity pattern of QgodLocal and QgodNeighbor, which give the state at a
        face from the quantities on its two sides."""
        shape = (self.numQuantities(), self.numQuantities())
        return np.ones(shape, dtype=bool)

    def flux_solver_spp(self):
        """The sparsity pattern of the flux solvers AplusT and AminusT."""
        shape = (self.numQuantities(), self.numExtendedQuantities())
        return np.ones(shape, dtype=bool)

    def transformation_spp(self):
        """The sparsity pattern of T, which rotates the quantities from the frame of a
        face into the global one."""
        return rotation_spp(self.extendedBlocks())

    def transformation_inv_spp(self):
        """The sparsity pattern of Tinv, which rotates the quantities from the global
        frame into the one of a face."""
        return rotation_spp(self.inverseRotationBlocks())

    #: The three directional star matrices share one sparsity pattern.
    StarClones = {"star": ["star(0)", "star(1)", "star(2)"]}

    def readMatrices(self, matricesDir, clones):
        """Reads this equation's matrix file."""
        return parseJSONMatrixFile(f"{matricesDir}/equation-{self.name()}.json", clones)

    def finishConfigure(self, memLayout, clones, kwargs):
        """Resolves the memory layout and stores the generator arguments. Split
        out so that an equation can reshape its matrices in between."""
        memoryLayoutFromFile(memLayout, self.db, clones)
        self.kwargs = kwargs

    def configure(self, matricesDir, memLayout, kwargs, extra=()):
        """Reads this equation's matrix file, plus any the solver needs, and
        resolves the memory layout across all of them."""
        clones = dict(self.StarClones)
        self.db.update(self.readMatrices(matricesDir, clones))
        for path in extra:
            self.db.update(parseJSONMatrixFile(path, clones))
        self.finishConfigure(memLayout, clones, kwargs)
        return clones

    def widening(self):
        """What takes the operands of the kernels of the output to double
        precision, from the precision of this configuration."""
        return Widening(self.kwargs["precision"])

    def starMatrix(self, dim):
        """The star matrix of the direction ``dim`` of the reference cell, in the form
        that the kernels multiply from the right."""
        return self.db.star[dim]

    def stiffSourceRows(self):
        """Source rows a space-time predictor has to factorise separately, as
        (quantity, target, scalar name). Empty unless the source term is
        stiff."""
        return []

    def mapToVelocities(self):
        """The transpose of extractVelocities, which the kernels multiply from the
        right."""
        return self.extractVelocities().T

    def mapToTractions(self):
        """The transpose of extractTractions, which the kernels multiply from the right."""
        return self.extractTractions().T

    def tractionMatrixSpp(self):
        """Sparsity pattern of the traction averaging matrices b+ and b-.

        Entry (q, p) is the weight with which quantity q of one side enters component p of the
        interface traction, so the pattern is the transpose of extractTractions, restricted to
        the three components the frictional work is computed with. Materials whose impedance is
        not diagonal reach more rows and override this.
        """
        return self.mapToTractions()[:, :3]

    @abstractmethod
    def primaryGroups(self):
        """Quantity groups of the underlying material, in quantity order."""

    def mechanismGroups(self):
        """Quantity groups of a single relaxation mechanism, if any."""
        return []

    def mechanismRepetitions(self):
        """How often the mechanism block sits on the quantity axis of Q."""
        return 0

    def quantityBlocks(self):
        """Layout of Q."""
        return layout(
            self.primaryGroups(), self.mechanismGroups(), self.mechanismRepetitions()
        )

    def extendedBlocks(self):
        """Layout the face rotation operates on."""
        return self.quantityBlocks()

    def inverseRotationBlocks(self):
        """Layout the inverse face rotation operates on. It need not match the
        forward one: a solver keeping the mechanism index in its own tensor
        dimension rotates one anelastic block forwards and none back."""
        return self.extendedBlocks()

    def numQuantities(self):
        """The number of quantities of Q."""
        return total_extent(self.quantityBlocks())

    def velocityOffset(self):
        """The index of the first velocity among the quantities of Q."""
        return role_offset(self.quantityBlocks(), FaceRole.VELOCITY)

    def extractVelocities(self):
        """The matrix that picks the velocities in the frame of a face out of the
        quantities of Q."""
        return velocity_selector(self.quantityBlocks())

    def extractTractions(self):
        """The matrix that picks the tractions on a face, in its frame, out of the
        quantities of Q."""
        return traction_selector(self.quantityBlocks())

    @abstractmethod
    def numExtendedQuantities(self):
        """The number of quantities that a flux changes. It is larger than the one of Q
        if the solver keeps the anelastic quantities in a tensor of their own."""
        pass

    @abstractmethod
    def extendedQTensor(self):
        """The tensor that the volume integral and the fluxes add to."""
        pass

    def addInit(self, generator):
        """Adds the kernels that set up a simulation, e.g. the flux solvers, and the
        ones of the energies."""
        well_formed(self.quantityBlocks())
        well_formed(self.extendedBlocks(), self.numExtendedQuantities())

        flux_solver_spp = self.flux_solver_spp()
        # The correction shares the flux solver's sparsity: it is added to the
        # same operator, so it cannot be populated where AplusT/AminusT are
        # structurally zero.
        self.QcorrLocal = Tensor(
            "QcorrLocal", flux_solver_spp.shape, spp=flux_solver_spp
        )
        self.QcorrNeighbor = Tensor(
            "QcorrNeighbor", flux_solver_spp.shape, spp=flux_solver_spp
        )

        fluxScale = Scalar("fluxScale")
        computeFluxSolverLocal = (
            self.AplusT["ij"]
            <= fluxScale
            * self.Tinv["ki"]
            * (self.QgodLocal["kq"] * self.starMatrix(0)["ql"] + self.QcorrLocal["kl"])
            * self.T["jl"]
        )
        generator.add(
            "computeFluxSolverLocal", computeFluxSolverLocal, attrs=cold_kernel_attrs()
        )

        computeFluxSolverNeighbor = (
            self.AminusT["ij"]
            <= fluxScale
            * self.Tinv["ki"]
            * (
                self.QgodNeighbor["kq"] * self.starMatrix(0)["ql"]
                + self.QcorrNeighbor["kl"]
            )
            * self.T["jl"]
        )
        generator.add(
            "computeFluxSolverNeighbor",
            computeFluxSolverNeighbor,
            attrs=cold_kernel_attrs(),
        )

        stiffnessTensor = Tensor("stiffnessTensor", (3, 3, 3, 3))
        direction = Tensor("direction", (3,))
        christoffel = Tensor("christoffel", (3, 3))

        computeChristoffel = (
            christoffel["ik"]
            <= stiffnessTensor["ijkl"] * direction["j"] * direction["l"]
        )
        generator.add("computeChristoffel", computeChristoffel)

        self.addEnergyProducts(generator)

    def addEnergyProducts(self, generator):
        """Mass-matrix moments of Q, used by the volume energy output.

        momentQ[0,J]  == \\int_{T_ref} Q_J
        momentQQ[I,J] == \\int_{T_ref} Q_I Q_J

        Multiply by the Jacobi determinant to obtain the physical integral. Both
        are exact, as opposed to evaluating at quadrature points, and in double
        precision (see Widening): the energies are sums of them that may cancel,
        e.g. the energy of the shear in a cell under a large pressure.

        Note: this lives in ADERDGBase (not LinearCK), because the
        viscoelastic2 generator derives directly from ADERDGBase and would
        otherwise not get the kernels at all.
        """
        widening = self.widening()
        M3 = widening.constant(self.db.M3)

        # Only the cell integral is needed, so M3 is narrowed to its first row.
        # subselect keeps the rank and sets the extent to 1, which turns the
        # kernel from an nb x nq product into an nq one.
        momentQ = OptionalDimTensor(
            "momentQ",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (1, self.numQuantities()),
            alignStride=True,
            datatype=widening.datatype,
        )
        generator.add(
            "momentQCompute",
            momentQ["IJ"] <= M3["Ij"].subselect("I", 0) * widening.term(self.Q["jJ"]),
            attrs=cold_kernel_attrs(),
        )

        # The fused-simulation index 's' occurs in the result and in both Q
        # factors, i.e. it is a batch index. yateto handles that as of
        # <yateto batch-index fix>; without it this asserts in the GEMM factory.
        momentQQ = OptionalDimTensor(
            "momentQQ",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (self.numQuantities(), self.numQuantities()),
            datatype=widening.datatype,
        )
        Q, copyQ = widening.copy(self.Q)
        generator.add(
            "momentQQCompute",
            copyQ + [momentQQ["IJ"] <= M3["ij"] * Q["iI"] * Q["jJ"]],
            attrs=cold_kernel_attrs(),
        )

    @abstractmethod
    def addLocal(self, generator, targets):
        """Adds the kernels for what a cell contributes to its own update: the volume
        integral and the flux of its own state."""
        pass

    @abstractmethod
    def addNeighbor(self, generator, targets):
        """Adds the kernels for the flux of the state of the neighbors."""
        pass

    @abstractmethod
    def addTime(self, generator, targets):
        """Adds the kernels of the predictor: the derivatives in time, and their
        integral over a step."""
        pass

    def add_include_tensors(self, include_tensors):
        """Adds the matrices that the C++ code reads although no kernel uses them."""
        include_tensors.add(self.db.samplingDirections)
        include_tensors.add(self.db.M2inv)
        include_tensors.add(self.db.ET)

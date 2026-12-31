# SPDX-FileCopyrightText: 2024 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The solver for equations with a stiff source term: an implicit predictor in space and
time."""

import numpy as np
from kernels.basis import shared
from kernels.common import generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from yateto import Scalar, Tensor
from yateto.memory import DenseMemoryLayout
from yateto.type import AddressingMode

from .linearck import LinearCK


def choose(n, k):
    """The binomial coefficient, n choose k."""
    num = np.prod(np.arange(n, n - k, -1))
    denom = np.prod(np.arange(1, k + 1))
    return num // denom


class STP(LinearCK):
    """
    Space-time predictor for ADER-DG. The volume and flux kernels
    are the same as in the LinearCK case.

    The stiff source rows are factorised separately and substituted back
    through G; which rows those are comes from the equation, not from here.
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
        self.configure(
            matricesDir,
            memLayout,
            kwargs,
            extra=[shared(matricesDir, f"stp_{order}.json")],
        )

    def numExtendedQuantities(self):
        return self.numQuantities()

    def sourceDeviationCount(self):
        """The predictor factorises its time system once per cell, source term
        and all, so what a sample point deviates from that is what it applies."""
        return self.sourceCoefficientCount()

    def sourceMatrix(self):
        return None

    def metricAtPoints(self):
        """The predictor applies the operator once per step of its fixed point
        and time level, and reads what a curved cell holds from memory each time
        (see the base class)."""
        return self.curvilinear

    def predictorInSteps(self, target):
        """Whether the predictor of a target is a chain of kernels: on the
        device, where the material varies inside a cell. One kernel starts the
        fixed point and one ends it, and two do a step of it: the operator, for
        one function of the time basis at a time, and the time system.

        A device keeps the temporaries of a kernel in the memory that a block of
        threads shares, 64 to 228 KiB of it. The field at the sample points has
        as many levels in time as the scheme has orders, and the kernel that
        does all steps of the fixed point asked for 122 KiB at order 6 in double
        precision. The operator does not couple the levels. So the right-hand
        side of the time system at a level takes the place of the predictor
        there, in the memory of the device, and a kernel keeps no more than one
        level needs."""
        return target == "gpu" and self.nodalMaterial

    def fusesVolume(self, target):
        """Whether the predictor of a target hands the corrector its volume
        term: on the host, where it forms it (formsVolume). The device has no
        volume kernel (predictorAppliesVolume)."""
        return target == "cpu" and self.formsVolume()

    def formsVolume(self):
        """Whether the predictor forms the volume term, the operator and the
        source term applied to the time integral.

        The first row of the time system the predictor solves tests with the
        function of time that is one: the field at the end of the step less
        the field at its start is the time integral of the operator and the
        source term applied to the space-time field -- the volume term, with
        the source term in it. Every function of the time basis is one at the
        end of the step, so the field there is the sum of the coefficients in
        time. That holds where the system is solved exactly: by the sweep over
        the degrees of a hierarchical basis, and by the fixed point of another
        basis at the operator of the cell, which is the solution after as many
        steps as there are degrees. The fixed point at the sample points of a
        material that varies inside the cell stops short of it, so such a cell
        applies the volume term to the time integral (volumeStatements).

        So does a cell in single precision. What a step adds is small against
        the field, but the difference of two fields has the rounding of the
        field in it. That of the matrices of the time system is the same in
        every step, so that a wave grows or decays by some 1e-7 of its size in
        each. The volume term of the time integral is off by the rounding of
        what the step adds."""
        return not self.nodalMaterial and self.kwargs.get("precision") not in (
            "s",
            "f32",
        )

    def timeBasisAtEnd(self):
        """The functions of the time basis of the predictor at the end of the
        step, the shifted Legendre polynomials at one: all of them one."""
        if not hasattr(self, "_timeBasisAtEnd"):
            self._timeBasisAtEnd = Tensor(
                "timeBasisAtEnd",
                (self.order,),
                spp={(t,): "1.0" for t in range(self.order)},
                addressing=AddressingMode.IMMEDIATE,
            )
        return self._timeBasisAtEnd

    def name(self):
        return "stp"

    def faceDerivativeTraces(self):
        """The trace of the space-time predictor on a face: in time, it keeps
        the basis the predictor has, which has no derivative to narrow. It is
        the one member of the family the other solvers keep a trace per
        derivative in, so that what reads it binds it the same way."""
        if not hasattr(self, "_faceDerivatives"):
            self._faceDerivatives = [
                OptionalDimTensor(
                    "faceDerivatives(0)",
                    self.Q.optName(),
                    self.Q.optSize(),
                    self.Q.optPos(),
                    (self.num2DBasisFunctions(), self.numQuantities(), self.order),
                )
            ]
        return self._faceDerivatives

    def faceDerivativeStatements(self, face):
        (trace,) = self.faceDerivativeTraces()
        return [
            trace["mqt"]
            <= self.traceMatrix[face][self.t("ml")] * self.spaceTimePredictor["lqt"]
        ]

    def faceTraceAtTime(self, coefficients, extraCoefficients=None):
        """The trace over an interval or at an instant, one scalar of
        `coefficients` per function of the time basis, the coefficients the
        predictor is evaluated with in the volume (evaluateDOFSAtTimeSTP). A
        function is picked out of the trace by a unit vector, which keeps the
        coefficients scalars on every target. `extraCoefficients`, those of a
        second expansion, only a solver that transports more than its state
        reads (see ADERDGBase.faceTraceAtTime)."""
        (trace,) = self.faceDerivativeTraces()
        if not hasattr(self, "_timeBasisUnits"):
            self._timeBasisUnits = [
                Tensor(
                    f"timeBasisUnit({t})",
                    (self.order,),
                    spp={(t,): "1.0"},
                    addressing=AddressingMode.IMMEDIATE,
                )
                for t in range(self.order)
            ]
        expansion = None
        for unit, coefficient in zip(self._timeBasisUnits, coefficients):
            term = coefficient * trace["mqt"] * unit["t"]
            expansion = term if expansion is None else expansion + term
        return expansion

    def addTime(self, generator, targets):
        # (a device has no use for the derivatives in time: the predictor stands
        # for them)
        super().addTime(generator, [target for target in targets if target != "gpu"])

        if self.Q.hasOptDim():
            # The predictor takes the modes of one degree after the other out of the
            # stiffness matrices. In the transposed matrices of fused simulations, these
            # are rows, and a sparse matrix can only be taken apart by its columns.
            for dim in range(3):
                self.db.kDivMT[dim].setMemoryLayout(DenseMemoryLayout)

        stpShape = (
            self.num3DBasisFunctions(),
            self.numQuantities(),
            self.order,
        )
        spaceTimePredictorRhs = OptionalDimTensor(
            "spaceTimePredictorRhs",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            stpShape,
            alignStride=True,
            temporary=True,
        )
        spaceTimePredictor = OptionalDimTensor(
            "spaceTimePredictor",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            stpShape,
            alignStride=True,
        )
        testRhs = OptionalDimTensor(
            "testRhs",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            stpShape,
            alignStride=True,
        )
        testLhs = OptionalDimTensor(
            "testLhs",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            stpShape,
            alignStride=True,
        )
        timestep = Scalar("timestep")

        # The predictor carries a time index the operator does not touch, so
        # the two places a nodal operator is formed at are that much wider.
        nodalInTime = None
        sourceInTime = None
        if self.nodalMaterial:
            nodalInTime = (
                self.nodalTemporary(
                    "nodalValuesInTime", self.nodalValuesShape + (self.order,)
                ),
                self.nodalTemporary(
                    "nodalProductInTime", self.nodalProductShape + (self.order,)
                ),
            )
            if self.sourceDeviationCount() > 0:
                sourceInTime = (
                    self.nodalTemporary(
                        "sourceValuesInTime",
                        tuple(self.nodalSourceValues.shape()[-2:]) + (self.order,),
                    ),
                    self.nodalTemporary(
                        "sourceProductInTime",
                        tuple(self.nodalSourceProduct.shape()[-2:]) + (self.order,),
                    ),
                )
        # The predictor at one function of the time basis, and the right-hand
        # side of the time system there (predictorInSteps).
        predictorLevel, predictorLevelRhs = (
            OptionalDimTensor(
                name,
                self.Q.optName(),
                self.Q.optSize(),
                self.Q.optPos(),
                stpShape[:2],
                alignStride=True,
                temporary=temporary,
            )
            for name, temporary in (
                ("predictorLevel", False),
                ("predictorLevelRhs", True),
            )
        )

        # Compute the index range for basis functions of a certain degree
        #
        # In a hierarchical basis the basis functions are ordered with increasing
        # degree, i.e. the first basis function has degree 0, the next three
        # basis functions have degree 1, the next six basis functions have
        # degree 2 and so forth.
        # This method computes the indices Bn_lower, Bn_upper, such that
        # forall Bn_lower =< i < Bn_upper: degree(phi_i) == n
        #
        # @param n The desired polynomial degree
        def modeRange(n):
            Bn_lower = choose(n - 1 + 3, 3)
            Bn_upper = choose(n + 3, 3)
            return (Bn_lower, Bn_upper)

        # Zinv(o) = $(Z - E^*_{oo} * I)^{-1}$
        #
        # @param o Index as described above
        def Zinv(o):
            return Tensor("Zinv({})".format(o), (self.order, self.order))

        QAtTimeSTP = OptionalDimTensor(
            "QAtTimeSTP",
            self.Q.optName(),
            self.Q.optSize(),
            self.Q.optPos(),
            (self.num3DBasisFunctions(), self.numQuantities()),
            alignStride=True,
        )
        timeBasisFunctionsAtPoint = Tensor("timeBasisFunctionsAtPoint", (self.order,))
        # what the face traces of the predictor are formed from
        # (faceDerivativeStatements)
        self.spaceTimePredictor = spaceTimePredictor

        for target in targets:
            # a device kernel writes each temporary once, see
            # singleDefinitions
            with self.singleDefinitions(target == "gpu"):
                name_prefix = generate_kernel_name_prefix(target)

                # One entry per stiff row, as a family indexed by position: the
                # kernels then do not care how many rows a material declares.
                stiffRows = {
                    quantity: (targetQuantity, index)
                    for index, (quantity, targetQuantity) in enumerate(
                        self.stiffSourceRows()
                    )
                }
                if target == "cpu":
                    G = {q: Scalar(f"G({i})") for q, (_, i) in stiffRows.items()}
                    OptTimestep = lambda x: x
                else:
                    G = {
                        q: Tensor(f"Gt({i})", ())[""] for q, (_, i) in stiffRows.items()
                    }

                    # needed due to a current Yateto bug not allowing e.g. (Gkt * timestep)
                    OptTimestep = lambda x: x * timestep

                kernels = list()

                def quantitySolve(modes, accumulate):
                    """The time system of one block of space modes, solved quantity
                    by quantity.

                    What the source puts on the diagonal is already in Zinv, and
                    the rows it couples are substituted back through G, which is
                    why the quantities run downwards: a row is solved before
                    anything writes into it.
                    """

                    def block(expr):
                        return expr if modes is None else expr.subslice("k", *modes)

                    statements = []
                    for o in range(self.numQuantities() - 1, -1, -1):
                        solved = (
                            block(spaceTimePredictorRhs["kpu"]).subslice("p", o, o + 1)
                            * Zinv(o)["ut"]
                        )
                        if accumulate:
                            solved = (
                                block(spaceTimePredictor["kpt"]).subslice("p", o, o + 1)
                                + solved
                            )
                        statements.append(
                            block(spaceTimePredictor["kpt"]).subslice("p", o, o + 1)
                            <= solved
                        )
                        # G has one relevant non-zero entry per stiff row, so it is a
                        # scalar: G[o] = E[target, o] * timestep. Rows that are not
                        # stiff contribute nothing.
                        if o in stiffRows:
                            o2 = stiffRows[o][0]
                            statements.append(
                                block(spaceTimePredictorRhs["kpt"]).subslice(
                                    "p", o2, o2 + 1
                                )
                                <= block(spaceTimePredictorRhs["kpt"]).subslice(
                                    "p", o2, o2 + 1
                                )
                                + OptTimestep(
                                    G[o]
                                    * block(spaceTimePredictor["kpt"]).subslice(
                                        "p", o, o + 1
                                    )
                                )
                            )
                    return statements

                def initialField():
                    return (
                        spaceTimePredictorRhs["kpt"] <= self.Q["kp"] * self.db.wHat["t"]
                    )

                def timeIntegral():
                    return (
                        self.I["kp"]
                        <= timestep * spaceTimePredictor["kpt"] * self.db.timeInt["t"]
                    )

                def nodalOperator(source, right, *temporaries, **indices):
                    """The operator with the material at the sample points,
                    applied to `source` and added to the right-hand side."""
                    ofOperator, ofSource = temporaries or (None, None)
                    statements = self.nodalApply(
                        source,
                        right,
                        self.db.kDivMT,
                        temporaries=ofOperator,
                        accumulate=True,
                        scalar=timestep,
                        **indices,
                    )
                    # The solve is factorised once for the cell, source term and
                    # all. What the samples ask for beyond that is what the
                    # iteration carries; for a material that does not vary it is
                    # zero and this term does nothing.
                    if self.sourceDeviationCount() > 0:
                        statements += self.nodalSource(
                            source,
                            right,
                            "nq",
                            temporaries=ofSource,
                            coefficients=self.sourceDeviation,
                            scalar=timestep,
                            **indices,
                        )
                    return statements

                if self.predictorInSteps(target):
                    with self.factoredOperator():
                        # the function of the time basis at the start of the step
                        start = Scalar("timeBasisAtStart")
                        operator = (
                            self.starAssembly()
                            + [predictorLevelRhs["kp"] <= start * self.Q["kp"]]
                            + nodalOperator(predictorLevel, predictorLevelRhs)
                            + [predictorLevel["kp"] <= predictorLevelRhs["kp"]]
                        )
                        finish = [timeIntegral()]
                        if self.predictorAppliesVolume(target):
                            finish = (
                                self.starAssembly() + finish + self.volumeStatements()
                            )
                    for name, statements in (
                        (
                            "Start",
                            [initialField()] + quantitySolve(None, accumulate=False),
                        ),
                        ("Operator", operator),
                        (
                            "System",
                            [spaceTimePredictorRhs["kpt"] <= spaceTimePredictor["kpt"]]
                            + quantitySolve(None, accumulate=False),
                        ),
                        ("Finish", finish),
                    ):
                        generator.add(
                            f"{name_prefix}predictor{name}",
                            self.overLayer(target, statements),
                            target=target,
                        )
                elif self.nodalMaterial:
                    # An operator that is constant over the cell lowers the degree,
                    # and that is what lets the blocks be taken one degree at a
                    # time: the derivative of the block just solved reaches only
                    # blocks still to come. One that varies inside the cell raises
                    # the degree by as much as it carries itself, so it reaches
                    # every block, and the sweep has to become a fixed point.
                    #
                    # The two agree where they overlap: with a constant operator
                    # each step below makes one more degree exact, so after as many
                    # steps as there are degrees the iteration is the sweep. Where
                    # the material varies, what is left after those steps is the
                    # scheme's own truncation error, since each step carries a
                    # factor of the timestep.
                    #
                    # A stiff source term is the exception: what a step carries of
                    # its deviation at the points is the ratio of that to the term
                    # the system is solved with. The setup chooses this term such
                    # that the ratio stays below one (splitSource in
                    # WavePropagation/Solver/STP/Setup.h).
                    for iteration in range(self.order):
                        kernels.append(initialField())
                        if iteration > 0:
                            kernels += nodalOperator(
                                spaceTimePredictor,
                                spaceTimePredictorRhs,
                                nodalInTime,
                                sourceInTime,
                                spectator="t",
                            )
                        kernels += quantitySolve(None, accumulate=False)
                elif not self.basis.hierarchical:
                    # The blocks of one degree are the functions of that degree
                    # in a hierarchical basis alone. In another basis the
                    # derivative of a function reaches functions of every
                    # position, so the system is solved by the same fixed point
                    # as for a material that varies, with the operator of the
                    # cell: each step makes one more degree exact, and after as
                    # many steps as there are degrees it is the solution.
                    for iteration in range(self.order):
                        rhs = self.Q["kp"] * self.db.wHat["t"]
                        if iteration > 0:
                            for d in range(3):
                                rhs += (
                                    self.db.kDivMT[d][self.t("kl")]
                                    * spaceTimePredictor["lqt"]
                                    * self.starMatrix(d)["qp"]
                                    * timestep
                                )
                        kernels.append(spaceTimePredictorRhs["kpt"] <= rhs)
                        kernels += quantitySolve(None, accumulate=False)
                else:
                    kernels.append(initialField())
                    for n in range(self.order - 1, -1, -1):
                        kernels += quantitySolve(modeRange(n), accumulate=True)
                        if n > 0:
                            derivativeSum = spaceTimePredictorRhs["kpt"]
                            for d in range(3):
                                derivativeSum += (
                                    self.db.kDivMT[d][self.t("kl")].subslice(
                                        "l", *modeRange(n)
                                    )
                                    * spaceTimePredictor["lqt"].subslice(
                                        "l", *modeRange(n)
                                    )
                                    * self.starMatrix(d)["qp"]
                                    * timestep
                                )
                            kernels.append(
                                spaceTimePredictorRhs["kpt"] <= derivativeSum
                            )
                kernels.append(timeIntegral())
                if self.fusesVolume(target):
                    # the field at the end of the step less the one at its start
                    volumeFused, _ = self.volumeFused()
                    kernels.append(
                        volumeFused["kp"]
                        <= spaceTimePredictor["kpt"] * self.timeBasisAtEnd()["t"]
                        - self.Q["kp"]
                    )
                elif self.predictorAppliesVolume(target):
                    # the field at the end of the step, where the predictor
                    # forms the volume term; last, since the right-hand side of
                    # the time system reads the field at the start of the step
                    if self.formsVolume():
                        kernels.append(
                            self.Q["kp"]
                            <= spaceTimePredictor["kpt"] * self.timeBasisAtEnd()["t"]
                        )
                    else:
                        kernels += self.volumeStatements()

                if not self.predictorInSteps(target):
                    generator.add(
                        f"{name_prefix}spaceTimePredictor",
                        self.overLayer(target, self.starAssembly() + kernels),
                        target=target,
                    )

                evaluateDOFSAtTimeSTP = (
                    QAtTimeSTP["kp"]
                    <= spaceTimePredictor["kpt"] * timeBasisFunctionsAtPoint["t"]
                )
                generator.add(
                    f"{name_prefix}evaluateDOFSAtTimeSTP",
                    evaluateDOFSAtTimeSTP,
                    target=target,
                )

        # Test to see if the kernel actually solves the system of equations
        # This part is not used in the time kernel, but for unit testing.
        # The matrices are operands here, not something the kernel assembles:
        # the point of the check is that whatever shape a cell carries its
        # operator in, the predictor solves the system those matrices state.
        deltaSppLarge = np.eye(self.numQuantities())
        deltaLarge = Tensor("deltaLarge", deltaSppLarge.shape, spp=deltaSppLarge)
        deltaSppSmall = np.eye(self.order)
        deltaSmall = Tensor("deltaSmall", deltaSppSmall.shape, spp=deltaSppSmall)
        minus = Scalar("minus")

        lhs = deltaLarge["oq"] * self.db.Z["uk"] * spaceTimePredictor["lqk"]
        lhs += (
            minus
            * self.sourceMatrix()["qo"]
            * deltaSmall["uk"]
            * spaceTimePredictor["lqk"]
        )
        generator.add("stpTestLhs", testLhs["lou"] <= lhs)

        # the derivative matrix carries the sign of the term it stands for, so
        # the scalar here is the timestep the predictor scales its operator by
        rhs = self.Q["lo"] * self.db.wHat["u"]
        for d in range(3):
            rhs += (
                timestep
                * self.starMatrixSetup(d)["qo"]
                * self.db.kDivMT[d][self.t("lm")]
                * spaceTimePredictor["mqu"]
            )
        generator.add("stpTestRhs", testRhs["lou"] <= rhs)

    def add_include_tensors(self, include_tensors):
        super().add_include_tensors(include_tensors)
        include_tensors.add(self.db.Z)

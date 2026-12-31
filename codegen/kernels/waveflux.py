# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The flux of a face from the numbers of its waves instead of from a matrix.

The corrector of a face (aderdg.traceCorrector) applies one matrix to the jump of
the two traces, the one of the cell less the one of its neighbour: every quantity
by every quantity. In an isotropic solid, a few numbers make up that matrix. With
the unit normal n of the face, the jumps t = sigma n of the traction and v of the
velocity, the impedances Zp, Zs of the cell and Zp', Zs' of what is behind the
face, the scale c of the flux, and

    a = c / (Zs + Zs') ,     b = Zs' a      for the shear waves,
    A = c / (Zp + Zp') ,     B = Zp' A      for the pressure waves,

the velocity at the face differs from the one of the cell (times the scale) by the
vector g, whose part along the normal comes with the pressure waves, and whose part
across it with the shear waves:

    n.g = A n.t + B n.v ,
    g   = a t + b v + (n.g - a n.t - b n.v) n .

The flux of the waves that run from the face into the cell is

    lambda (n.g) 1 + mu (n g^T + g n^T)    in the stress ,
    (n g^T + g n^T) / 2                    in what follows the strain (memory) ,
    cs g + (cp - cs) (n.g) n               in the velocity .

So a face has seven numbers, n, a, b, A and B, and a cell four for all of its
faces, lambda, mu, cs and cp - cs, where the matrices of the four faces have 324.
(A and B are kept as they are, not as what they add to a and b: in a soft solid, a
is much larger than A, and n.g, which lambda multiplies, would come out as a small
difference of large numbers.)
A free surface has Z' = 0, and so has the face of a fault that hands its cells the
traction it imposes; an absorbing boundary has the impedances of the cell itself.

Every row of the traces, i.e. every mode of the face, is taken by itself. On a GPU,
a kernel can then hand each thread a row with all its quantities, where the
product with a matrix has the threads exchange them. TensorForge does that, in
versions that can take a part of a kernel by rows; for the others, and for a CPU,
the matrix is as good or better, and the generator keeps the kernel with it. A
fluid has the matrix alone, which is small enough.

A cell takes these numbers where they make up the matrices that the setup has for
its faces, which the setup checks (initializer::FluxNumbers). They do not for a Rusanov flux,
nor where a boundary condition folds a map of its own into the matrix.
"""

from kernels.interfaceflux import VOIGT
from kernels.quantities import FaceRole, QuantityKind, extra_face_blocks, face_block
from yateto import Tensor
from yateto.type import AddressingMode

#: The numbers of a face: the components of the normal, a, b, A and B;
#: and an unused one, which makes them two vectors of four.
SHEAR_TRACTION, SHEAR_VELOCITY, NORMAL_TRACTION, NORMAL_VELOCITY = range(3, 7)
FACE_NUMBERS = 8

#: The numbers of a cell: its Lame parameters, the speed of its shear waves,
#: and by how much its pressure waves are faster.
LAMBDA, MU, SHEAR_SPEED, SPEED_DIFFERENCE = range(4)
CELL_NUMBERS = 4


def _constant(name, shape, entries):
    """A constant tensor that the generator writes into the kernel."""
    return Tensor(
        name,
        shape,
        spp={index: repr(float(value)) for index, value in entries.items()},
        addressing=AddressingMode.IMMEDIATE,
    )


class WaveFlux:
    """The flux of a face from its numbers, for the generator `aderdg`."""

    def __init__(self, aderdg):
        self.aderdg = aderdg
        blocks = aderdg.quantityBlocks()
        self.quantities = aderdg.numQuantities()
        self.lifted = aderdg.numExtendedQuantities()
        traction = face_block(blocks, FaceRole.TRACTION).offset
        velocity = face_block(blocks, FaceRole.VELOCITY).offset
        self.faceNumbers = [
            Tensor(f"faceFluxNumbers({face})", (FACE_NUMBERS,)) for face in range(4)
        ]
        self.cellNumbers = Tensor("cellFluxNumbers", (CELL_NUMBERS,))
        axes = range(3)
        # what is read of a trace: the stress and the velocity, by the axes
        self.stressOf = _constant(
            "stressOf",
            (self.quantities, 3, 3),
            {(traction + VOIGT[i][j], i, j): 1.0 for i in axes for j in axes},
        )
        self.velocityOf = _constant(
            "velocityOf",
            (self.quantities, 3),
            {(velocity + i, i): 1.0 for i in axes},
        )
        # and what is written: twice the symmetric part of a tensor to the stress and,
        # as the rate of the strain, that part to the memory variables
        self.strainOf = _constant(
            "strainOf",
            (self.lifted, 3, 3),
            {
                (traction + VOIGT[i][j], i, j): 2.0 if i == j else 1.0
                for i in axes
                for j in axes
            },
        )
        self.spreadOf = _constant(
            "spreadOf", (self.lifted,), {(traction + i,): 1.0 for i in axes}
        )
        self.momentumOf = _constant(
            "momentumOf",
            (self.lifted, 3),
            {(velocity + i, i): 1.0 for i in axes},
        )
        memory = [
            block.offset
            for block in self.aderdg.extendedBlocks()
            if block.mechanism is not None
        ]
        self.memoryOf = None
        if memory:
            self.memoryOf = _constant(
                "memoryOf",
                (self.lifted, 3, 3),
                {
                    (offset + VOIGT[i][j], i, j): 1.0 if i == j else 0.5
                    for offset in memory
                    for i in axes
                    for j in axes
                },
            )
        self.normalOf = _constant(
            "normalOf", (3, FACE_NUMBERS), {(i, i): 1.0 for i in axes}
        )
        self._ofFace = {
            entry: _constant(
                f"faceFluxNumberOf({entry})", (FACE_NUMBERS,), {(entry,): 1.0}
            )
            for entry in range(SHEAR_TRACTION, NORMAL_VELOCITY + 1)
        }
        self._ofCell = {
            entry: _constant(
                f"cellFluxNumberOf({entry})", (CELL_NUMBERS,), {(entry,): 1.0}
            )
            for entry in range(CELL_NUMBERS)
        }

    @staticmethod
    def holds(aderdg):
        """Whether the flux of a face between two cells of a configuration is
        these numbers: an isotropic solid, the same in the whole cell, with one
        traction and one velocity at a face. Memory variables take the rate of
        the strain as it is; a solver that has them among the unknowns has their
        relaxation frequencies in the flux, and keeps the matrix."""
        blocks = aderdg.quantityBlocks()
        return (
            not aderdg.nodalMaterial
            and aderdg.isIsotropic()
            and face_block(blocks, FaceRole.TRACTION).group.kind
            is not QuantityKind.SCALAR
            and not extra_face_blocks(aderdg.extendedBlocks())
            and all(block.mechanism is None for block in blocks)
        )

    @staticmethod
    def counts():
        """How many numbers a face has, and a cell for all of its faces."""
        return FACE_NUMBERS, CELL_NUMBERS

    def _overModes(self, name, *columns):
        """A temporary with a row for every mode of a face."""
        aderdg = self.aderdg
        return aderdg.definedOnce(
            aderdg.nodalTemporary(name, (aderdg.num2DBasisFunctions(), *columns))
        )

    def _vector(self, name):
        """A temporary with an entry for every axis, one for the whole face."""
        return self.aderdg.definedOnce(Tensor(name, (3,), temporary=True))

    def flux(self, face, jump, product):
        """The statements that write what a matrix would make of the jump of the
        traces of a face, `jump` [mode, quantity], to `product` [mode, quantity]."""
        numbers = self.faceNumbers[face]

        def ofFace(entry):
            return numbers["k"] * self._ofFace[entry]["k"]

        def ofCell(entry):
            return self.cellNumbers["k"] * self._ofCell[entry]["k"]

        normal, stiffNormal = self._vector("faceNormal"), self._vector(
            "faceStiffNormal"
        )
        traction = self._overModes("faceTraction", 3)
        velocity = self._overModes("faceVelocity", 3)
        change = self._overModes("faceChange", 3)
        pressure = self._overModes("facePressure")
        speed = self._overModes("faceSpeed")
        extra = self._overModes("faceExtra")
        along = self._overModes("faceAlong")
        spread = self._overModes("faceSpread")
        pushed = self._overModes("facePushed")

        statements = [
            normal["i"] <= self.normalOf["ik"] * numbers["k"],
            traction["mi"] <= jump["mq"] * self.stressOf["qij"] * normal["j"],
            velocity["mi"] <= jump["mq"] * self.velocityOf["qi"],
            pressure["m"] <= traction["mi"] * normal["i"],
            speed["m"] <= velocity["mi"] * normal["i"],
            # the component of g along the normal
            along["m"] <= pressure["m"] * ofFace(NORMAL_TRACTION),
            along["m"] <= along["m"] + speed["m"] * ofFace(NORMAL_VELOCITY),
            # and g: the shear waves act on all of the traction and the velocity, which
            # is taken back along the normal
            extra["m"] <= along["m"] - pressure["m"] * ofFace(SHEAR_TRACTION),
            extra["m"] <= extra["m"] - speed["m"] * ofFace(SHEAR_VELOCITY),
            change["mi"] <= traction["mi"] * ofFace(SHEAR_TRACTION),
            change["mi"] <= change["mi"] + velocity["mi"] * ofFace(SHEAR_VELOCITY),
            change["mi"] <= change["mi"] + extra["m"] * normal["i"],
            # the flux of it
            spread["m"] <= along["m"] * ofCell(LAMBDA),
            pushed["m"] <= along["m"] * ofCell(SPEED_DIFFERENCE),
            stiffNormal["i"] <= normal["i"] * ofCell(MU),
            product["mp"] <= change["mi"] * self.strainOf["pij"] * stiffNormal["j"],
            product["mp"] <= product["mp"] + spread["m"] * self.spreadOf["p"],
            product["mp"]
            <= product["mp"]
            + change["mi"] * self.momentumOf["pi"] * ofCell(SHEAR_SPEED),
            product["mp"]
            <= product["mp"] + pushed["m"] * normal["i"] * self.momentumOf["pi"],
        ]
        if self.memoryOf is not None:
            statements.append(
                product["mp"]
                <= product["mp"] + change["mi"] * self.memoryOf["pij"] * normal["j"]
            )
        return statements

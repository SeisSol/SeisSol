# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""What the cells of a layer write on their faces, as one kernel on the device.

After its predictor, a cell holds the time integral of its unknowns over the
step, and their time derivatives. It writes the trace of the integral on each
of its faces, for its own corrector and that of a neighbour that takes the same
step. What else it writes depends on what is across the face (BufferType):

- the traces of the time derivatives, for a fault, or a neighbour that takes
  many steps within one of the cell and evaluates them over each of its own;
- the traces of the integral over each step of a neighbour that takes only a
  few within one of the cell;
- the trace of the integral once more, in a buffer of the face: where the face
  crosses to another rank, or where a neighbour takes several steps of the cell
  at once, in the first of these;
- that trace added to the buffer, in the others of these steps;
- the displacement of the face, on a surface that is asked for it.

A kernel for each of these runs over the faces that need it. In a layer with
few cells, its launch costs more than its work, and with local time stepping
most launches are for such layers. The one here runs over all cells, and every
cell says which of the items above it has on each face (Wanted).

It needs a code generator whose kernels can ask a bit of a number for the
condition of a statement (condition_bits in generate.py): with a truth value for
each output of a cell, the kernel would have twenty operands for these alone.
"""

import yateto.functions as yf
from kernels.aderdg.aderdg import SUBSTEPS_OF_KERNELS, claimBlocks, cloneOperand
from kernels.common import generate_kernel_name_prefix
from kernels.surface_displacement import addVelocity, velocitiesOf
from yateto import Tensor, simpleParameterSpace
from yateto.type import Datatype

# what a cell can write on a face beside the trace of the time integral, in the
# order of what it says of a face (Wanted)
KINDS = ("derivatives", "substeps", "copy", "sum", "displacement")


class Wanted:
    """Which of the outputs a cell has, as the conditions of the statements that
    write them: the bits of one number, `wantedOutputs`, with the KINDS of one
    face after the other (FaceWrites in FaceOutputs.h)."""

    def __init__(self):
        self.number = Tensor("wantedOutputs", (), datatype=Datatype.I32)

    def onFace(self, face, kind, statement):
        """`statement` for the cells that write `kind` on the face."""
        bit = face * len(KINDS) + KINDS.index(kind)
        target, value = statement
        return yf.assignIf(yf.bit(self.number[""], bit), target, value)


def outputStatements(aderdg, faceDisplacement, substepCount):
    """What a cell of the configuration `aderdg` writes on its faces: the
    statements, and the operands that a kernel finds through tables of pointers.
    `faceDisplacement` is the displacement of a face (surface_displacement.py),
    and `substepCount` says over how many steps of a neighbour with a smaller
    time step it integrates."""
    wanted = Wanted()
    statements = []
    tables = []
    for face in range(4):
        trace = aderdg.claimBlocks(aderdg.faceTraces[face])
        buffer = aderdg.claimBlocks(
            cloneOperand(aderdg.faceTrace, f"faceBuffers({face})")
        )
        # (the C++ code leaves no room behind this one)
        displacement = claimBlocks(
            cloneOperand(faceDisplacement, f"faceDisplacements({face})")
        )
        derivatives = [
            aderdg.claimBlocks(
                cloneOperand(derivative, f"faceBufferDerivatives({face},{k})")
            )
            for k, derivative in enumerate(aderdg.faceDerivativeTraces())
        ]
        substeps = aderdg.substepBuffers(
            f"faceBufferSubsteps({face},{{}})", substepCount
        )

        statements.append(
            trace["mq"] <= aderdg.traceMatrix[face][aderdg.t("ml")] * aderdg.I["lq"]
        )
        # (all orders of a face one after the other, so that they are under one
        # condition in the kernel)
        statements += [
            wanted.onFace(face, "derivatives", statement)
            for statement in aderdg.faceDerivativeStatements(face, derivatives)
        ]
        statements += [
            wanted.onFace(face, "substeps", statement)
            for statement in aderdg.faceSubstepsStatements(face, substeps)
        ]
        statements += [
            wanted.onFace(face, "copy", buffer["mq"] <= trace["mq"]),
            wanted.onFace(face, "sum", buffer["mq"] <= buffer["mq"] + trace["mq"]),
            wanted.onFace(
                face,
                "displacement",
                addVelocity(aderdg, displacement, velocitiesOf(aderdg, trace)),
            ),
        ]
        tables += [trace, buffer, displacement, *derivatives, *substeps]
    return statements, tables


def addKernels(generator, aderdg, faceDisplacement):
    """Adds the kernels for the configuration `aderdg`, one for each of
    SUBSTEPS_OF_KERNELS; `faceDisplacement` is the displacement of a face
    (surface_displacement.py)."""

    def outputs(member):
        statements, tables = outputStatements(
            aderdg, faceDisplacement, SUBSTEPS_OF_KERNELS[member]
        )
        return aderdg.overLayer("gpu", statements, tables=tables)

    generator.addFamily(
        f"{generate_kernel_name_prefix('gpu')}faceOutputs",
        simpleParameterSpace(len(SUBSTEPS_OF_KERNELS)),
        outputs,
        target="gpu",
    )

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
cell has a flag per face for each of the items above.
"""

import yateto.functions as yf
from kernels.aderdg.aderdg import cloneOperand
from kernels.common import generate_kernel_name_prefix
from kernels.surface_displacement import addVelocity, velocitiesOf
from yateto import Tensor
from yateto.type import Datatype

# what a cell can write on a face beside the trace of the time integral, in the
# order of the flags of a face
KINDS = ("derivatives", "substeps", "copy", "sum", "displacement")


def addKernels(generator, aderdg, faceDisplacement):
    """Adds the kernel for the configuration `aderdg`; `faceDisplacement` is the
    displacement of a face (surface_displacement.py)."""
    statements = []
    tables = []
    for face in range(4):
        trace = aderdg.faceTraces[face]
        buffer = cloneOperand(aderdg.faceTrace, f"faceBuffers({face})")
        displacement = cloneOperand(faceDisplacement, f"faceDisplacements({face})")
        derivatives = [
            cloneOperand(derivative, f"faceBufferDerivatives({face},{k})")
            for k, derivative in enumerate(aderdg.faceDerivativeTraces())
        ]
        substeps = aderdg.substepBuffers(f"faceBufferSubsteps({face},{{}})")
        needs = {
            kind: Tensor(f"faceWrites({face},{i})", (), datatype=Datatype.BOOL)
            for i, kind in enumerate(KINDS)
        }

        def where(kind, statement):
            target, value = statement
            return yf.assignIf(needs[kind][""], target, value)

        statements.append(
            trace["mq"] <= aderdg.traceMatrix[face][aderdg.t("ml")] * aderdg.I["lq"]
        )
        # (all orders of a face one after the other, so that they are under one
        # condition in the kernel)
        statements += [
            where("derivatives", statement)
            for statement in aderdg.faceDerivativeStatements(face, derivatives)
        ]
        statements += [
            where("substeps", statement)
            for statement in aderdg.faceSubstepsStatements(face, substeps)
        ]
        statements += [
            where("copy", buffer["mq"] <= trace["mq"]),
            where("sum", buffer["mq"] <= buffer["mq"] + trace["mq"]),
            where(
                "displacement",
                addVelocity(aderdg, displacement, velocitiesOf(aderdg, trace)),
            ),
        ]
        tables += [trace, buffer, displacement, *derivatives, *substeps]

    generator.add(
        f"{generate_kernel_name_prefix('gpu')}faceOutputs",
        aderdg.overLayer("gpu", statements, tables=tables),
        target="gpu",
    )

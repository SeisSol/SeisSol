# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""How a kernel on the device finds the data of the cells of its batch.

By default, it takes one table per operand, with a pointer for every cell of
the batch, which SeisSol records once per layer. The kernel then loads a pointer
for every operand of a cell before it can load anything of the operand.

A batch of all cells of a layer, in the order the layer stores them, needs no
table for what the cells hold themselves: the layer has it in arrays, so the
data of a cell follow from the start of an array, the number of the cell, and
the distance from one cell to the next. overLayer states the operands of such a
kernel that way. The distance is an argument of the kernel, since SeisSol lays
out what a cell holds: an operand may be a member of a larger struct.

A kernel that runs over some of the cells only, e.g. those with plasticity,
finds the data of all its operands by one list of the numbers of these cells:
overCells states its operands that way.

What a cell finds elsewhere -- the trace a neighbor wrote, a buffer that some
cells have and others do not -- stays in a table. The code that starts a kernel
hands it either form (see Core/Memory/Batch/BatchData.h).
"""

import copy

from yateto.ast.node import IndexedTensor
from yateto.type import RUNTIME, ChosenTensor, indexed, strided


def supported(exporter):
    """Whether the device code generator `exporter` takes operands with a
    distance of their own from one cell to the next (interface version 8 of
    yateto)."""
    return getattr(exporter, "INTERFACE_VERSION", 1) >= 8


def overLayer(statements, tables=()):
    """The statements of a kernel that runs over all cells of a layer, in the
    order the layer stores them: with every operand that a cell holds itself
    addressed by the number of the cell, and the ones in `tables` through a
    table of pointers as before."""
    return addressedBy(strided(stride=RUNTIME), statements, tables)


def overCells(statements, tables=()):
    """The statements of a kernel that runs over some cells of a layer, given
    by the list of their numbers (the elementIndices of the kernel): with every
    operand that a cell holds itself addressed by the number of the cell, and
    the ones in `tables` through a table with a pointer for every cell of the
    list."""
    return addressedBy(indexed(stride=RUNTIME), statements, tables)


def addressedBy(addressing, statements, tables=()):
    """The statements with every operand that differs from cell to cell
    addressed as `addressing` states, except for those in `tables`."""
    tables = {tensor.name() for tensor in tables}
    # one tensor per operand, whatever the number of its occurrences
    addressed = {}

    def ofCell(tensor):
        """Whether `tensor` is an operand that differs from cell to cell."""
        return not (
            tensor.temporary or tensor.is_compute_constant() or tensor.isPassedByValue()
        )

    def addressedTensor(tensor):
        name = tensor.name()
        if name not in addressed:
            addressed[name] = copy.copy(tensor)
            addressed[name].addressing = addressing
        return addressed[name]

    def address(node):
        if isinstance(node, IndexedTensor):
            tensor = node.tensor
            if isinstance(tensor, ChosenTensor):
                # a member of a family of constants, which a number of the cell
                # picks
                tensor.position = addressedTensor(tensor.position)
            elif ofCell(tensor) and tensor.name() not in tables:
                node.tensor = addressedTensor(tensor)
        for child in node:
            address(child)

    # the kernels for the host take the same statements with the tensors as
    # they are
    result = copy.deepcopy(statements)
    for statement in result:
        address(statement)
    return result

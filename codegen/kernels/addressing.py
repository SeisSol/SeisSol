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
overCells states its operands that way. What only such cells have at all lies in
the order of that list, and is found by the place in it.

What a cell finds elsewhere -- the trace a neighbor wrote, a buffer that some
cells have and others do not -- stays in a table. The code that starts a kernel
hands it either form (see Core/Memory/Batch/BatchData.h).
"""

import copy

from yateto.ast.node import IndexedTensor
from yateto.type import RUNTIME, indexed, strided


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
    inTables = names(tables)
    ofLayer = strided(stride=RUNTIME)
    return addressedBy(lambda name: None if name in inTables else ofLayer, statements)


def overCells(statements, ofThese=()):
    """The statements of a kernel that runs over some cells of a layer, given
    by the list of their numbers (the elementIndices of the kernel), where the
    cells hold all operands themselves. The operands `ofThese` are data that only
    the cells of the list have, one after the other in its order."""
    inOrder = names(ofThese)
    byPlace, byNumber = strided(stride=RUNTIME), indexed(stride=RUNTIME)
    return addressedBy(
        lambda name: byPlace if name in inOrder else byNumber, statements
    )


def names(tensors):
    """The set of the names of some tensors."""
    return {tensor.name() for tensor in tensors}


def ofCell(tensor):
    """Whether `tensor` is an operand that differs from cell to cell."""
    return not (
        tensor.temporary or tensor.is_compute_constant() or tensor.isPassedByValue()
    )


def addressedBy(addressingOf, statements):
    """The statements with every operand that differs from cell to cell
    addressed as `addressingOf` states for its name; one for which that is None
    stays as it is."""
    # one tensor per operand, whatever the number of its occurrences
    addressed = {}

    def address(node):
        if isinstance(node, IndexedTensor) and ofCell(node.tensor):
            name = node.tensor.name()
            addressing = addressingOf(name)
            if name not in addressed and addressing is not None:
                addressed[name] = copy.copy(node.tensor)
                addressed[name].addressing = addressing
            node.tensor = addressed.get(name, node.tensor)
        for child in node:
            address(child)

    # the kernels for the host take the same statements with the tensors as
    # they are
    result = copy.deepcopy(statements)
    for statement in result:
        address(statement)
    return result

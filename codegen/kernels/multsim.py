# SPDX-FileCopyrightText: 2019 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff

"""Tensors with a dimension for several simulations at once."""

from yateto.ast.node import IndexedTensor
from yateto.memory import DenseMemoryLayout
from yateto.type import Tensor


class OptionalDimTensor(Tensor):
    """A tensor that has one more dimension if its size is larger than one.

    So one formula describes a kernel for a single simulation and for several: the index
    of the simulation, ``optName``, need not be written.
    """

    # dimSize = 1 is considered optional
    def __init__(
        self,
        name,
        optName,
        optSize,
        optPos,
        shape,
        spp=None,
        memoryLayoutClass=DenseMemoryLayout,
        alignStride=False,
        temporary=False,
        datatype=None,
        namespace=None,
    ):
        self._optName = optName
        self._optSize = optSize
        self._optPos = optPos
        shape = self.insertOptDim(shape, (self._optSize,))
        super().__init__(
            name,
            shape,
            spp,
            memoryLayoutClass,
            alignStride,
            datatype=datatype,
            temporary=temporary,
            namespace=namespace,
        )

    def hasOptDim(self):
        """Whether the tensor has the additional dimension."""
        return self._optSize > 1

    def insertOptDim(self, sliceable, item):
        """``sliceable``, e.g. a shape or the names of the indices, with ``item`` at the
        place of the additional dimension; unchanged if there is none."""
        if self.hasOptDim():
            return sliceable[0 : self._optPos] + item + sliceable[self._optPos :]
        return sliceable

    def __getitem__(self, indexNames):
        indexNames = self.insertOptDim(indexNames, self._optName)
        return IndexedTensor(self, indexNames)

    def optName(self):
        """The name of the index of the additional dimension."""
        return self._optName

    def optSize(self):
        """The size of the additional dimension."""
        return self._optSize

    def optPos(self):
        """The position of the additional dimension."""
        return self._optPos

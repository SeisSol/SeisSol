# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Double precision for the outputs of a configuration in single precision."""

from kernels.multsim import OptionalDimTensor
from yateto import Tensor
from yateto.functions import cast
from yateto.type import Datatype


class Widening:
    """Takes what the kernels of the output read to double precision.

    The energies and the values at a point are sums of products of the unknowns.
    Such a sum may be small against its terms, and in single precision, few of
    its digits are right then. The unknowns themselves are the same numbers in
    double precision. So the kernels convert them first, and compute in double
    precision, with the constant matrices in double precision as well; which
    costs little, as the output is seldom and computed on the host.

    In a configuration in double precision, everything is so already: the
    kernels read the tensors as they are, and convert nothing.
    """

    #: the datatype of the results of the kernels, and of the operands that only
    #: they read
    datatype = Datatype.F64

    def __init__(self, precision):
        self._needed = precision not in ("d", "f64")

    def constant(self, tensor):
        """The constant matrix `tensor`, in double precision."""
        if not self._needed:
            return tensor
        layout = tensor.memoryLayout()
        return Tensor(
            f"{tensor.name()}F64",
            tensor.shape(),
            spp=tensor.values(),
            memoryLayoutClass=type(layout),
            alignStride=layout.alignedStride(),
            namespace=tensor.namespace,
            datatype=self.datatype,
        )

    def term(self, term):
        """The factor `term` of a product, in double precision."""
        return cast(term, self.datatype) if self._needed else term

    def copy(self, tensor):
        """For a tensor that a kernel reads more than once: the tensor to read in
        its place, and the assignments the kernel starts with to fill it."""
        if not self._needed:
            return tensor, []
        shape = list(tensor.shape())
        if tensor.hasOptDim():
            del shape[tensor.optPos()]
        copy = OptionalDimTensor(
            f"{tensor.name()}F64",
            tensor.optName(),
            tensor.optSize(),
            tensor.optPos(),
            tuple(shape),
            alignStride=True,
            temporary=True,
            datatype=self.datatype,
        )
        # (other letters than optName(), the index of the fused simulations)
        indices = "abcdefgh"[: len(shape)]
        return copy, [copy[indices] <= cast(tensor[indices], self.datatype)]

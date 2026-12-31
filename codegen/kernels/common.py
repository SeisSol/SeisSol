# SPDX-FileCopyrightText: 2024 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Small helpers for the files that describe kernels."""

import numpy as np
from yateto import Tensor
from yateto.memory import DenseMemoryLayout


def generate_kernel_name_prefix(target):
    """What the names of the kernels for ``target`` begin with: ``gpu_`` on a device,
    nothing on the host."""
    return f"{target}_" if target == "gpu" else ""


def cold_kernel_attrs(target="cpu"):
    """The attributes of a kernel that only setup or output run.

    On the host, such a kernel also takes its operands as views, through
    runtime.h: code that calls it hands over values together with the layout
    they are in, which need not be the one of the configuration it computes
    for.
    """
    return {"operands": "runtime"} if target == "cpu" else None


def tensor_to_numpy(tensor):
    """The values of a constant tensor as a dense array."""
    np_tensor = np.zeros(tensor.shape())
    # a tensor without a single nonzero carries no values at all
    for indices in tensor.values() or {}:
        np_tensor[indices] = np.float64(tensor._values[indices])
    return np_tensor


def numpy_to_tensor(
    name,
    np_array,
    memoryLayoutClass=DenseMemoryLayout,
    alignStride=False,
    namespace=None,
):
    """A constant tensor with the nonzero values of an array."""

    spp = {}
    nnz_count = np.count_nonzero(np_array)
    nnz_indices = np.array(np.nonzero(np_array))
    for i in range(nnz_count):
        index = tuple(nnz_indices[:, i])
        spp[index] = str(np_array[index])

    return Tensor(name, np_array.shape, spp, memoryLayoutClass, alignStride, namespace)

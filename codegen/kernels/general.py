# SPDX-FileCopyrightText: 2024 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Kernels and matrices that do not depend on the configuration."""

from kernels.basis import shared
from yateto import Tensor
from yateto.input import parseJSONMatrixFile


def addStiffnessTensor(generator):
    """Adds the kernel for Christoffel's matrix, which gives the wave speeds of a
    stiffness tensor in a direction."""
    stiffnessTensor = Tensor("stiffnessTensor", (3, 3, 3, 3))
    direction = Tensor("direction", (3,))
    christoffel = Tensor("christoffel", (3, 3))

    computeChristoffel = (
        christoffel["ik"] <= stiffnessTensor["ijkl"] * direction["j"] * direction["l"]
    )
    generator.add("computeChristoffel", computeChristoffel)


def includeMatrices(matricesDir):
    """The matrices that the C++ code reads although no kernel uses them."""
    matrices = parseJSONMatrixFile(shared(matricesDir, "sampling_directions.json"))
    return set([matrices.samplingDirections])

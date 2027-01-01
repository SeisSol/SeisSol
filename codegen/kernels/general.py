# SPDX-FileCopyrightText: 2024 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

from yateto import Tensor


def includeTensors():
    """The tensors that the code uses without a kernel."""
    return {Tensor("stiffnessTensor", (3, 3, 3, 3))}

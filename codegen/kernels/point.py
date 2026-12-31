# SPDX-FileCopyrightText: 2019 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff
# SPDX-FileContributor: Sebastian Wolf

"""The kernels for single points in a cell: point sources and receivers."""

from kernels.common import cold_kernel_attrs
from kernels.multsim import OptionalDimTensor
from kernels.quantities import moment_tensor_selector
from yateto import Scalar, Tensor


def addKernels(generator, aderdg):
    """Adds the kernels of a configuration."""
    num3DBasisFunctions = aderdg.num3DBasisFunctions()
    numQuantities = aderdg.numQuantities()
    # Point sources
    mStiffnessTensor = Tensor("stiffnessTensor", (3, 3, 3, 3))
    mNormal = Tensor("mNormal", (3,))
    mArea = Scalar("mArea")
    basisFunctionsAtSource = Tensor("basisFunctionsAtSource", (num3DBasisFunctions,))
    mInvJInvPhisAtSources = Tensor(
        "mInvJInvPhisAtSources", (num3DBasisFunctions,), alignStride=True
    )
    JInv = Scalar("JInv")

    generator.add(
        "computeMInvJInvPhisAtSources",
        mInvJInvPhisAtSources["k"]
        <= JInv * aderdg.db.M3inv["kl"] * basisFunctionsAtSource["l"],
        attrs=cold_kernel_attrs(),
    )

    # extract the moment tensor entries in SeisSol ordering
    # i.e.: (xx, yy, zz, xy, yz, xz); a scalar stress (acoustic) takes xx only
    momentToNRF_spp = moment_tensor_selector(aderdg.quantityBlocks())
    momentToNRF = Tensor("momentToNRF", (numQuantities, 3, 3), spp=momentToNRF_spp)

    rotateNRF = Tensor("rotateNRF", (3, 3))
    momentNRFKernel = (
        momentToNRF["tpq"]
        * mArea
        * mStiffnessTensor["pqIj"]
        * mNormal["j"]
        * rotateNRF["Ii"]
    )

    tensorNRF = Tensor("tensorNRF", (numQuantities, 3))

    generator.add(
        "transformNRF",
        tensorNRF["ti"] <= momentNRFKernel,
        attrs=cold_kernel_attrs(),
    )

    update = Tensor("update", (numQuantities,))

    if aderdg.Q.hasOptDim():
        generator.add(
            "addPointSource",
            aderdg.Q["kt"]
            <= aderdg.Q["kt"]
            + mInvJInvPhisAtSources["k"] * update["t"] * aderdg.oneSimToMultSim["s"],
        )
    else:
        generator.add(
            "addPointSource",
            aderdg.Q["kt"] <= aderdg.Q["kt"] + mInvJInvPhisAtSources["k"] * update["t"],
        )

    # Receiver output, in double precision (see Widening)
    widening = aderdg.widening()
    basisFunctionsAtPoint = Tensor(
        "basisFunctionsAtPoint", (num3DBasisFunctions,), datatype=widening.datatype
    )
    basisFunctionDerivativesAtPoint = Tensor(
        "basisFunctionDerivativesAtPoint",
        (num3DBasisFunctions, 3),
        datatype=widening.datatype,
    )
    QAtPoint = OptionalDimTensor(
        "QAtPoint",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numQuantities,),
        datatype=widening.datatype,
    )
    evaluateDOFSAtPoint = (
        QAtPoint["p"] <= widening.term(aderdg.Q["kp"]) * basisFunctionsAtPoint["k"]
    )
    generator.add("evaluateDOFSAtPoint", evaluateDOFSAtPoint, attrs=cold_kernel_attrs())
    QDerivativeAtPoint = OptionalDimTensor(
        "QDerivativeAtPoint",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numQuantities, 3),
        datatype=widening.datatype,
    )
    evaluateDerivativeDOFSAtPoint = (
        QDerivativeAtPoint["pd"]
        <= widening.term(aderdg.Q["kp"]) * basisFunctionDerivativesAtPoint["kd"]
    )
    generator.add(
        "evaluateDerivativeDOFSAtPoint",
        evaluateDerivativeDOFSAtPoint,
        attrs=cold_kernel_attrs(),
    )

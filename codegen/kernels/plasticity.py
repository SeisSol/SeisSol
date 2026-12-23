# SPDX-FileCopyrightText: 2017 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff

import numpy as np
import yateto.functions as yf
from kernels.common import (
    cold_kernel_attrs,
    generate_kernel_name_prefix,
    tensor_to_numpy,
)
from kernels.multsim import OptionalDimTensor
from yateto import Tensor
from yateto.input import parseJSONMatrixFile


def largestNodalNorm(v, squaredNorms):
    """A bound of the norms of sum_l v_kl q_l, of what the coefficients q_l
    give at the nodes k of a cell, by the squared norms of the coefficients.

    Where the values v_kl of the basis functions at a node are weights, that
    is, none is negative and their sum is one, as in the Bernstein basis, the
    value at a node is a mean of the coefficients, and hence not larger than the
    largest of them. In the other bases, it is not larger than
    sum_l max_k |v_kl| |q_l|."""
    values = tensor_to_numpy(v)
    if values.min() > -1e-10 and np.allclose(values.sum(axis=1), 1):
        return yf.sqrt(yf.max(squaredNorms["l"], "l"))
    largest = np.abs(values).max(axis=0)
    weights = Tensor(
        "plLargestValue",
        largest.shape,
        spp={(i,): repr(float(value)) for i, value in enumerate(largest)},
    )
    return yf.sqrt(squaredNorms["l"]) * weights["l"]


def addKernels(generator, aderdg, matricesDir, PlasticityMethod, targets):
    # Load matrices
    db = parseJSONMatrixFile(
        f"{matricesDir}/plasticity-{PlasticityMethod}-matrices-{aderdg.order}.json",
        clones=dict(),
        alignStride=aderdg.alignStride,
    )
    numNodes = db.v.shape()[0]

    num3DBasisFunctions = aderdg.num3DBasisFunctions()
    sShape = (num3DBasisFunctions, 6)
    QStress = OptionalDimTensor(
        "QStress",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        sShape,
        alignStride=True,
    )

    iShape = (numNodes, 6)

    initialLoading = OptionalDimTensor(
        "initialLoading",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        iShape,
    )

    QStressNodal = OptionalDimTensor(
        "QStressNodal",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        iShape,
        alignStride=True,
    )
    meanStress = OptionalDimTensor(
        "meanStress",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numNodes,),
        alignStride=True,
    )
    secondInvariant = OptionalDimTensor(
        "secondInvariant",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numNodes,),
        alignStride=True,
    )

    QEtaNodal = OptionalDimTensor(
        "QEtaNodal",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numNodes,),
        alignStride=True,
    )
    QEtaNodalProject = OptionalDimTensor(
        "QEtaNodalProject",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (aderdg.num3DQuadraturePoints(),),
        alignStride=True,
    )

    selectBulkAverage = Tensor(
        "selectBulkAverage", (6,), spp={(i,): str(1.0 / 3.0) for i in range(3)}
    )
    selectBulkNegative = Tensor(
        "selectBulkNegative", (6,), spp={(i,): "-1.0" for i in range(3)}
    )
    weightSecondInvariant = Tensor(
        "weightSecondInvariant",
        (6,),
        spp={(i,): str(1.0 / 2.0) if i < 3 else "1.0" for i in range(6)},
    )

    generator.add(
        "plComputeMean",
        meanStress["k"] <= QStressNodal["kq"] * selectBulkAverage["q"],
    )
    generator.add(
        "plSubtractMean",
        QStressNodal["kp"]
        <= QStressNodal["kp"] + meanStress["k"] * selectBulkNegative["p"],
    )
    generator.add(
        "plComputeSecondInvariant",
        secondInvariant["k"]
        <= QStressNodal["kq"] * QStressNodal["kq"] * weightSecondInvariant["q"],
    )

    # What the waves add to the stress at the nodes of a cell at most, in the norm
    # sqrt(0.5 s_ij s_ij): where that stays below the yield margin of the cell
    # (model::PlasticityData), none of its nodes yields.
    squaredModes = OptionalDimTensor(
        "plSquaredModes",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num3DBasisFunctions,),
        alignStride=True,
        temporary=True,
    )
    stressBound = OptionalDimTensor(
        "stressBound",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (),
    )
    generator.add(
        "plBoundStress",
        [
            squaredModes["l"]
            <= QStress["lq"] * QStress["lq"] * weightSecondInvariant["q"],
            stressBound[""] <= largestNodalNorm(db.v, squaredModes),
        ],
    )

    # for the "old" output
    nodalVar = OptionalDimTensor(
        "nodalVar",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numNodes,),
        alignStride=True,
    )
    modalVar = OptionalDimTensor(
        "modalVar",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (num3DBasisFunctions,),
        alignStride=True,
    )
    generator.add(
        "plOutput",
        modalVar["k"] <= db.vInv["kl"] * nodalVar["l"],
    )
    # end for the "old" output

    if QEtaNodal.shape() == QEtaNodalProject.shape():
        generator.add(
            "plProject",
            QEtaNodalProject["l"] <= QEtaNodal["l"],
            attrs=cold_kernel_attrs(),
        )
    else:
        generator.add(
            "plProject",
            QEtaNodalProject["p"]
            <= aderdg.db.evalAtQP[aderdg.t("pk")] * db.vInv["kl"] * QEtaNodal["l"],
            attrs=cold_kernel_attrs(),
        )

    for target in targets:
        name_prefix = generate_kernel_name_prefix(target)

        generator.add(
            f"{name_prefix}plConvertToNodal",
            QStressNodal["kp"] <= db.v["kl"] * QStress["lp"] + initialLoading["kp"],
            target=target,
        )

        generator.add(
            f"{name_prefix}plConvertToModal",
            QStress["kp"] <= QStress["kp"] + db.vInv["kl"] * QStressNodal["lp"],
            target=target,
            attrs={"flags": True},
        )

    # what the plastic strain of a cell is kept in: its components, like the nodal stress, and what
    # accumulates of it (cf. LTSPlasticity::PStrain)
    return QStressNodal, QEtaNodal


def includeTensors(matricesDir, aderdg, PlasticityMethod, includeTensors):
    db = parseJSONMatrixFile(
        f"{matricesDir}/plasticity-{PlasticityMethod}-matrices-{aderdg.order}.json",
        clones=dict(),
        alignStride=aderdg.alignStride,
    )
    includeTensors.add(db.vNodes)

    numNodes = db.v.shape()[0]

    yieldFactor = OptionalDimTensor(
        "yieldFactor",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (numNodes,),
        alignStride=True,
    )
    includeTensors.add(yieldFactor)

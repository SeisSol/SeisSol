# SPDX-FileCopyrightText: 2024 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The kernels that take the unknowns to the nodes of the mesh outputs."""

import yateto.functions as yf
from kernels.basis import shared
from kernels.common import cold_kernel_attrs, generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from yateto import Scalar, Tensor, simpleParameterSpace
from yateto.input import parseJSONMatrixFile


def volumePointCount(degree):
    """The number of nodes of a tetrahedron of the output, which grows with its degree."""
    return ((degree + 1) * (degree + 2) * (degree + 3)) // 6


def facePointCount(degree):
    """The number of nodes of a triangle of the output, which grows with its degree."""
    return ((degree + 1) * (degree + 2)) // 2


def addKernels(
    generator,
    aderdg,
    PlasticityMethod,
    matricesDir,
    plasticStrain,
    faceDisplacement,
    include_tensors,
):
    """The kernels that take what a cell or a face stores to the points of the output.

    An output reads one column of a tensor, of one of the fused simulations: a quantity of the
    unknowns, a component of the plastic strain or of the displacement of a face. The kernels
    select* pick it, with a member per column that takes it by a slice. So the code that writes
    the output hands over the tensor as a whole, and only the generated code knows how it is laid
    out. The kernels project* take the column to the points of an output degree.

    The two are kernels of their own, as the one has a member per column and the other a member
    per degree; a single kernel would need one for every pair of them.

    `plasticStrain` are the tensors the plastic strain is kept in, its components and what
    accumulates of it (cf. kernels.plasticity), and `faceDisplacement` is the one of the
    displacement (cf. kernels.surface_displacement). All kernels run on the host only.
    """
    # The projection matrices are built at run time (cf. seissol::numerical::projection), since
    # they depend on the output refinement. They are therefore declared as dense tensors of the
    # right shape only -- deriving a sparsity pattern from the unrefined case would be wrong.
    #
    # The nodal-to-modal transforms (vInv, MV2nTo2m) are folded into the run-time matrices, so
    # the nodal kernels only differ from the modal ones in the number of columns.
    plasticityDB = parseJSONMatrixFile(
        f"{matricesDir}/plasticity-{PlasticityMethod}-matrices-{aderdg.order}.json",
        clones=dict(),
        alignStride=aderdg.alignStride,
    )

    order = aderdg.order
    volumeBasisCount = aderdg.num3DBasisFunctions()
    volumeNodeCount = plasticityDB.v.shape()[0]
    # the face displacement is stored at the nodes2D points; these are unisolvent, hence the
    # node count coincides with the number of 2D basis functions
    faceNodeCount = aderdg.num2DBasisFunctions()

    maxOrder = 8
    rangeLimit = maxOrder + 1

    def collection(name, points, columns):
        return [
            Tensor(f"{name}({order},{i})", (points(i), columns), alignStride=True)
            for i in range(rangeLimit)
        ]

    # volume basis -> volume points
    collvv = collection("collvv", volumePointCount, volumeBasisCount)
    # volume basis -> face points (the face is selected via the run-time matrix)
    collvf = collection("collvf", facePointCount, volumeBasisCount)
    # volume nodes -> volume points
    collnv = collection("collnv", volumePointCount, volumeNodeCount)
    # face nodes -> face points
    collnf = collection("collnf", facePointCount, faceNodeCount)

    # a column, in the volume basis, at the volume nodes and at the face nodes
    qb = Tensor("qb", (volumeBasisCount,))
    qn = Tensor("qn", (volumeNodeCount,))
    pn = Tensor("pn", (faceNodeCount,))
    # its values at the points
    xv = [Tensor(f"xv({i})", (volumePointCount(i),)) for i in range(rangeLimit)]
    xf = [Tensor(f"xf({i})", (facePointCount(i),)) for i in range(rangeLimit)]

    # one for the fused simulation to select, zero for the others. (Without fused simulations no
    # kernel reads it. The code that calls them names it all the same.)
    simselect = Tensor("simselect", (aderdg.multipleSimulations,))
    include_tensors.add(simselect)

    def ofSimulation(term):
        if aderdg.Q.hasOptDim():
            return simselect[aderdg.Q.optName()] * term
        return term

    def column(term, index, position):
        # the slice leaves a dimension of length one, which the sum drops
        return yf.sum(ofSimulation(term.subslice(index, position, position + 1)), index)

    attrs = cold_kernel_attrs("cpu")

    # (the time integrals the output takes of the unknowns are laid out like them)
    generator.addFamily(
        "selectQuantity",
        simpleParameterSpace(aderdg.Q.shape()[-1]),
        lambda k: qb["b"] <= column(aderdg.Q["bk"], "k", k),
        attrs=attrs,
    )

    strain, accumulated = plasticStrain
    strainComponents = strain.shape()[-1]
    generator.addFamily(
        "selectPlasticStrain",
        simpleParameterSpace(strainComponents + 1),
        lambda k: qn["n"]
        <= (
            column(strain["nk"], "k", k)
            if k < strainComponents
            else ofSimulation(accumulated["n"])
        ),
        attrs=attrs,
    )

    generator.addFamily(
        "selectDisplacement",
        simpleParameterSpace(faceDisplacement.shape()[-1]),
        lambda k: pn["n"] <= column(faceDisplacement["nk"], "k", k),
        attrs=attrs,
    )

    generator.addFamily(
        "projectBasisToVtkVolume",
        simpleParameterSpace(rangeLimit),
        lambda i: xv[i]["p"] <= collvv[i]["pb"] * qb["b"],
        attrs=attrs,
    )
    generator.addFamily(
        "projectNodalToVtkVolume",
        simpleParameterSpace(rangeLimit),
        lambda i: xv[i]["p"] <= collnv[i]["pn"] * qn["n"],
        attrs=attrs,
    )
    generator.addFamily(
        "projectNodalToVtkFace",
        simpleParameterSpace(rangeLimit),
        lambda i: xf[i]["p"] <= collnf[i]["pn"] * pn["n"],
        attrs=attrs,
    )
    generator.addFamily(
        "projectBasisToVtkFaceFromVolume",
        simpleParameterSpace(rangeLimit),
        lambda i: xf[i]["p"] <= collvf[i]["pb"] * qb["b"],
        attrs=attrs,
    )


def addIntegration(generator, aderdg, targets):
    """The time integral of the unknowns, for the outputs that show it (int-*) or its derivatives
    (eps*): every time step adds the unknowns it leaves times its width. Only the device takes a
    kernel for it; the host adds up entry by entry (see IntegrationStage).

    The integral is stored as the unknowns are, so its tensor has to have their layout.
    """
    if "gpu" not in targets:
        return
    integral = OptionalDimTensor(
        "QIntegral",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        (aderdg.num3DBasisFunctions(), aderdg.numQuantities()),
        alignStride=True,
    )
    assert integral.shape() == aderdg.Q.shape()
    generator.add(
        f"{generate_kernel_name_prefix(target='gpu')}integrateDofs",
        integral["kp"] <= integral["kp"] + Scalar("timestep") * aderdg.Q["kp"],
        target="gpu",
    )


def includeTensors(matricesDir, includeTensors):
    """Adds the matrices that the C++ code reads although no kernel uses them."""
    vtkbase = parseJSONMatrixFile(shared(matricesDir, "vtkbase.json"))
    for x in vtkbase.__dict__:
        if isinstance(vtkbase.__dict__[x], dict):
            for y in vtkbase.__dict__[x]:
                includeTensors.add(vtkbase.__dict__[x][y])
        else:
            includeTensors.add(vtkbase.__dict__[x])

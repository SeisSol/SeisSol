#!/usr/bin/env python3

"""Generates the kernels of SeisSol, called by the build. Yateto writes the C++ code of
the formulas that the files in kernels/ describe."""

# SPDX-FileCopyrightText: 2019 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff
# SPDX-FileContributor: Sebastian Wolf

import argparse
import importlib.util
import json
import os
import re
import sys

import kernels.addressing
import kernels.arch
import kernels.basis
import kernels.coefficients
import kernels.configboundary
import kernels.depfile
import kernels.dynamic_rupture
import kernels.general
import kernels.material
import kernels.memlayout
import kernels.nodalbc
import kernels.output
import kernels.plasticity
import kernels.point
import kernels.quantities
import kernels.sponge
import kernels.surface_displacement
import kernels.vtkproject
import yateto
from yateto import (
    DeviceArchDefinition,
    Generator,
    GlobalRoutineCache,
    HostArchDefinition,
    NamespacedGenerator,
    deriveArchitecture,
    fixArchitectureGlobal,
    gemm_configuration,
)
from yateto.ast.cost import BoundingBoxCostEstimator, FusedGemmsBoundingBoxCostEstimator
from yateto.gemm_configuration import GeneratorCollection
from yateto.metagen import MetaGenerator

# The code is generated in steps, which a build runs as commands of their own, and so at the same
# time where it can. Every configuration is a step: it writes its code into its directory, and
# what the shared step needs to know of it -- what the metagen reports, and its routines, written
# already -- into EXCHANGE_FILE there. The shared step writes what the configurations share: the
# headers of the metagen, general/, the routines of all of them, and the headers that include
# those of every configuration. --mode collect lists the files of every step in steps.json.
STEP_ALL = "__all__"
STEP_SHARED = "__shared__"
EXCHANGE_FILE = "codegen.json"
# the tables of the factored star (kernels.coefficients), written by the step of the first
# configuration
COEFFICIENTS_FILE = "coefficients.h"
# the layout of the operator of a configuration (OperatorTables), one per configuration
LAYOUT_FILE = "operatorlayout.h"


def config_name(equations, numMechanisms, order, precision, multipleSimulations):
    """The name of a configuration, as cmake/confignames.cmake and seissol::configName write it:
    <material>[-m<mechanisms>]-o<order>-<f32|f64>[-s<fused simulations>]."""
    name = "viscoelastic" if equations == "viscoelastic2" else equations
    if numMechanisms > 0:
        name += f"-m{numMechanisms}"
    name += f"-o{order}-" + ("f64" if precision in ["d", "f64"] else "f32")
    if multipleSimulations != 1:
        name += f"-s{multipleSimulations}"
    return name


def config_type(name):
    """The C++ type of the configuration named `name`, as cmake/confignames.cmake gives it: its
    parts capitalized and joined, after Config, e.g. ConfigViscoelasticM3O6F64."""
    return "Config" + "".join(part[:1].upper() + part[1:] for part in name.split("-"))


def load_configs(cmdLineArgs):
    """The configurations to generate, in the order of their ids.

    Each one names the C++ type it is generated for (`key`), its name and the arguments it differs
    in from the command line. Without --configs, it is the one configuration that the command line
    describes, generated for the type of its name. The quadrature rule of the dynamic rupture faces
    is the one of the command line for all of them.
    """
    if cmdLineArgs.configs is not None:
        with open(cmdLineArgs.configs) as file:
            return json.load(file)
    name = config_name(
        cmdLineArgs.equations,
        cmdLineArgs.numMechanisms,
        cmdLineArgs.order,
        cmdLineArgs.precision,
        cmdLineArgs.multipleSimulations,
    )
    return [
        {
            "key": f"seissol::{config_type(name)}",
            "name": name,
            "equations": cmdLineArgs.equations,
            "order": cmdLineArgs.order,
            "precision": cmdLineArgs.precision,
            "numMechanisms": cmdLineArgs.numMechanisms,
            "multipleSimulations": cmdLineArgs.multipleSimulations,
            "solver": cmdLineArgs.solver,
        }
    ]


def config_folders(configs):
    """The directory of each configuration, below the output directory: its name."""
    folders = [config["name"] for config in configs]
    for folder in folders:
        if folders.count(folder) > 1:
            raise RuntimeError(f"Two configurations would be generated into {folder}.")
        if folder == "general":
            raise RuntimeError("No configuration can be named general.")
    return folders


# gemmforge and chainforge know the plain targets of some NVIDIA architectures only; they also have
# no use for the instructions of an arch- or family-specific target
FORGE_NVIDIA_ARCHS = (60, 61, 62, 70, 71, 75, 80, 86, 89, 90, 100, 120)


def forge_device_arch(device_arch):
    """The NVIDIA architecture gemmforge and chainforge generate the routines for.

    An arch- or family-specific target (sm_90a, sm_100f) is generated for as its plain one; an
    architecture they do not know (sm_87, sm_103, sm_107, sm_110, sm_121, ...), as the newest one
    they know of no higher compute capability, whose limits (e.g. of the shared memory of a block)
    the architecture also keeps. The compilation is for the given target all the same.
    """
    match = re.fullmatch(r"sm_(\d+)[af]?", device_arch or "")
    if match is None:
        return device_arch
    level = int(match.group(1))
    known = [arch for arch in FORGE_NVIDIA_ARCHS if arch <= level]
    return f"sm_{known[-1]}" if known else device_arch


def main():
    """Reads the command line, and generates the steps that it asks for or lists their
    files."""

    cmdLineParser = argparse.ArgumentParser()
    cmdLineParser.add_argument("--equations")
    cmdLineParser.add_argument("--matricesDir")
    cmdLineParser.add_argument(
        "--basis", choices=kernels.basis.NAMES, default=kernels.basis.NAMES[0]
    )
    cmdLineParser.add_argument("--outputDir")
    cmdLineParser.add_argument("--host_arch")
    cmdLineParser.add_argument("--device_backend", default=None)
    cmdLineParser.add_argument("--device_arch", default=None)
    cmdLineParser.add_argument("--device_vendor", default=None)
    cmdLineParser.add_argument("--order", type=int)
    cmdLineParser.add_argument(
        "--precision", type=str, choices=["s", "d", "f32", "f64"]
    )
    cmdLineParser.add_argument("--numMechanisms", type=int)
    cmdLineParser.add_argument("--vectorsize", default=0, type=int)
    cmdLineParser.add_argument("--alignment", default=0, type=int)
    cmdLineParser.add_argument("--memLayout")
    cmdLineParser.add_argument("--damage_points", type=str, choices=["sq3", "sq"])
    cmdLineParser.add_argument("--multipleSimulations", type=int)
    cmdLineParser.add_argument("--PlasticityMethod")
    cmdLineParser.add_argument(
        "--material_points",
        type=str,
        choices=list(kernels.material.SETS),
        default=kernels.material.SETS[0],
    )
    cmdLineParser.add_argument("--material_nodal", action="store_true", default=False)
    cmdLineParser.add_argument(
        "--material_narrow_derivatives", action="store_true", default=False
    )
    cmdLineParser.add_argument(
        "--material_operator",
        type=str,
        choices=list(kernels.coefficients.OPERATOR_FORMS),
        default=kernels.coefficients.OPERATOR_FORMS[0],
    )
    cmdLineParser.add_argument("--gemm_tools")
    cmdLineParser.add_argument("--device_codegen")
    cmdLineParser.add_argument("--drQuadRule")
    cmdLineParser.add_argument("--factored_star", action="store_true", default=False)
    cmdLineParser.add_argument("--curvilinear", action="store_true", default=False)
    cmdLineParser.add_argument("--executable_libxsmm", default="")
    cmdLineParser.add_argument("--executable_pspamm", default="")
    cmdLineParser.add_argument(
        "--solver",
        type=str,
        choices=["linearck", "linearckanelastic", "nonlinearck", "stp"],
    )

    # "dry run" parameter for use directly in CMake (before building)
    cmdLineParser.add_argument(
        "--mode", type=str, choices=["collect", "codegen"], default="codegen"
    )
    # what to generate (see STEPS): a configuration, by its directory; what the configurations share
    # (__shared__); or all of it, one after the other (__all__)
    cmdLineParser.add_argument("--codegen_target", type=str, default=STEP_ALL)
    # the configurations to generate, in the order of their ids; without it, the one that the
    # arguments above describe, under the key of its type
    cmdLineParser.add_argument("--configs", type=str, default=None)
    # the frameworks to write the unit tests of the kernels for, comma-separated, or none
    cmdLineParser.add_argument("--unit_tests", type=str, default="doctest")
    # the number of files the routines of the device are spread over
    cmdLineParser.add_argument("--device_shards", type=int, default=1)
    # lay the tensors out by the rule that the device code generator states (DEVICE_LAYOUT_RULE)
    cmdLineParser.add_argument(
        "--device_layout_rule", action="store_true", default=False
    )

    cmdLineArgs = cmdLineParser.parse_args()

    # everything reads the matrices of the basis from here on; what does not
    # depend on the basis is found through kernels.basis.shared
    cmdLineArgs.matricesDir = kernels.basis.directory(
        cmdLineArgs.matricesDir, cmdLineArgs.basis
    )
    stated = kernels.basis.Basis(cmdLineArgs.matricesDir).name
    if stated != cmdLineArgs.basis:
        raise ValueError(
            f"the matrices in {cmdLineArgs.matricesDir} are those of the {stated} "
            f"basis, not of the {cmdLineArgs.basis} basis"
        )

    # what a step reads, for the build to run it again when that changes (see kernels.depfile)
    recorder = None
    if cmdLineArgs.mode == "codegen" and cmdLineArgs.codegen_target != STEP_ALL:
        recorder = kernels.depfile.InputRecorder(
            [os.path.dirname(os.path.abspath(__file__))]
            + ([cmdLineArgs.matricesDir] if cmdLineArgs.matricesDir else [])
        )

    # derive the compute platform
    gpu_platforms = ["cuda", "hip", "hipsycl", "acpp", "oneapi"]
    targets = ["gpu", "cpu"] if cmdLineArgs.device_backend in gpu_platforms else ["cpu"]

    if cmdLineArgs.vectorsize == 0:
        cmdLineArgs.vectorsize = None

    configs = load_configs(cmdLineArgs)
    # the arguments of each configuration: those of the command line, overridden by the fields of
    # the configuration
    configArgs = [
        argparse.Namespace(
            **{
                **vars(cmdLineArgs),
                **{
                    key: value
                    for key, value in config.items()
                    if key not in ("key", "name")
                },
            }
        )
        for config in configs
    ]

    # the architecture the code generators generate for (see forge_device_arch)
    deviceCodegenList = re.split(
        r"[,;]", (cmdLineArgs.device_codegen or "").replace(" ", "")
    )
    forgeArch = (
        "gemmforge-chainforge" in deviceCodegenList
        and "tensorforge" not in deviceCodegenList
    )
    if (
        forgeArch
        and forge_device_arch(cmdLineArgs.device_arch) != cmdLineArgs.device_arch
    ):
        print(
            f"gemmforge and chainforge generate for {forge_device_arch(cmdLineArgs.device_arch)} "
            f"(the build is for {cmdLineArgs.device_arch}).",
            file=sys.stderr,
        )

    # the device code generator whose rule lays the tensors out, if the build follows one
    layoutExporter = None
    if cmdLineArgs.device_layout_rule:
        if "gpu" not in targets or "tensorforge" not in deviceCodegenList:
            raise RuntimeError(
                "The device layout rule is the one that TensorForge states for its kernels on GPUs: "
                "it needs a GPU build with TensorForge."
            )
        if cmdLineArgs.vectorsize or cmdLineArgs.alignment:
            raise RuntimeError(
                "The device layout rule decides what the tensors are padded to and start on: it "
                "cannot be combined with OVERRIDE_VECTORSIZE or OVERRIDE_ALIGNMENT."
            )
        import tensorforge

        layoutExporter = tensorforge.get_routine_generator(yateto)

    def deriveWith(args, vectorsize):
        host = HostArchDefinition(args.host_arch, args.precision, vectorsize, None)
        device = None

        if args.device_backend != "none":
            device = DeviceArchDefinition(
                forge_device_arch(args.device_arch) if forgeArch else args.device_arch,
                args.device_vendor,
                args.device_backend,
                args.precision,
                vectorsize,
            )

        return deriveArchitecture(host, device), host, device

    def deriveArchitectureOf(args):
        arch, host_arch, device_arch = deriveWith(args, args.vectorsize)

        if layoutExporter is not None:
            # before any tensor is declared, since its layout is built then
            rule = kernels.arch.layout_rule(
                layoutExporter, arch, args.multipleSimulations
            )
            arch.setLayoutRule(rule)
            print(f"Laying the tensors out by {rule}.", file=sys.stderr)
            return arch, host_arch, device_arch

        # The simulation index is the leading dimension of every fused tensor, and a
        # leading dimension is padded to the vector size. Padded simulation lanes
        # hold values nothing computes, and the hand-written parts of SeisSol index
        # the fused tensors with NumSimulations as the stride, so they would read
        # that padding as data. Narrow the vector size to the largest one the fused
        # simulations fill instead -- 32 B for eight single precision simulations on
        # a 64 B machine. The alignment a buffer starts on is a separate number and
        # keeps the architecture's value, which is why the two are derived apart.
        if args.multipleSimulations > 1:
            fusedBytes = args.multipleSimulations * arch.bytesPerReal
            vectorsize = arch.alignment
            while fusedBytes % vectorsize != 0:
                vectorsize //= 2
            if vectorsize != arch.alignment:
                print(
                    f"Reducing the vector size from {arch.alignment} B to "
                    f"{vectorsize} B, so that the {args.multipleSimulations} "
                    f"fused simulations are not padded.",
                    file=sys.stderr,
                )
                args.vectorsize = vectorsize
                arch, host_arch, device_arch = deriveWith(args, vectorsize)
        return arch, host_arch, device_arch

    archs = [deriveArchitectureOf(args) for args in configArgs]
    arch, host_arch, device_arch = archs[0]

    # One alignment and vector size hold for all configurations: the hand-written parts of SeisSol
    # align and pad their buffers by them.
    memoryCharacteristics = {
        (
            kernels.arch.cacheline(configArch),
            args.vectorsize or kernels.arch.vector_size(configArch),
        )
        for (configArch, _, _), args in zip(archs, configArgs)
    }
    if len(memoryCharacteristics) > 1:
        raise RuntimeError(
            "The configurations would need different alignments or vector sizes "
            f"(alignment, vector size in bytes: {sorted(memoryCharacteristics)}). "
            "Build them into executables of their own."
        )

    # chainforge names a chain of GEMMs by its matrices and its scalars, not by its precision: the
    # chain of a configuration in single precision and that of one in double precision would get
    # the same name, and the build would stop where it merges the routines of the configurations
    precisions = {
        "f64" if args.precision in ["d", "f64"] else "f32" for args in configArgs
    }
    deviceCodegens = re.split(
        r"[,;]", (cmdLineArgs.device_codegen or "").replace(" ", "")
    )
    if (
        len(precisions) > 1
        and "gpu" in targets
        and "gemmforge-chainforge" in deviceCodegens
        and cmdLineArgs.device_backend in ["cuda", "hip"]
    ):
        raise RuntimeError(
            "gemmforge-chainforge cannot generate configurations of single and of double precision "
            "for one executable: chainforge names its kernels without their precision. Build them "
            "into executables of their own."
        )

    materialPoints = cmdLineArgs.material_points

    fixArchitectureGlobal(arch)

    os.makedirs(cmdLineArgs.outputDir, exist_ok=True)
    # not by the steps of the configurations, which run at the same time
    if cmdLineArgs.mode == "collect" or cmdLineArgs.codegen_target in (
        STEP_ALL,
        STEP_SHARED,
    ):
        kernels.arch.emit_header(
            arch,
            cmdLineArgs.outputDir,
            override_alignment=cmdLineArgs.alignment,
            override_vectorsize=configArgs[0].vectorsize or 0,
        )

    # pick up the gemm tools defined by the user
    gemm_tool_list = re.split(r"[,;]", cmdLineArgs.gemm_tools.replace(" ", ""))

    def gemmToolsFor(arch):
        gemm_generators = []
        for tool in gemm_tool_list:
            if hasattr(gemm_configuration, tool):
                specific_gemm_class = getattr(gemm_configuration, tool)
                # take executable arguments, but only if they are not empty
                if (
                    specific_gemm_class is gemm_configuration.LIBXSMM
                    and cmdLineArgs.executable_libxsmm != ""
                ):
                    gemm_generators.append(
                        specific_gemm_class(arch, cmdLineArgs.executable_libxsmm)
                    )
                elif (
                    specific_gemm_class is gemm_configuration.PSpaMM
                    and cmdLineArgs.executable_pspamm != ""
                ):
                    gemm_generators.append(
                        specific_gemm_class(arch, cmdLineArgs.executable_pspamm)
                    )
                else:
                    gemm_generators.append(specific_gemm_class(arch))
            elif tool.strip().lower() == "tensorforge":
                pass  # TODO: remove (hence differently placed than "none")
            elif tool.strip().lower() != "none":
                print(f'Unknown GEMM tool "{tool}". Please refer to the documentation.')
                sys.exit("failure")
        return GeneratorCollection(gemm_generators)

    cost_estimators = BoundingBoxCostEstimator
    custom_routine_generators = {}

    isOldGpuInterface = True
    # Whether TensorForge stores a stacked product as the block the traces of a cell lie in, for the
    # device backend of the build, so that the device writes the four traces of a cell as one product
    # (see blocksFaceTraces in aderdg.py); elsewhere, and with a TensorForge without the feature
    # row_blocks, as four outputs.
    traceBlocks = False
    # Whether the kernels of the device that run over all cells of a layer find what a cell holds by
    # its number, rather than through a table of pointers per operand (see kernels.addressing).
    ownAddressing = False
    # Whether TensorForge generates the plastic correction for the device as one kernel (see
    # kernels.plasticity.wholeCorrection): the kernel reads the stress of a cell first and writes it
    # last, and a TensorForge without the feature staged_writes leaves what it writes in a copy.
    plasticityKernel = False

    if "gpu" in targets:
        device_codegen = re.split(r"[,;]", cmdLineArgs.device_codegen.replace(" ", ""))

        if "gemmforge-chainforge" in device_codegen and cmdLineArgs.device_backend in [
            "cuda",
            "hip",
        ]:
            chainforge_spec = importlib.util.find_spec("chainforge")
            if chainforge_spec is not None:
                cost_estimators = FusedGemmsBoundingBoxCostEstimator
            else:
                raise ModuleNotFoundError(
                    "Could not find chainforge. You can install it from github.com/seissol/chainforge ."
                )

        if "tensorforge" in device_codegen:
            import tensorforge

            isOldGpuInterface = False
            supports = getattr(tensorforge, "supports", lambda *args, **kwargs: False)
            traceBlocks = bool(supports("row_blocks", cmdLineArgs.device_backend))

            if tensorforge.use_fusedgemm_cost():
                cost_estimators = FusedGemmsBoundingBoxCostEstimator

            exporter = tensorforge.get_routine_generator(yateto)
            custom_routine_generators["gpu"] = exporter
            ownAddressing = kernels.addressing.supported(exporter)
            plasticityKernel = ownAddressing and bool(
                supports("staged_writes", cmdLineArgs.device_backend)
            )

    routine_cache = GlobalRoutineCache()

    gemmTools = [gemmToolsFor(configArch) for configArch, _, _ in archs]

    # The code of the equation is named by the key of its configuration:
    # seissol::kernel::X<Cfg> is the kernel X of the configuration Cfg,
    # and seissol::Pool<Cfg> the pool it binds. runtime.h reaches the
    # kernels as well, by the variant of their configuration, with operands as
    # views where they are to take them so (see kernels.common.cold_kernel_attrs).
    # Each configuration is generated in a step of its own (see STEP_ALL), and
    # the shared step writes the headers of the metagen from what they report:
    # the metagen needs no generator for that.
    metagen = MetaGenerator(["typename"])

    # Tensors that the code names whatever the configuration, but that only
    # some configurations have: in the others, the key names no tensor
    # (`void`), which kernels::size and kernels::familySize count as empty.
    optionalTensors = [
        "backgroundNodal",
        "backgroundVariables",
        "canonicalTrace",
        "coupledCanonicalTrace",
        "coupledTrace",
        "coupling",
        "couplingBackground",
        "couplingNeighbor",
        "couplingOwn",
        "E",
        "ET",
        "G",
        "Gt",
        "Iane",
        "Qane",
        "Qext",
        "W",
        "Zinv",
        "dQane",
        "dQext",
        "exteriorMap",
        "exteriorOffset",
        "extraCoeffDR",
        "faceNormal",
        "faceTraceSeen",
        "faultAdmittance",
        "faultImpedance",
        "faultState",
        "faultWeight",
        "fluxBuffer",
        "interfaceFlux",
        "interfaceSkin",
        "plMemoryRate",
        "predictorLevel",
        "restTrace",
        "restWeight",
        "spaceTimePredictor",
        "surfaceNormal",
        "surfaceStress",
        "traceToFace",
        "volumeFused",
        "w",
        # what a cell or a face carries of its medium and of its flux, and what
        # the kernels of a boundary condition take; which of these a
        # configuration has, it says itself (see LocalIntegrationData::at)
        "TPoints",
        "dt",
        "faultFluxCoefficients",
        "fluxCoefficients",
        "fluxSolver",
        "g2m",
        "interval",
        "invImp",
        "jacobian",
        "materialCoefficients",
        "nodalCoefficients",
        "power",
        "referenceGradients",
        "rho",
        "rhoG",
        "sourceCoefficients",
        "sourceDeviation",
        "weightScale",
        # and what the four faces of a cell have of these for the kernels of a
        # device that take them at once
        "faceAplusT",
        "faceFluxCoefficients",
        "faceInterfaceFlux",
        "faceInterfaceSkin",
        "faceNormals",
        "faceT",
        "faceTraces",
        "faceTracesBlock",
        "faceTracesNeighbor",
        # only the solver whose flux is nonlinear in its state (NonLinearCK):
        # what it transports beyond its state, its material as the kernels
        # read it, and the pair of the flux of a face
        "energyWeight",
        "deviationI",
        "epsInit",
        "faceTraceAccumulated",
        "fluxConstant",
        "fluxDissipation",
        "fluxDissipationShear",
        "internalDeviation",
        "materialParameters",
        "momentQQweighted",
        "sourceI",
        "transport",
        "transportDer",
        "transportQP",
        # and of those, only the companions whose material varies inside a cell
        # (NodalParameters): the material and the initial strain at the nodes
        "epsInitNodal",
        "materialParametersNodal",
        # and of those, only the ones whose cells may be curved
        # (CurvedParameters): the metric at the nodes, the normal and the scale
        # of a face at its points, what a face is, and what the faces lift
        "curvedCofactor",
        "curvedFaceKind",
        "curvedFaceNormal",
        "curvedFaceScale",
        "curvedGradients",
        "curvedUpdate",
        "curvedWeight",
    ]

    unitTests = (
        [] if cmdLineArgs.unit_tests == "none" else cmdLineArgs.unit_tests.split(",")
    )

    # the kernels of the faces between configurations, per configuration
    boundaryPlans = kernels.configboundary.plans(configArgs)
    # casts between precisions (at the faces between configurations) and functions such as the
    # exponential (in the sponge) are generated by TensorForge alone on GPUs
    elementwiseTargets = [
        target for target in targets if target == "cpu" or not isOldGpuInterface
    ]

    folders = config_folders(configs)
    for folder, config in zip(folders, configs):
        metagen.add_generator(
            [config["key"]],
            None,
            name=re.sub(r"\W", "_", folder),
            directory=folder,
            routine_cache=routine_cache,
            unit_tests=unitTests,
        )

    def generate_equation(args, arch, gemmTools, key, boundaryPlan, folder):
        order = args.order
        # the tensors of the configuration are laid out for its architecture
        fixArchitectureGlobal(arch)
        precision = "double" if args.precision in ["d", "f64"] else "single"

        if args.memLayout == "auto":
            # TODO(Lukas) Don't hardcode this
            env = {
                "precision": args.precision,
                "equations": args.equations,
                "order": order,
                "arch": args.host_arch,
                "device_arch": args.device_arch,
                "multipleSimulations": args.multipleSimulations,
                "targets": targets,
                "gemmgen": gemm_tool_list,
                "basis": cmdLineArgs.basis,
            }
            mem_layout = kernels.memlayout.guessMemoryLayout(env)
        else:
            mem_layout = kernels.memlayout.resolveMemoryLayout(args.memLayout, targets)

        cmdArgsDict = dict(vars(args))
        cmdArgsDict["memLayout"] = mem_layout
        # which targets are being built, and whether the old GPU interface
        # serves them -- the memory layouts depend on it
        cmdArgsDict["targets"] = targets
        cmdArgsDict["old_gpu_interface"] = isOldGpuInterface
        cmdArgsDict["trace_blocks"] = traceBlocks
        cmdArgsDict["own_addressing"] = ownAddressing
        cmdArgsDict["material_points"] = materialPoints
        cmdArgsDict["material_operator"] = args.material_operator

        equationsModuleName = f"kernels.equations.{args.equations}"

        equationsSpec = importlib.util.find_spec(equationsModuleName)
        if equationsSpec is None:
            raise RuntimeError("Could not find kernels for " + args.equations)

        # actually load the module
        equations = importlib.import_module(equationsModuleName)

        equation_class = equations.kernel_class(**cmdArgsDict)

        adg = equation_class(**cmdArgsDict)

        include_tensors = set()
        generator = Generator(arch)

        # A damaged material that varies inside a cell is sampled where its step
        # evaluates it, the nodes of its own rule (DAMAGE_POINTS), so that each
        # sample is the material of a node.
        samplePoints = materialPoints
        if args.material_nodal and getattr(adg, "nodalParameters", False):
            samplePoints = adg.nodeSet

        # Equation-specific kernels
        materialSampleCount = 1
        operatorPointCount = 1
        if args.material_nodal:
            materialSampleCount = kernels.material.pointCount(
                cmdLineArgs.matricesDir, adg, samplePoints
            )
        if adg.nodalMaterial:
            operatorPointCount = adg.operatorEval.shape()[0]
        elif getattr(adg, "curvedCells", False):
            # a damaged cell that may be curved carries its metric at the nodes
            # of its step
            operatorPointCount = adg.numNodes()

        adg.addInit(generator)
        adg.addLocal(generator, targets)
        adg.addNeighbor(generator, targets)
        adg.addTime(generator, targets)
        adg.addTraces(generator, targets)
        adg.addTransport(generator, targets)
        adg.addStateToTransport(generator, targets)
        adg.addTransportToState(generator, targets)
        adg.addAccumulate(generator, targets)
        adg.add_include_tensors(include_tensors)

        riemannMaterial = kernels.configboundary.RIEMANN_MATERIAL[args.equations]

        # Common kernels
        #
        # The three modules below contract the time-integrated quantities with
        # tensors shaped by the quantity layout -- the nodal boundary
        # projection, the face displacement, and the rupture flux. Where a
        # solver transports more than the state, those shapes disagree, and the
        # kernels have to be rebuilt against the transport layout before they
        # can be emitted again.
        # The rupture flux is the one of the three that cannot simply be left
        # out: the code that reads and writes a fault names its tensors, and
        # it is compiled whether or not the configured material may have a
        # fault at all. So where the layouts disagree the tensors are declared
        # and nothing is generated against them.
        include_tensors.update(
            kernels.dynamic_rupture.addKernels(
                NamespacedGenerator(generator, namespace="dynamicRupture"),
                adg,
                args.matricesDir,
                args.drQuadRule,
                targets,
                isOldGpuInterface,
                skipStateShaped=not adg.transportMatchesQuantities(),
                exchange=kernels.configboundary.fault_exchange(
                    boundaryPlan, riemannMaterial, precision, elementwiseTargets
                ),
            )
        )

        plasticStrain = kernels.plasticity.addKernels(
            generator,
            adg,
            args.matricesDir,
            args.PlasticityMethod,
            targets,
            deviceKernel=plasticityKernel,
        )
        kernels.plasticity.includeTensors(
            args.matricesDir, adg, args.PlasticityMethod, include_tensors
        )
        kernels.sponge.addKernels(generator, adg, elementwiseTargets)

        kernels.material.addKernels(
            generator, adg, cmdLineArgs.matricesDir, samplePoints
        )
        kernels.material.includeTensors(
            cmdLineArgs.matricesDir,
            adg,
            samplePoints,
            include_tensors,
        )

        # As with the rupture flux: the tensors are named by code that is
        # compiled whatever the material, so they are declared even where
        # nothing can be generated against them.
        kernels.nodalbc.addKernels(
            generator,
            adg,
            include_tensors,
            args.matricesDir,
            args,
            targets,
            skipTransportKernels=not adg.transportMatchesQuantities(),
        )
        faceDisplacement = kernels.surface_displacement.addKernels(
            generator, adg, include_tensors, targets
        )
        kernels.vtkproject.addKernels(
            generator,
            adg,
            args.PlasticityMethod,
            args.matricesDir,
            plasticStrain,
            faceDisplacement,
            include_tensors,
        )
        kernels.vtkproject.addIntegration(generator, adg, targets)
        kernels.vtkproject.includeTensors(args.matricesDir, include_tensors)
        kernels.point.addKernels(generator, adg)

        kernels.configboundary.add_kernels(
            generator,
            adg,
            args.matricesDir,
            boundaryPlan,
            riemannMaterial,
            precision,
            elementwiseTargets,
        )

        trueOutputDir = os.path.join(args.outputDir, folder)
        os.makedirs(trueOutputDir, exist_ok=True)

        kernels.quantities.emit_header(adg, trueOutputDir, key)
        kernels.configboundary.emit_header(
            adg, trueOutputDir, key, boundaryPlan, riemannMaterial, elementwiseTargets
        )

        # the tables of the materials, which depend on no configuration, once
        if key == configs[0]["key"]:
            kernels.coefficients.generate(
                os.path.join(args.outputDir, COEFFICIENTS_FILE)
            )
        # how the configuration stores the operator of a cell and the flux of a face
        kernels.coefficients.generate_layout(
            os.path.join(trueOutputDir, LAYOUT_FILE),
            key,
            solver_count=adg.solverCoefficientCount(),
            solver_origins=adg.solverCoefficientOrigins(),
            solver_source_count=adg.sourceCoefficientCount(),
            solver_source_deviations=adg.sourceDeviationCount(),
            material_samples=materialSampleCount,
            operator_points=operatorPointCount,
            curvilinear=adg.curvilinear or getattr(adg, "curvedCells", False),
            narrowed_derivatives=adg.narrowsDerivatives(),
            derivatives_by_degree=adg.derivativesByDegree(),
            face_permutations=kernels.material.faceOrientationPermutations(adg),
            flux_blocks=adg.extendedBlocks(),
            flux_diagonal=adg.rusanovDiagonal(),
            flux_decomposes=adg.fluxDecomposes() and not adg.curvilinear,
            interface_flux=adg.nodalMaterial and not adg.nodalFaceFlux,
            interface_pairs=adg.interface.pairs if adg.interface is not None else 0,
            fault_flux_indices=adg.faultFluxCoefficients(),
            pointwise_fault_flux=adg.pointwiseFaultFluxCount(),
            weight_adjustable=adg.weightAdjustable(),
            nodal_parameters=getattr(adg, "nodalParameters", False),
        )

        return generator, include_tensors

    def generate_configuration(index):
        """The step of a configuration: its code, and EXCHANGE_FILE."""
        args, (configArch, _, _), tools, config, boundaryPlan, folder = list(
            zip(configArgs, archs, gemmTools, configs, boundaryPlans, folders)
        )[index]
        generator, include_tensors = generate_equation(
            args, configArch, tools, config["key"], boundaryPlan, folder
        )

        # the routines of this configuration alone
        cache = GlobalRoutineCache()
        single = MetaGenerator(["typename"])
        single.add_generator(
            [config["key"]],
            generator,
            name=re.sub(r"\W", "_", folder),
            directory=folder,
            gemm_cfg=tools,
            cost_estimator=cost_estimators,
            include_tensors=include_tensors,
            routine_exporters=custom_routine_generators,
            routine_cache=cache,
            unit_tests=unitTests,
        )
        summary = single.generate_single(0, cmdLineArgs.outputDir, namespace="seissol")
        # the directories relative to the output directory, so that the file is the
        # same wherever that is
        kernels.output.write_if_changed(
            os.path.join(cmdLineArgs.outputDir, folder, EXCHANGE_FILE),
            json.dumps(
                {
                    "summary": summary,
                    "routines": cache.export(root=cmdLineArgs.outputDir),
                }
            ),
        )

    def generate_general():
        # we use always use double here,
        # since these kernels are only used in the initialization
        new_host_arch = HostArchDefinition(
            host_arch.archname, "d", host_arch.alignment, host_arch.prefetch
        )
        arch = deriveArchitecture(new_host_arch, None)
        fixArchitectureGlobal(arch)

        outputDir = os.path.join(cmdLineArgs.outputDir, "general")
        os.makedirs(outputDir, exist_ok=True)

        generator = Generator(arch)

        kernels.general.addStiffnessTensor(generator)
        kernels.dynamic_rupture.addKernelsGeneral(
            NamespacedGenerator(generator, namespace="dynamicRupture")
        )

        # written already, as those of the configurations are
        cache = GlobalRoutineCache()
        generator.generate(
            outputDir=outputDir,
            namespace="seissol::general",
            gemm_cfg=gemmTools[0],
            cost_estimator=cost_estimators,
            include_tensors=kernels.general.includeMatrices(cmdLineArgs.matricesDir),
            routine_exporters=custom_routine_generators,
            routine_cache=cache,
            unit_tests=unitTests,
        )
        return cache.export()

    def forward_files(filename):
        # Not every subfolder emits every file: the quantity layout, for one,
        # only exists for the equation.
        present = [
            folder
            for folder in folders + ["general"]
            if os.path.exists(os.path.join(cmdLineArgs.outputDir, folder, filename))
        ]
        # (with forward slashes, which an include takes on every platform)
        kernels.output.write_if_changed(
            os.path.join(cmdLineArgs.outputDir, filename),
            "// IWYU pragma: begin_exports\n"
            + "".join(f'#include "{folder}/{filename}"\n' for folder in present)
            + "// IWYU pragma: end_exports\n",
        )

    def generate_shared():
        """The shared step, from EXCHANGE_FILE of every configuration."""
        exchanges = []
        for folder in folders:
            with open(
                os.path.join(cmdLineArgs.outputDir, folder, EXCHANGE_FILE)
            ) as file:
                exchanges.append(json.load(file))

        # the metagen generates the headers of all configurations at once
        metagen.generate(
            cmdLineArgs.outputDir,
            namespace="seissol",
            includes=["Config.h"],
            declarationsTensors=optionalTensors,
            # only some configurations have them (see kernels.configboundary.plans)
            declarationsKernels=[
                "toCanonical",
                "fromCanonical",
                "fromCoupledCanonical",
                "gpu_toCanonical",
                "gpu_fromCanonical",
                "gpu_fromCoupledCanonical",
                # only where a cell can be weight-adjusted or curved (see
                # WeightAdjustable and Curvilinear in OperatorLayout.h)
                "weightAdjust",
                "gpu_weightAdjust",
                "splitVolume",
                "gpu_splitVolume",
                # only where the material varies inside a cell, or a cell is
                # curved, or damaged, next to a medium of another kind
                "coupledCorrector",
                "gpu_coupledCorrector",
                # and there, only next to a damaged solid, or in one
                "backgroundTransport",
                "backgroundVariables",
                # only the solvers whose flux is the flux of their state: the
                # flux solvers of a face and what a boundary condition folds
                # into them, and the boundary conditions that the local
                # integral computes (see kernels::HasLocalBoundary); a build of
                # damaged configurations alone has none of them
                "computeFluxSolverLocal",
                "computeFluxSolverNeighbor",
                "foldDirichlet",
                "foldFreeSurfaceGravity",
                "dirichletFlux",
                "foldedBoundaryFlux",
                "fsgFlux",
                "localFluxNodal",
                "updateINodal",
                "gpu_dirichletFlux",
                "gpu_foldedBoundaryFlux",
                "gpu_fsgFlux",
                "gpu_localFluxNodal",
                # only the solver whose flux is nonlinear in its state
                # (NonLinearCK)
                "accumulateFaceTrace",
                "carriedTaylorExpansion",
                "damageCellIntegral",
                "damagePointStep",
                "damageStep",
                "damageTransport",
                "damageWeightAdjust",
                "evalTransportAtQP",
                "momentQQweightedCompute",
                "gpu_accumulateFaceTrace",
                "gpu_carriedTaylorExpansion",
                "gpu_damageCellIntegral",
                "gpu_damagePointStep",
                "gpu_damageStep",
                "gpu_damageTransport",
                "gpu_damageWeightAdjust",
                # the faces of a fault between two configurations
                "fromFaultCanonical",
                "gpu_fromFaultCanonical",
                *(
                    f"dynamicRupture::{prefix}{kernel}"
                    for prefix in ("", "gpu_")
                    for kernel in (
                        "toFaultState",
                        "toFaultChange",
                        "toFaultChangeTrace",
                        "fromFaultState",
                        "fromFaultChange",
                        "fromFaultChangeTrace",
                        "fromFaultChangeTraceAbsorbing",
                        "addRestTrace",
                    )
                ),
                "dynamicRupture::gpu_evaluateAndRotateTraceAtInterpolationPoints",
                # the predictor on the device: the derivatives in time, or in
                # space and time at once, by one kernel or a chain of them
                "gpu_derivative",
                "gpu_spaceTimePredictor",
                "gpu_predictorStart",
                "gpu_predictorOperator",
                "gpu_predictorSystem",
                "gpu_predictorFinish",
                # the plasticity of a solid: one kernel, or a chain of them on the
                # device
                "plasticity",
                "gpu_plasticity",
                "gpu_plConvertToNodal",
                "gpu_plConvertToModal",
                # (only TensorForge generates it)
                "gpu_sponge",
            ],
            precompiled=[exchange["summary"] for exchange in exchanges],
        )

        for exchange in exchanges:
            routine_cache.merge(exchange["routines"], root=cmdLineArgs.outputDir)
        routine_cache.merge(generate_general())
        routine_cache.generate(cmdLineArgs.outputDir, "seissol", shards=deviceShards)

        # init.h, kernel.h, pool.h and tensor.h are the metagen's, which name
        # the code of the equation by key; the code of general/, which belongs
        # to no configuration, is included from there.
        forward_files("quantities.h")
        forward_files("configboundary.h")
        forward_files(LAYOUT_FILE)

    deviceShards = {"gpu": cmdLineArgs.device_shards}
    if cmdLineArgs.mode == "collect":
        # what Generator.generate writes for a generator in its directory
        def generator_files(folder):
            files = [
                os.path.join(folder, f"{name}.{extension}")
                for name in (
                    Generator.TENSORS_FILE_NAME,
                    Generator.INIT_FILE_NAME,
                    Generator.KERNELS_FILE_NAME,
                    Generator.POOL_FILE_NAME,
                )
                for extension in ("h", "cpp")
            ]
            if "doctest" in unitTests:
                files += [os.path.join(folder, f"{Generator.DOCTEST_FILE_NAME}.cpp")]
            if "cxxtest" in unitTests:
                files += [os.path.join(folder, f"{Generator.CXXTEST_FILE_NAME}.h")]
            # the header of its routines, which includes the one of all routines
            files += [os.path.join(folder, f"{Generator.ROUTINES_FILE_NAME}.h")]
            return files

        doctests = (
            [f"{Generator.DOCTEST_FILE_NAME}.cpp"] if "doctest" in unitTests else []
        )
        targets = {
            folder: {
                "kernels": [
                    os.path.join(folder, "init.cpp"),
                    os.path.join(folder, "kernel.cpp"),
                    os.path.join(folder, "pool.cpp"),
                    os.path.join(folder, "tensor.cpp"),
                ],
                "tests": [os.path.join(folder, name) for name in doctests],
                "headers": [
                    os.path.join(folder, "init.h"),
                    os.path.join(folder, "kernel.h"),
                    os.path.join(folder, "pool.h"),
                    os.path.join(folder, "tensor.h"),
                ],
            }
            for folder in folders + ["general"]
        }

        # The metagen knows what it adds: a translation unit per generator that
        # binds views to its kernels, and those of runtime.h next to them.
        for sources in metagen.sources().values():
            targets[os.path.dirname(sources[0])]["kernels"] = sources
        targets["runtime"] = {
            "kernels": metagen.shared_sources(),
            "tests": [],
            "headers": metagen.shared_headers(),
        }
        routines = GlobalRoutineCache.sources("", deviceShards)
        targets["routines"] = {
            "kernels": routines["cpu"],
            "device": routines["gpu"],
            "tests": [],
            "headers": [f"{Generator.ROUTINES_FILE_NAME}.h"],
        }

        # The files of every step, and the files of other steps it reads. The
        # shared step writes into the directories of the configurations as
        # well: the units that bind views to their kernels for runtime.h, and
        # the headers of their routines.
        steps = [
            {
                "target": folder,
                "outputs": [
                    file
                    for file in generator_files(folder)
                    if not file.endswith(f"{Generator.ROUTINES_FILE_NAME}.h")
                ]
                + [
                    os.path.join(folder, "quantities.h"),
                    os.path.join(folder, "configboundary.h"),
                    os.path.join(folder, LAYOUT_FILE),
                    os.path.join(folder, EXCHANGE_FILE),
                ]
                + ([COEFFICIENTS_FILE] if folder == folders[0] else []),
                "inputs": [],
            }
            for folder in folders
        ]
        steps += [
            {
                "target": STEP_SHARED,
                "outputs": metagen.shared_headers()
                + metagen.shared_sources()
                + [
                    os.path.join(folder, f"{MetaGenerator.RUNTIME_NAME}.cpp")
                    for folder in folders
                ]
                + [
                    os.path.join(folder, f"{Generator.ROUTINES_FILE_NAME}.h")
                    for folder in folders
                ]
                + generator_files("general")
                + routines["cpu"]
                + routines["gpu"]
                + [
                    f"{Generator.ROUTINES_FILE_NAME}.h",
                    "quantities.h",
                    "configboundary.h",
                    LAYOUT_FILE,
                ],
                "inputs": [os.path.join(folder, EXCHANGE_FILE) for folder in folders],
            }
        ]

        kernels.output.write_if_changed(
            os.path.join(cmdLineArgs.outputDir, "targets.json"), json.dumps(targets)
        )
        kernels.output.write_if_changed(
            os.path.join(cmdLineArgs.outputDir, "steps.json"), json.dumps(steps)
        )
        return

    target = cmdLineArgs.codegen_target
    if target not in folders + [STEP_SHARED, STEP_ALL]:
        raise RuntimeError(
            f'Unknown code generation target "{target}"; there are {STEP_ALL}, '
            f"{STEP_SHARED} and the directories of the configurations, "
            f"{', '.join(folders)}."
        )
    for index, folder in enumerate(folders):
        if target in (STEP_ALL, folder):
            generate_configuration(index)
    if target in (STEP_ALL, STEP_SHARED):
        generate_shared()

    if recorder is not None:
        with open(os.path.join(cmdLineArgs.outputDir, "steps.json")) as file:
            (outputs,) = [
                step["outputs"] for step in json.load(file) if step["target"] == target
            ]
        kernels.depfile.write_depfile(
            os.path.join(cmdLineArgs.outputDir, f"{target}.d"),
            os.path.join(cmdLineArgs.outputDir, outputs[0]),
            recorder.files | kernels.depfile.imported_files(),
        )


if __name__ == "__main__":
    main()

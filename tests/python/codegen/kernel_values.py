# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The kernels that generate.py hands to yateto, and what they compute.

The expressions of a kernel can be evaluated as they stand, with numpy and any operands
(run), before anything is generated of them. So a test can hold a kernel against another one
that has to compute the same, for all configurations and without a compiler or a device.
"""

import functools
import json
import sys
import zlib
from pathlib import Path
from types import SimpleNamespace

import generate
import numpy as np
import pytest
from kernels.basis import NAMES
from yateto import Generator
from yateto.ast.node import (
    Accumulate,
    Einsum,
    Elementwise,
    IndexedTensor,
    Reduction,
    SliceView,
)
from yateto.ast.transformer import DeduceIndices
from yateto.type import ChosenTensor, DerivedScalar, ScalarExpression

# All equations and solvers, of different orders: the configurations of a build convert the
# unknowns at the faces between them, by kernels of their own (kernels.configboundary).
CONFIGURATIONS = {
    "elastic": ("elastic", "linearck", 3, 0),
    "anisotropic": ("anisotropic", "linearck", 2, 0),
    "acoustic": ("acoustic", "linearck", 3, 0),
    "poroelastic": ("poroelastic", "stp", 3, 0),
    "viscoelastic": ("viscoelastic", "linearckanelastic", 3, 2),
    "viscoelastic-fused": ("viscoelastic", "linearck", 2, 2),
    "viscoacoustic": ("viscoacoustic", "linearckanelastic", 2, 2),
}
# with a material that varies in the cell, and with curved cells
NODAL = {"factored_star": True, "material_nodal": True}
ASSEMBLED = NODAL | {"material_operator": "assembled"}
CONFIGURATIONS |= {
    f"{name}-{variant}": (*configuration, options)
    for variant, options in (
        ("nodal", NODAL),
        ("assembled", ASSEMBLED),
        ("curved", ASSEMBLED | {"curvilinear": True}),
    )
    for name, configuration in CONFIGURATIONS.items()
}
# of a higher order, for the kernels whose steps depend on it
CONFIGURATIONS["acoustic-high"] = ("acoustic", "linearck", 6, 0)


class Recorder:
    """In the place of the metagen: keeps the generators, and generates nothing."""

    generators = {}

    def __init__(self, *args, **kwargs):
        pass

    def add_generator(self, key, generator, directory=None, **kwargs):
        if generator is not None:
            self.generators[directory] = generator

    def generate(self, *args, **kwargs):
        pass

    def generate_single(self, *args, **kwargs):
        return {}


def generated_kernels(
    directory,
    simulations=1,
    basis=NAMES[0],
    names=(*CONFIGURATIONS,),
    features=(),
    flags=(),
):
    """The kernels of each of the CONFIGURATIONS in `names` by their names, for so many
    fused simulations, in the given basis, for a TensorForge with these features, and with
    these options of generate.py; `directory` takes what generate.py writes."""
    configs = directory / "configs.json"
    configs.write_text(
        json.dumps(
            [
                {
                    "key": name,
                    "name": name,
                    "equations": equations,
                    "solver": solver,
                    "order": order,
                    "numMechanisms": mechanisms,
                    "precision": "d",
                    "multipleSimulations": simulations,
                }
                | (options[0] if options else {})
                for name in names
                for equations, solver, order, mechanisms, *options in [
                    CONFIGURATIONS[name]
                ]
            ]
        )
    )
    arguments = {
        "configs": configs,
        "matricesDir": Path(generate.__file__).parent / "matrices",
        "basis": basis,
        "outputDir": directory / "output",
        "host_arch": "hsw",
        "device_arch": "sm_80",
        "device_vendor": "nvidia",
        "device_backend": "cuda",
        "device_codegen": "tensorforge",
        "precision": "d",
        "memLayout": "auto",
        "PlasticityMethod": "ip",
        "gemm_tools": "none",
        "drQuadRule": "dunavant",
        "unit_tests": "none",
    }
    # nothing is generated for the device: TensorForge need not be there (its interface takes
    # the numbers of the cells, see kernels.addressing; and it states how the tensors are to lie
    # in the memory, for whoever asks with --device_layout_rule)
    tensorforge = SimpleNamespace(
        use_fusedgemm_cost=lambda: False,
        get_routine_generator=lambda yateto: SimpleNamespace(
            INTERFACE_VERSION=8,
            DEVICE_LAYOUTS=True,
            device_layout_rule=lambda arch: {"columns": 16, "base": 64},
        ),
        supports=lambda feature, backend: feature in features,
    )
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(generate, "MetaGenerator", Recorder)
        patch.setattr(Recorder, "generators", {})
        patch.setitem(sys.modules, "tensorforge", tensorforge)
        command = [f"--{name}={value}" for name, value in arguments.items()]
        patch.setattr(sys, "argv", ["generate.py", *command, *flags])
        generate.main()
        generators = Recorder.generators
    return {name: named_kernels(generators[name]) for name in names}


def named_kernels(generator: Generator):
    """The statements of each kernel, with the indices of their terms deduced."""
    named = {}
    for kernel in generator.kernels():
        name = f"{kernel.namespace}::{kernel.name}"
        assert name not in named
        named[name] = [DeduceIndices().visit(statement) for statement in kernel.ast]
    return named


def tensors_of(node):
    """The tensors in an expression by their names; a derived scalar counts as those it
    comes from, and a member that a number chooses as the family and the number."""
    if isinstance(node, IndexedTensor):
        if isinstance(node.tensor, DerivedScalar):
            return {scalar.name(): scalar for scalar in node.tensor.dependencies()}
        if isinstance(node.tensor, ChosenTensor):
            return {source.name(): source for source in node.tensor.sources()}
        return {node.name(): node.tensor}
    return functools.reduce(lambda x, y: x | y, map(tensors_of, node), {})


def pattern(tensor):
    return tensor.spp().as_ndarray().astype(bool)


def aligned(array, indices, target):
    """The array with the axes in the order of the indices `target`, and with one of length
    one for each that it does not have."""
    present = [index for index in target if index in indices]
    array = array.transpose([list(indices).index(index) for index in present])
    return array.reshape(
        [array.shape[present.index(i)] if i in present else 1 for i in target]
    )


def scalar_value(expression, values):
    """The value of a computation with scalars, of a scalar or of a number."""
    if isinstance(expression, ScalarExpression):
        return expression.optype.call(
            *[scalar_value(operand, values) for operand in expression.operands]
        )
    return expression if isinstance(expression, float) else values[expression.name()]


def evaluate(node, values):
    """The value of an expression, its axes in the order of its indices; of a tensor, or of
    a part of it, the memory itself."""
    if isinstance(node, IndexedTensor):
        if isinstance(node.tensor, DerivedScalar):
            return np.asarray(scalar_value(node.tensor.expression, values))
        if isinstance(node.tensor, ChosenTensor):
            family, position = (values[x.name()] for x in node.tensor.sources())
            return family[..., int(position)]
        return values[node.name()]
    if isinstance(node, SliceView):
        axis = list(node.term().indices).index(node.index)
        part = (slice(None),) * axis + (slice(node.start, node.end),)
        return evaluate(node.term(), values)[part]

    terms = [evaluate(child, values) for child in node]
    if isinstance(node, Einsum):
        inputs = ",".join("".join(child.indices) for child in node)
        return np.einsum(f"{inputs}->{''.join(node.indices)}", *terms, optimize=True)
    if isinstance(node, Reduction):
        reduced = [index not in node.indices for index in node.term().indices]
        return functools.reduce(
            node.optype.call, np.moveaxis(terms[0], reduced.index(True), 0)
        )
    terms = [
        aligned(term, child.indices, node.indices) for term, child in zip(terms, node)
    ]
    if isinstance(node, Elementwise):
        return node.optype.call(*node.fillTerms(terms))
    if isinstance(node, Accumulate):
        return functools.reduce(node.optype.call, terms)
    raise NotImplementedError(f"no value for {node}")


def holds(statement, values):
    """Whether the condition of a statement holds: where it is a bit of a number, that one."""
    condition = statement.condition()
    if condition is True:
        return True
    value = evaluate(condition, values)
    if statement.bit() is not None:
        value = int(value) >> statement.bit() & 1
    return bool(value)


def run(statements, values):
    """The values of the tensors that the kernel writes, as they were where the condition of
    a statement does not hold."""
    # (an array for a scalar as well, which the statements then write to)
    values = {name: np.array(value) for name, value in values.items()}
    written = {}
    # which tensors hold a value of the kernel: a condition that was not computed does not hold
    computed = {}
    for statement in statements:
        target, expression = statement.leftTerm(), statement.rightTerm()
        tensor = target.viewed().tensor
        condition = statement.condition()
        computed[tensor.name()] = condition is True or (
            computed.get(condition.name(), True) and holds(statement, values)
        )
        if computed[tensor.name()]:
            result = evaluate(expression, values)
            evaluate(target, values)[...] = aligned(
                result, expression.indices, target.indices
            )
            # nothing is stored where the tensor has no entries
            values[tensor.name()] *= pattern(tensor)
        written[tensor.name()] = values[tensor.name()]
    return written


def random_value(name, tensor):
    """A value for an operand: random where it has entries, the same whenever it is asked
    for, and all of one sign, so that sums do not cancel; for a constant matrix, its own.
    """
    if tensor.values() is not None:
        return tensor.values_as_ndarray()
    seed = np.random.default_rng(zlib.crc32(name.encode()))
    datatype = tensor.datatype
    if datatype is None or datatype.isFloat():
        return seed.uniform(0.5, 1.5, tensor.shape()) * pattern(tensor)
    # a number of steps, or whether something holds
    value = seed.integers(0, 2 if datatype.isBool() else 100, tensor.shape())
    return np.asarray(value, dtype=datatype.nptype()) * pattern(tensor)

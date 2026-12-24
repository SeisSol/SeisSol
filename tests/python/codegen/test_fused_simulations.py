# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""A kernel has to compute for fused simulations what it computes for each alone.

With fused simulations, the index of the simulation is the first one of the unknowns, and
most of the global matrices are read transposed (ADERDGBase.transpose), so that a product
with them still is one of matrices. An expression with such a matrix has to turn the
indices of that matrix around, then (ADERDGBase.t). Where it does not, and the matrix is
square, nothing stops: the kernel computes with the transposed matrix.

So the expressions of all kernels that generate.py hands to yateto are evaluated here as
they stand, with random operands: for several simulations at once, and for each of them
alone.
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
from yateto.type import DerivedScalar, ScalarExpression

SIMULATIONS = 2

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
# with a material that varies in the cell, and with curved cells, for the materials that have them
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
    if variant != "curved" or name in ("elastic", "acoustic")
}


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


@pytest.fixture(scope="module")
def kernels(tmp_path_factory):
    """The kernels of each configuration by their names, for one simulation and for
    several."""

    def generated(simulations):
        directory = tmp_path_factory.mktemp(f"simulations{simulations}")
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
                    for name, (
                        equations,
                        solver,
                        order,
                        mechanisms,
                        *options,
                    ) in CONFIGURATIONS.items()
                ]
            )
        )
        arguments = {
            "configs": configs,
            "matricesDir": Path(generate.__file__).parent / "matrices",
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
        # nothing is generated for the device: TensorForge need not be there
        tensorforge = SimpleNamespace(
            use_fusedgemm_cost=lambda: False, get_routine_generator=lambda yateto: None
        )
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(generate, "MetaGenerator", Recorder)
            patch.setattr(Recorder, "generators", {})
            patch.setitem(sys.modules, "tensorforge", tensorforge)
            command = [f"--{name}={value}" for name, value in arguments.items()]
            patch.setattr(sys, "argv", ["generate.py", *command])
            generate.main()
            generators = Recorder.generators
        return {name: named_kernels(generators[name]) for name in CONFIGURATIONS}

    return generated(1), generated(SIMULATIONS)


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
    comes from."""
    if isinstance(node, IndexedTensor):
        if isinstance(node.tensor, DerivedScalar):
            return {scalar.name(): scalar for scalar in node.tensor.dependencies()}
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


def run(statements, values):
    """The values of the tensors that the kernel writes."""
    # (an array for a scalar as well, which the statements then write to)
    values = {name: np.array(value) for name, value in values.items()}
    written = {}
    for statement in statements:
        assert statement.condition() is True
        target, expression = statement.leftTerm(), statement.rightTerm()
        result = evaluate(expression, values)
        evaluate(target, values)[...] = aligned(
            result, expression.indices, target.indices
        )
        tensor = target.viewed().tensor
        # nothing is stored where the tensor has no entries
        values[tensor.name()] *= pattern(tensor)
        written[tensor.name()] = values[tensor.name()]
    return written


def deviation(single, fused):
    """How far the kernel for the fused simulations is off from the one for a simulation,
    relative to the largest value of each tensor it writes."""
    tensors_single = functools.reduce(lambda x, y: x | y, map(tensors_of, single))
    tensors_fused = functools.reduce(lambda x, y: x | y, map(tensors_of, fused))

    values_fused = {}
    values_single = [{} for _ in range(SIMULATIONS)]
    per_simulation = set()
    for name, tensor in tensors_fused.items():
        if tensor.values() is None:
            seed = np.random.default_rng(zlib.crc32(name.encode()))
            value = seed.uniform(0.5, 1.5, tensor.shape()) * pattern(tensor)
        else:
            value = tensor.values_as_ndarray()
        if name not in tensors_single:
            # which of the simulations a point source acts on, or an output takes: here, all
            assert name in ("oneSimToMultSim", "simselect")
            values_fused[name] = np.ones(tensor.shape())
            continue
        values_fused[name] = value

        alone = tensors_single.pop(name)
        assert (alone.values() is None) == (tensor.values() is None), name
        if alone.values() is not None:
            parts = [alone.values_as_ndarray()] * SIMULATIONS
        elif tensor.shape() == alone.shape():
            parts = [value] * SIMULATIONS
        else:
            # one simulation has no index for it, or one of length one
            assert tensor.shape() in (
                (SIMULATIONS, *alone.shape()),
                (SIMULATIONS, *alone.shape()[1:]),
            ), name
            parts = [part.reshape(alone.shape()) for part in value]
            per_simulation.add(name)
        for values, part in zip(values_single, parts):
            values[name] = part
    assert not tensors_single

    result_fused = run(fused, values_fused)
    results_single = [run(single, values) for values in values_single]
    assert all(result.keys() == result_fused.keys() for result in results_single)

    # what a kernel takes together from all simulations: their sum, as the outputs select their
    # simulation by a weight for each
    sums = set()
    for statement in fused:
        operands = tensors_of(statement.rightTerm()).keys()
        if operands & (per_simulation | sums):
            sums |= tensors_of(statement.leftTerm()).keys() - per_simulation

    largest = 0.0
    for name, value in result_fused.items():
        parts = [result[name] for result in results_single]
        if name in per_simulation:
            expected = np.stack(parts).reshape(value.shape)
        else:
            expected = sum(parts) if name in sums else parts[0]
        scale = max(np.abs(expected).max(), np.finfo(float).tiny)
        largest = max(largest, np.abs(value - expected).max() / scale)
    return largest


@pytest.mark.parametrize("configuration", CONFIGURATIONS)
def test_fused_simulations_compute_what_each_computes_alone(kernels, configuration):
    single, fused = (of_all[configuration] for of_all in kernels)
    assert single.keys() == fused.keys()
    deviations = {name: deviation(single[name], fused[name]) for name in single}
    wrong = {name: value for name, value in deviations.items() if not value < 1e-10}
    assert not wrong

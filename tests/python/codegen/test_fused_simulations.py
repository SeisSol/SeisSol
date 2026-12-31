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

import numpy as np
import pytest
from kernel_values import (
    CONFIGURATIONS,
    generated_kernels,
    random_value,
    run,
    tensors_of,
)

SIMULATIONS = 2


@pytest.fixture(scope="module", params=["dubiner", "bernstein"])
def kernels(request, tmp_path_factory):
    """The kernels of each configuration by their names, for one simulation and for
    several. The Bernstein basis takes ways of its own (ADERDGBase.factorsLift)."""
    return tuple(
        generated_kernels(
            tmp_path_factory.mktemp("kernels"),
            simulations,
            basis=request.param,
            features=("condition_bits",),
        )
        for simulations in (1, SIMULATIONS)
    )


def deviation(single, fused):
    """How far the kernel for the fused simulations is off from the one for a simulation,
    relative to the largest value of each tensor it leaves."""
    tensors_single = functools.reduce(lambda x, y: x | y, map(tensors_of, single))
    tensors_fused = functools.reduce(lambda x, y: x | y, map(tensors_of, fused))

    values_fused = {}
    values_single = [{} for _ in range(SIMULATIONS)]
    per_simulation = set()
    for name, tensor in tensors_fused.items():
        value = random_value(name, tensor)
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
        if tensors_fused[name].temporary:
            # nothing reads it after the kernel, and it may hold a matrix turned around, as the
            # global ones are
            continue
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

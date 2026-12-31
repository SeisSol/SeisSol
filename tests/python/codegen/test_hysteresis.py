# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The elements of a solid with hysteresis (kernels.plasticity.Elements) against what is known
of them.

The kernel is evaluated as it stands, for a cell whose strain is the same everywhere, step by
step along a path of strains. As the elements yield one after the other, the stress follows
their backbone curve F as long as the load grows, and the rules of Masing once it turns
around: a branch that starts at (a, F(a)) is the backbone curve, twice as large, and one that
comes back to where another one had turned around goes on along that one.
"""

import numpy as np
import pytest
from kernel_values import generated_kernels, random_value, run, tensors_of

# some elements that yield one after the other: their shares in the shear modulus, their
# strengths in units of the reference stress
YIELD_STRAINS = np.array([0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.5, 3.0, 6.0, 20.0])
SHARES = np.array([0.05, 0.05, 0.1, 0.15, 0.2, 0.15, 0.12, 0.1, 0.05, 0.03])
STRENGTHS = SHARES * YIELD_STRAINS

HUGE = 1e30
ELASTIC = {
    "cohesionTimesCosAngularFriction": HUGE,
    "sinAngularFriction": 0.0,
    "tensionCutoff": HUGE,
}


def backbone(strain):
    """The stress of a load that only grows, in units of the reference stress and strain."""
    return np.minimum(np.multiply.outer(strain, SHARES), STRENGTHS).sum(axis=-1)


def norm(deviator):
    """The norm that yields: the shear stress of a simple shear."""
    weights = np.array([0.5, 0.5, 0.5, 1.0, 1.0, 1.0])
    return np.sqrt((deviator**2 * weights).sum(axis=-1))


@pytest.fixture(scope="module")
def kernels(tmp_path_factory):
    names = ("elastic", "elastic-nodal", "anisotropic", "poroelastic", "viscoelastic")
    return generated_kernels(tmp_path_factory.mktemp("hysteresis"), names=names)


class Cell:
    """A cell that a kernel of the plasticity corrects, with the same stress everywhere.

    The moduli are one, as are the reference stress and strain if not given. The waves add to
    the stress what an elastic solid would, and the kernel takes back what it must not bear.
    """

    def __init__(self, kernels, name="plasticityHysteresis", **parameters):
        self.kernel = kernels[f"::{name}"]
        operands = {}
        for statement in self.kernel:
            operands |= tensors_of(statement)
        self.values = {
            name: np.array(random_value(name, tensor))
            for name, tensor in operands.items()
        }
        parameters = (
            {
                "oneMinusIntegratingFactor": 1.0,
                "referenceStress": 1.0,
                "elementShare": SHARES,
                "elementStrength": STRENGTHS,
                "yieldMargin": 0.0,
                # 1 / (2 mu) in an isotropic solid, and the like in an anisotropic one
                "plCompliance": 0.5,
                "plBulkCompliance": 0.0,
            }
            | ELASTIC
            | parameters
        )
        state = {
            name: 0.0
            for name in (
                *("QStress", "QEtaNodal", "pstrain", "initialLoading", "QPressure"),
                *("elementStress", "QMemory", "checkedSteps", "yieldedSteps"),
            )
        }
        for name, value in (state | parameters).items():
            if name in self.values:
                self.values[name][...] = value
        if self.values["plCompliance"].shape[-2:] == (6, 6):
            # (the columns are strains, not twice the shear strains)
            self.values["plCompliance"][...] = 0.5 * np.eye(6)
        self.toNodes = self.values["v"]
        toModes = self.values["vInv"]
        self.uniform = toModes @ np.ones(toModes.shape[1])

    def strain(self, change):
        """Apply the change of the strain (xx, yy, zz, xy, yz, xz), a deviator."""
        self.values["QStress"] += 2 * np.multiply.outer(self.uniform, change)
        self.values |= run(self.kernel, self.values)

    def stress(self):
        """The stress of the cell, the same at all nodes."""
        nodal = self.toNodes @ self.values["QStress"] + self.values["initialLoading"]
        assert np.abs(nodal - nodal[0]).max() <= 1e-12
        return nodal[0]


def path(*turns, steps=7):
    """The strains of a load that goes to one of the `turns` after the other, from zero."""
    values = np.interp(
        np.arange(steps * len(turns) + 1),
        steps * np.arange(len(turns) + 1),
        (0, *turns),
    )
    return values


# simple shear, and a deviator with all of its components, of the norm one
SHEAR = np.array([0, 0, 0, 1.0, 0, 0]) / 2
MIXED = np.array([1.0, 0.5, -1.5, 0.7, -0.4, 0.9])
MIXED /= 2 * norm(MIXED)


@pytest.mark.parametrize("direction", (SHEAR, MIXED), ids=("shear", "mixed"))
def test_a_growing_load_follows_the_backbone(kernels, direction):
    cell = Cell(kernels["elastic"])
    strains = path(12.0, steps=60)
    for change, strain in zip(np.diff(strains), strains[1:]):
        cell.strain(change * direction)
        expected = 2 * backbone(strain) * direction
        assert np.abs(cell.stress() - expected).max() <= 1e-12
    # all of the elements but the last yield now
    assert cell.values["yieldedSteps"] == len(strains) - 1


@pytest.mark.parametrize("configuration", ("elastic", "elastic-nodal", "poroelastic"))
def test_a_load_that_turns_around_follows_the_rules_of_masing(kernels, configuration):
    cell = Cell(kernels[configuration])
    follow = lambda start, stress, strain: (
        stress + np.sign(strain - start) * 2 * backbone(abs(strain - start) / 2)
    )

    def go(start, end, expected, steps=9):
        for change, strain in zip(
            np.full(steps, (end - start) / steps),
            np.linspace(start, end, steps + 1)[1:],
        ):
            cell.strain(change * MIXED)
            stress = 2 * expected(strain) * MIXED
            assert np.abs(cell.stress() - stress).max() <= 1e-12

    top, bottom, inner = 2.0, -2.0, 0.7
    loading = lambda strain: backbone(strain)
    unloading = lambda strain: follow(top, backbone(top), strain)
    reloading = lambda strain: follow(bottom, -backbone(-bottom), strain)
    small = lambda strain: follow(inner, reloading(inner), strain)
    back = lambda strain: follow(-0.5, small(-0.5), strain)

    go(0, top, loading)
    go(top, bottom, unloading)
    # the branch ends where the backbone curve has the same stress, on the other side
    assert np.isclose(unloading(bottom), -backbone(-bottom))
    # a small loop within the large one
    go(bottom, inner, reloading)
    go(inner, -0.5, small)
    go(-0.5, inner, back)
    # it is closed: the load goes on along the branch before it, and then along the backbone
    go(inner, top, reloading)
    go(top, 7.0, loading)


def test_the_plastic_strain_closes_what_the_stress_lacks(kernels):
    """What the elements release turns into plastic strain: the total strain is that of the
    stress and this one."""
    for configuration in ("elastic", "elastic-nodal", "anisotropic"):
        cell = Cell(kernels[configuration])
        total = np.zeros(6)
        accumulated = 0
        for change in np.diff(path(1.0, -2.0, 3.0)):
            before = cell.values["pstrain"].copy()
            cell.strain(change * MIXED)
            total += change * MIXED
            elastic = cell.stress() / 2
            assert np.abs(cell.values["pstrain"] + elastic - total).max() <= 1e-12
            accumulated += norm(cell.values["pstrain"] - before)
        assert accumulated.min() > 0.5
        assert np.allclose(cell.values["QEtaNodal"], accumulated, rtol=1e-12)


def ofNode(stress, change, limit):
    """What the elements of a node bear after a change of the deviator, one after the other."""
    for share, strength, element in zip(SHARES, STRENGTHS, stress):
        element += share * change
        size = norm(element)
        if size > strength:
            element *= strength / size
    total = stress.sum(axis=0)
    if norm(total) > limit:
        stress *= limit / norm(total)
    return stress.sum(axis=0)


@pytest.mark.parametrize("limit", (HUGE, 0.6), ids=("elements", "with-yield-stress"))
@pytest.mark.parametrize("configuration", ("elastic", "viscoelastic"))
def test_any_path_of_strains_moves_every_element(kernels, configuration, limit):
    """Also one that turns in all directions, and below the strength of the elements together
    also with the yield criterion of Drucker and Prager on top."""
    cell = Cell(kernels[configuration], cohesionTimesCosAngularFriction=limit)
    elements = np.zeros((len(SHARES), 6))
    seed = np.random.default_rng(1967)
    largest = 0
    for _ in range(40):
        change = seed.normal(size=6)
        change[:3] -= change[:3].mean()
        change *= seed.uniform(0, 0.4) / norm(change)
        expected = ofNode(elements, 2 * change, limit)
        cell.strain(change)
        assert np.abs(cell.stress() - expected).max() <= 1e-12
        largest = max(largest, norm(expected))
    assert (largest > 0.999 * limit) == (limit < HUGE)
    borne = np.moveaxis(cell.values["elementStress"], -1, -2)
    assert np.abs(borne - elements).max() <= 1e-12


def test_small_steps_leave_the_elements_alone(kernels):
    """Elements that do not yield need not be stored: their stress follows from what the
    deviator has changed by since."""
    cell = Cell(kernels["elastic"])
    # up, and then back and forth by less than twice the yield strain of the first element
    cell.strain(0.5 * SHEAR)
    stored = cell.values["elementStress"].copy()
    assert np.abs(stored).max() > 0
    for change in (-0.015, -0.015, 0.01, 0.015):
        yielded = int(cell.values["yieldedSteps"])
        cell.strain(change * SHEAR)
        assert cell.values["yieldedSteps"] == yielded
        assert np.array_equal(cell.values["elementStress"], stored)
    # back on the backbone curve
    cell.strain(0.505 * SHEAR)
    assert np.isclose(norm(cell.stress()), backbone(1.0), rtol=1e-12)
    # and only cells that never yielded may skip their nodes
    assert cell.values["checkedSteps"] == 6
    fresh = Cell(kernels["elastic"], yieldMargin=1.0)
    fresh.strain(0.01 * SHEAR)
    assert fresh.values["checkedSteps"] == 0
    cell.values["yieldMargin"][...] = 1.0
    cell.strain(-0.01 * SHEAR)
    assert cell.values["checkedSteps"] == 7


@pytest.mark.parametrize("configuration", ("elastic", "elastic-nodal", "viscoelastic"))
def test_elements_that_yield_together_are_a_yield_stress(kernels, configuration):
    """With one yield strain for all, the solid is elastic up to it and perfectly plastic
    beyond: as without elements, but with their strength as the yield stress."""
    strength = 0.8
    elements = Cell(kernels[configuration], elementStrength=strength * SHARES)
    plain = Cell(
        kernels[configuration],
        name="plasticity",
        cohesionTimesCosAngularFriction=strength,
    )
    seed = np.random.default_rng(7)
    for _ in range(12):
        change = seed.normal(size=6)
        change[:3] -= change[:3].mean()
        for cell in (elements, plain):
            cell.strain(0.3 * change)
    assert plain.values["yieldedSteps"] > 5
    for name in ("QStress", "QEtaNodal", "pstrain", "QMemory"):
        if name in plain.values:
            expected = plain.values[name]
            difference = np.abs(elements.values[name] - expected).max()
            assert difference <= 1e-12 * np.abs(expected).max(), name

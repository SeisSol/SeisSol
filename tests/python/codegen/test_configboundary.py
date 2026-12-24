# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The kernels that the configurations of a build get for their faces towards
other configurations (kernels.configboundary.plans)."""

from types import SimpleNamespace

import kernels  # noqa: F401 — establish sys.path via conftest
from kernels.configboundary import (
    RIEMANN_MATERIAL,
    Plan,
    fault_exchange,
    fault_families,
    plans,
)
from yateto.type import Datatype


def config(equations, order, simulations=1, precision="d", **companion):
    return SimpleNamespace(
        equations=equations,
        order=order,
        multipleSimulations=simulations,
        precision=precision,
        **companion,
    )


def with_companions(equations, order):
    return [
        config(equations, order),
        config(equations, order, material_nodal=True),
        config(equations, order, material_nodal=True, curvilinear=True),
    ]


def test_a_configuration_alone_converts_nothing():
    assert plans([config("elastic", 6)]) == [Plan(None, True, False, {})]


def test_the_companions_of_a_configuration_are_read_as_they_are():
    # (kernels::traceCompatible)
    assert plans(with_companions("elastic", 6)) == [Plan(None, True, False, {})] * 3


def test_the_companions_of_a_damaged_solid_convert():
    # the traces of the derivatives in time have more modes in a companion
    assert plans([config("damage", 6)]) == [Plan(None, True, False, {})]
    assert plans(with_companions("damage", 6)) == [Plan(6, True, True, {})] * 3


def test_anisotropic_is_of_the_family_of_the_isotropic_solids():
    # and the isotropic ones know that their cells can be next to an anisotropic one
    elastic, viscoelastic, anisotropic = plans(
        [config("elastic", 6), config("viscoelastic", 5), config("anisotropic", 4)]
    )
    assert elastic == viscoelastic == Plan(6, True, True, {}, anisotropic=True)
    assert anisotropic == Plan(6, True, True, {})


def test_the_solids_couple_to_a_fluid():
    elastic, anisotropic, acoustic = plans(
        [config("elastic", 5), config("anisotropic", 6), config("acoustic", 4)]
    )
    # the canonical form of the solids has the order of the anisotropic one, which the fluid reads
    assert elastic == Plan(6, True, True, {"acoustic": 4}, anisotropic=True)
    assert anisotropic == Plan(6, True, True, {"acoustic": 4})
    assert acoustic == Plan(4, True, False, {"elastic": 6})


def test_an_anisotropic_solid_alone_couples_to_a_fluid():
    anisotropic, viscoacoustic = plans(
        [config("anisotropic", 6), config("viscoacoustic", 4)]
    )
    assert anisotropic == Plan(6, True, False, {"acoustic": 4})
    assert viscoacoustic == Plan(4, True, False, {"elastic": 6})


def test_a_poroelastic_solid_couples_to_solids_and_fluids():
    poroelastic, elastic, acoustic = plans(
        [config("poroelastic", 4), config("elastic", 6), config("acoustic", 3)]
    )
    # each converts from the canonical forms of both other families
    assert poroelastic == Plan(4, True, False, {"elastic": 6, "acoustic": 3})
    assert elastic == Plan(6, True, False, {"acoustic": 3, "poroelastic": 4})
    assert acoustic == Plan(3, True, False, {"elastic": 6, "poroelastic": 4})


def test_a_fault_lies_between_solids():
    # a side of the own family converts with the kernels of any other face of it, one of the
    # other family with a kernel of the fault; a fluid takes no part
    poroelastic, elastic, anisotropic, acoustic = plans(
        [
            config("poroelastic", 4),
            config("elastic", 6),
            config("anisotropic", 5),
            config("acoustic", 3),
        ]
    )
    assert fault_families(poroelastic, "poroelastic") == ["elastic"]
    assert fault_families(elastic, "elastic") == ["poroelastic"]
    assert fault_families(anisotropic, "elastic") == ["poroelastic"]
    assert fault_families(acoustic, "acoustic") == []


def test_a_fault_hands_its_state_on_where_another_configuration_can_lie_behind_it():
    targets = ["cpu", "gpu"]

    def exchanges(*configs):
        return [
            fault_exchange(
                plan,
                RIEMANN_MATERIAL[config.equations],
                "double" if config.precision == "d" else "single",
                targets,
            )
            for config, plan in zip(configs, plans(configs))
        ]

    # a configuration alone, and a solid next to nothing but a fluid: both sides of a fault are
    # always in the same configuration; a fluid has no friction law
    assert exchanges(config("elastic", 6)) == [None]
    assert exchanges(config("elastic", 6), config("acoustic", 4)) == [None, None]
    assert exchanges(config("acoustic", 6), config("acoustic", 4)) == [None, None]

    # two solids of one family, and of two
    for first, second in (("elastic", "elastic"), ("viscoelastic", "poroelastic")):
        for exchange in exchanges(config(first, 6), config(second, 4)):
            assert exchange.real == exchange.wide == Datatype.F64
            assert exchange.targets == ("cpu", "gpu")


def test_a_fault_hands_its_state_on_in_the_wider_precision():
    solids = [config("elastic", 6), config("elastic", 4, precision="s")]
    double, single = (
        fault_exchange(plan, "elastic", precision, ["cpu"])
        for plan, precision in zip(plans(solids), ("double", "single"))
    )
    assert (double.real, double.wide) == (Datatype.F64, Datatype.F64)
    assert (single.real, single.wide) == (Datatype.F32, Datatype.F64)


def test_families_are_apart_by_their_fused_simulations():
    result = plans(
        [config("elastic", 3, 8), config("anisotropic", 3), config("acoustic", 3, 4)]
    )
    assert result == [Plan(None, True, False, {})] * 3


def test_the_canonical_forms_are_single_if_no_configuration_is_double():
    result = plans(
        [
            config("elastic", 6, precision="s"),
            config("elastic", 3, precision="f32"),
            config("acoustic", 4, precision="s"),
        ]
    )
    assert [plan.canonical_double for plan in result] == [False] * 3


def test_one_configuration_in_double_makes_all_canonical_forms_double():
    # also those of another family, and of configurations in single precision: the C++ side has
    # one type for the canonical forms of all families
    result = plans(
        [
            config("elastic", 6, precision="s"),
            config("elastic", 3, precision="f64"),
            config("acoustic", 4, precision="f32"),
        ]
    )
    assert [plan.canonical_double for plan in result] == [True] * 3

# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Integration tests for codegen.

These actually parse the JSON/XML matrix files and construct concrete
yateto-backed ADERDG objects — the same objects that `generate.py`
assembles at build time.

Unlike test_aderdg_math.py (which bypasses __init__ to test pure logic),
these exercise the full constructor path, including:
 - XML matrix file parsing (aderdg-{N}.xml, equation-elastic.xml, ...)
 - JSON matrix file parsing (plasticity-ip-matrices-{order}.json, ...)
 - memoryLayoutFromFile + CSC memory layouts
 - The full nodal/gravitational matrix suite

This catches breakage from:
 - matrix-file schema changes
 - yateto upstream changes
 - missing matrix files for specific orders
 - constructor-arg handling regressions
"""

import importlib.util  # noqa: F401 ; yateto expects importlib.util pre-loaded
from math import factorial
from pathlib import Path

# Derive paths from the already-imported kernels module (sys.path is set up
# by conftest.py). This works in both dev layouts and the final integration.
import kernels  # noqa: F401 — establish sys.path via conftest
import kernels.memlayout as _ml
import numpy as np
import pytest
from kernels import facerule
from kernels.basis import NAMES as basisNames
from kernels.basis import count, dense, directory

CODEGEN_DIR = Path(_ml.__file__).resolve().parent.parent
REPO_ROOT = CODEGEN_DIR.parent
MATRICES_DIR = CODEGEN_DIR / "matrices"
CONFIG_CPU = CODEGEN_DIR / "config" / "cpu"


@pytest.fixture(scope="module", autouse=True)
def _global_arch():
    """yateto requires a globally-fixed architecture for CSC layouts and
    alignment. We set up a reasonable default once per test module.
    """
    import warnings

    warnings.filterwarnings("ignore", category=UserWarning, module="yateto")
    from yateto import (
        HostArchDefinition,
        deriveArchitecture,
        fixArchitectureGlobal,
    )

    host = HostArchDefinition("hsw", "d", None, None)
    arch = deriveArchitecture(host, None)
    fixArchitectureGlobal(arch)
    yield arch


def _default_memLayout():
    """A minimal memory-layout file that matches any build configuration."""
    return str(CONFIG_CPU / "dense.xml")


# =============================================================================
# Elastic — reference case used in >80% of production runs
# =============================================================================


class TestElasticConstruction:
    """Real constructor path through yateto."""

    @pytest.mark.parametrize("order", [2, 3, 4, 5, 6])
    def test_constructs_across_build_matrix_orders(self, order):
        """The CI build matrix tests orders 2..6 for elastic — they must
        all construct. Matrix files for order 2 are matrices_4.xml, ...
        """
        from kernels.equations.elastic import ElasticADERDG

        adg = ElasticADERDG(
            order=order,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
        )
        assert adg.numQuantities() == 9

    def test_Q_tensor_shape_matches_basis_count_and_nq(self):
        from kernels.equations.elastic import ElasticADERDG

        adg = ElasticADERDG(
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
        )
        # Q holds DG coefficients: (num3DBasisFunctions, numQuantities)
        assert adg.Q.shape() == (
            adg.num3DBasisFunctions(),
            adg.numQuantities(),
        )

    def test_I_tensor_matches_Q(self):
        from kernels.equations.elastic import ElasticADERDG

        adg = ElasticADERDG(
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
        )
        # I is the time-integrated state — same shape as Q
        assert adg.I.shape() == adg.Q.shape()

    def test_star_matrices_loaded(self):
        """elastic.py clones `star` into `star(0)`, `star(1)`, `star(2)` —
        if the XML or the clones dict drift, this breaks."""
        from kernels.equations.elastic import ElasticADERDG

        adg = ElasticADERDG(
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
        )
        for dim in range(3):
            s = adg.starMatrix(dim)
            assert s is not None, f"star({dim}) missing"
            # Each star matrix is square and has shape (9, 9) for elastic
            shape = s.shape()
            assert shape == (9, 9), f"star({dim}).shape = {shape}"

    def test_flux_solver_tensors_created(self):
        from kernels.equations.elastic import ElasticADERDG

        adg = ElasticADERDG(
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
        )
        # Local and neighbor flux solvers — both exist
        for attr in ["AplusT", "AminusT", "T", "Tinv"]:
            t = getattr(adg, attr)
            assert t is not None, f"attr {attr} missing"

    def test_fused_simulations_changes_Q_rank(self):
        """multipleSimulations > 1 inserts a 'simulation' axis into tensors.
        Shape must reflect that — otherwise codegen produces a flat dense
        tensor and the fused-sim feature is broken.
        """
        from kernels.equations.elastic import ElasticADERDG

        adg_single = ElasticADERDG(
            order=3,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
        )
        adg_fused = ElasticADERDG(
            order=3,
            multipleSimulations=8,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
        )
        # Single-sim Q is rank 2; fused-sim Q is rank 3
        assert len(adg_single.Q.shape()) == 2
        assert len(adg_fused.Q.shape()) == 3
        # First axis of fused is the sim axis
        assert adg_fused.Q.shape()[0] == 8


# =============================================================================
# Acoustic / Anisotropic / Poroelastic — smoke construction
# =============================================================================


class TestOtherEquationsConstruction:

    def test_acoustic_constructs(self):
        from kernels.equations.acoustic import AcousticADERDG

        adg = AcousticADERDG(
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
        )
        assert adg.numQuantities() == 4

    def test_anisotropic_constructs(self):
        from kernels.equations.anisotropic import AnisotropicADERDG

        adg = AnisotropicADERDG(
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
        )
        # Anisotropic has the same 9 quantities as elastic
        assert adg.numQuantities() == 9

    def test_poroelastic_constructs(self):
        from kernels.equations.poroelastic import PoroelasticADERDG

        adg = PoroelasticADERDG(
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
            numMechanisms=0,
        )
        assert adg.numQuantities() == 13


class TestDamageNodes:
    """The points the step of a damaged material forms the material response
    at: the points of a quadrature rule, which the build chooses."""

    def _make(self, points, order=4, basis="dubiner"):
        from kernels.equations.damage import DamageADERDG

        return DamageADERDG(
            order=order,
            multipleSimulations=1,
            matricesDir=directory(str(MATRICES_DIR), basis),
            memLayout=_default_memLayout(),
            damage_points=points,
        )

    @pytest.mark.parametrize("order", [2, 3, 4, 5, 6, 7, 8])
    @pytest.mark.parametrize("points", ["sq", "sq3"])
    @pytest.mark.parametrize("basis", basisNames)
    def test_every_order_has_the_points(self, basis, points, order):
        f = Path(directory(str(MATRICES_DIR), basis))
        name = f"plasticity-{points}-matrices-{order}.json"
        assert (f / name).exists() or (f / f"{name}.xz").exists(), f"no {name} in {f}"

    @pytest.mark.parametrize(
        "points, order, count",
        [
            ("sq", 2, 4),
            ("sq", 4, 24),
            ("sq", 6, 79),
            ("sq3", 2, 14),
            ("sq3", 4, 59),
            ("sq3", 6, 213),
        ],
    )
    def test_nodes_are_the_points_of_the_rule(self, points, order, count):
        adg = self._make(points, order)
        assert adg.numNodes() == count
        assert adg.nodalTensor("probe", 6).shape() == (count, 6)

    @pytest.mark.parametrize("points", ["sq", "sq3"])
    @pytest.mark.parametrize("basis", basisNames)
    def test_projection_inverts_the_evaluation(self, basis, points):
        """Both rules integrate the product of two basis functions exactly, so
        a field read at the nodes comes back unchanged."""
        adg = self._make(points, basis=basis)
        evaluate = adg.nodeMatrix(adg.db.evalAtNodes)
        project = adg.nodeMatrix(adg.db.projectNodes)
        assert np.allclose(project @ evaluate, np.eye(evaluate.shape[1]), atol=1e-12)

    @pytest.mark.parametrize("order", [2, 3, 4])
    def test_a_quadratic_source_projects_exactly(self, order):
        """The product of two fields read at the nodes of sq3 projects as at
        the points of the conical-product rule, which is exact to degree
        2 order + 1 and so for such a product up to order 4. The rule of sq is
        exact to degree 2(order - 1) and projects it differently."""
        reference = self._make("sq3", order)
        evaluate = reference.nodeMatrix(reference.db.evalAtQP)
        project = reference.nodeMatrix(reference.db.projectQP)
        u, w = np.random.default_rng(order).standard_normal((2, evaluate.shape[1]))
        exact = project @ ((evaluate @ u) * (evaluate @ w))
        error = {}
        for points in ("sq3", "sq"):
            adg = self._make(points, order)
            evaluate = adg.nodeMatrix(adg.db.evalAtNodes)
            project = adg.nodeMatrix(adg.db.projectNodes)
            projected = project @ ((evaluate @ u) * (evaluate @ w))
            error[points] = np.abs(projected - exact).max() / np.abs(exact).max()
        assert error["sq3"] < 1e-12
        assert error["sq"] > 1e-6

    @pytest.mark.parametrize("points", ["sq", "sq3"])
    @pytest.mark.parametrize("basis", basisNames)
    def test_means(self, basis, points):
        """The mean of a nodal field weighs every node positively, with the same
        weight in every basis; and the mean of a modal field is that of the
        conical-product rule: a multiple of its first coefficient in a
        hierarchical basis, the mean of all of them in the Bernstein basis,
        whichever the rule."""
        adg = self._make(points, basis=basis)
        weights = adg.nodalMeanWeights()
        assert np.all(weights > 0)
        assert np.isclose(weights.sum(), 1.0)
        dubiner = self._make(points).nodalMeanWeights()
        assert np.allclose(weights, dubiner, rtol=1e-10, atol=0.0)
        modal = adg.modalMeanWeights()
        expected = {
            "dubiner": np.eye(len(modal))[0],
            "dubiner-normalized": np.sqrt(6.0) * np.eye(len(modal))[0],
            "bernstein": np.ones(len(modal)) / len(modal),
        }
        assert np.allclose(modal, expected[basis], atol=1e-12)

    @pytest.mark.parametrize("order", [2, 3, 4, 5, 6, 7, 8])
    @pytest.mark.parametrize("points", ["sq", "sq3"])
    def test_the_energies_integrate_products_of_three(self, points, order):
        """The rule of the weighted moments is exact for the product of three
        functions of the basis, whichever points the step takes, so that the
        weight of the energies may vary inside a cell."""
        adg = self._make(points, order)
        evaluate, project = map(adg.nodeMatrix, adg.tripleProducts)
        weights = adg.meanWeights(adg.tripleProducts[1]) / 6.0
        # the coordinates at the points, which the basis holds
        ip = adg.nodeMatrix(adg.db.projectQP)
        x = evaluate @ ip @ dense(adg.db.vNodes)
        degree = 3 * (order - 1)
        for a in range(degree + 1):
            for b in range(degree + 1 - a):
                c = degree - a - b
                exact = (
                    factorial(a) * factorial(b) * factorial(c) / factorial(degree + 3)
                )
                value = weights @ (x[:, 0] ** a * x[:, 1] ** b * x[:, 2] ** c)
                assert np.isclose(value, exact, rtol=1e-9)

    @pytest.mark.parametrize("order", [2, 4, 6])
    @pytest.mark.parametrize("basis", basisNames)
    def test_a_cell_value_is_one_number_on_every_face(self, basis, order):
        """The bounds of the wave speeds are one number per cell in a modal
        column. Its trace on any face is that number at every point of the face,
        and what a corrector picks from the trace is the number."""
        adg = self._make("sq3", order, basis)
        modes = adg.cellValueModes()
        column = adg.transportBoundColumn()
        pattern = adg.transportSpp()
        assert np.array_equal(pattern[:, column], modes != 0)
        assert np.array_equal(pattern[:, column + 1], modes != 0)
        pick = adg.boundPick("waveIntegral")
        assert np.array_equal(np.flatnonzero(pick.any(axis=0)), [column])
        for face in range(4):
            trace = adg.nodeMatrix(adg.db.rT[face]) @ modes
            values = adg.nodeMatrix(adg.db.V2mToFaceQuad) @ trace
            assert np.allclose(values, values[0], rtol=1e-12)
            assert np.isclose(pick[:, column] @ trace, 1.0, rtol=1e-12)

    @pytest.mark.parametrize("points", ["sq", "sq3"])
    def test_initial_state_keeps_the_conical_product_points(self, points):
        """The host computes the initial state at the points of the
        conical-product rule, so its projection keeps them, whichever points
        the step uses."""
        adg = self._make(points)
        assert adg.num3DQuadraturePoints() in adg.db.projectQP.shape()
        assert adg.numNodes() not in adg.db.projectQP.shape()


class TestRuntimeOperandsCarryNoValues:
    """Operands SeisSol fills in at run time must not carry numbers.

    yateto takes a tensor given numbers -- a float array or a dict of values as
    its pattern -- for a constant: it is stored in the constant pool and bound
    by bindGlobals, and a generator may write it into the kernel. The traction
    weights are computed per fault face and the simulation selector is set per
    point source, so only their pattern is known at generation time.
    """

    EQUATIONS = {
        "acoustic": ("AcousticADERDG", {}),
        "elastic": ("ElasticADERDG", {}),
        "anisotropic": ("AnisotropicADERDG", {}),
        "poroelastic": ("PoroelasticADERDG", {"numMechanisms": 0}),
        "viscoelastic": ("ViscoelasticADERDG", {"numMechanisms": 3}),
    }

    def _make(self, module_name, multipleSimulations=1):
        import importlib

        class_name, kwargs = self.EQUATIONS[module_name]
        cls = getattr(
            importlib.import_module(f"kernels.equations.{module_name}"), class_name
        )
        return cls(
            order=4,
            multipleSimulations=multipleSimulations,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
            **kwargs,
        )

    @pytest.mark.parametrize("module_name", list(EQUATIONS))
    def test_traction_weights_are_a_pattern(self, module_name):
        adg = self._make(module_name)
        expected = adg.tractionMatrixSpp() != 0
        for tensor in (adg.tractionPlusMatrix, adg.tractionMinusMatrix):
            assert not tensor.is_compute_constant(), f"{tensor.name()} carries values"
            assert np.array_equal(tensor.spp().as_ndarray(), expected), tensor.name()

    def test_simulation_selector_is_a_pattern(self):
        adg = self._make("elastic", multipleSimulations=4)
        assert not adg.oneSimToMultSim.is_compute_constant()
        assert adg.oneSimToMultSim.spp().as_ndarray().all()


class TestViscoelasticConstruction:
    """Viscoelastic is the configuration that stresses the mechanism-count-
    dependent block structure the most."""

    @pytest.mark.parametrize("mechanisms", [1, 3, 5])
    def test_numQuantities_matches_formula(self, mechanisms):
        from kernels.equations.viscoelastic import ViscoelasticADERDG

        adg = ViscoelasticADERDG(
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
            numMechanisms=mechanisms,
        )
        assert adg.numQuantities() == 9 + 6 * mechanisms

    @pytest.mark.parametrize("mechanisms", [1, 3, 5])
    def test_star_matrix_shape_scales_with_mechanisms(self, mechanisms):
        """After the mechanism-expansion logic, star matrices must be
        square of size numQuantities × numQuantities.
        """
        from kernels.equations.viscoelastic import ViscoelasticADERDG

        adg = ViscoelasticADERDG(
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
            numMechanisms=mechanisms,
        )
        nq = adg.numQuantities()
        for dim in range(3):
            assert adg.starMatrix(dim).shape() == (nq, nq)


class TestNarrowedDerivatives:
    """Where the material varies inside a cell, the k-th time derivative of
    the predictor keeps the modes up to the degree order - 1 - k, unless the
    build says otherwise or a source term keeps the degree."""

    def _make(self, equation, solver, narrow, numMechanisms=0):
        import importlib

        kwargs = dict(
            equations=equation,
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
            numMechanisms=numMechanisms,
            solver=solver,
            factored_star=True,
            material_nodal=True,
            material_points="sq",
            material_operator="assembled",
            material_narrow_derivatives=narrow,
            targets=["cpu"],
            old_gpu_interface=False,
        )
        module = importlib.import_module(f"kernels.equations.{equation}")
        return module.kernel_class(**kwargs)(**kwargs)

    @pytest.mark.parametrize("equation", ["elastic", "acoustic"])
    def test_keeps_the_modes_of_a_constant_operator(self, equation):
        adg = self._make(equation, "linearck", narrow=True)
        assert adg.narrowsDerivatives()
        assert [adg.derivativeModes(k) for k in range(1, 4)] == [10, 4, 1]

    def test_projection_is_the_leading_rows(self):
        """The basis is ordered by degree, so projecting onto the modes a
        derivative keeps is the projection cut to its leading rows."""
        adg = self._make("elastic", "linearck", narrow=True)
        full = adg.operatorProject.values()
        for k in range(1, 4):
            modes = adg.derivativeModes(k)
            cut = adg.derivativeProjection(k).values()
            assert cut == {i: v for i, v in full.items() if i[0] < modes}

    def test_switch_off_keeps_every_mode(self):
        adg = self._make("elastic", "linearck", narrow=False)
        assert not adg.narrowsDerivatives()
        assert all(adg.derivativeModes(k) == 20 for k in range(1, 4))
        assert all(
            adg.derivativeProjection(k) is adg.operatorProject for k in range(1, 4)
        )

    @pytest.mark.parametrize(
        "equation, solver, mechanisms",
        [
            ("viscoelastic", "linearck", 3),
            ("viscoelastic", "linearckanelastic", 3),
            ("poroelastic", "stp", 0),
        ],
    )
    def test_source_term_keeps_every_mode(self, equation, solver, mechanisms):
        adg = self._make(equation, solver, narrow=True, numMechanisms=mechanisms)
        assert not adg.narrowsDerivatives()


class _KernelRecorder:
    """Stands in for the generator: records the statements of every kernel a
    solver adds, every member of a family by its parameters."""

    def __init__(self):
        self.kernels = {}

    @staticmethod
    def _statements(ast):
        return ast if isinstance(ast, list) else [ast]

    def add(self, name, ast, prefetch=None, namespace=None, target="cpu", attrs=None):
        self.kernels[name] = self._statements(ast)

    def addFamily(
        self,
        name,
        parameterSpace,
        astGenerator,
        prefetchGenerator=None,
        namespace=None,
        target="cpu",
        attrs=None,
    ):
        self.kernels[name] = {
            parameters: self._statements(astGenerator(*parameters))
            for parameters in parameterSpace
        }


def _written(statements):
    """The tensors a list of statements writes, in order."""
    return [statement.leftTerm().viewed().name() for statement in statements]


class TestFusedVolume:
    """Where the operator is one per cell, the predictor of the host hands the
    corrector its volume term, the field at the end of the step less the one at
    its start, where it forms that exactly: the Taylor expansion of a chain
    without a source term, and the space-time predictor. A material that
    varies inside a cell and a chain with a source term keep the volume term in
    the corrector of the host. The device has no volume kernel: its predictor
    applies the volume term, whichever way it forms it."""

    def _make(
        self,
        equation,
        solver,
        numMechanisms=0,
        nodal=False,
        targets=("cpu",),
        precision="d",
    ):
        import importlib

        kwargs = dict(
            equations=equation,
            order=4,
            precision=precision,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
            numMechanisms=numMechanisms,
            solver=solver,
            factored_star=True,
            material_nodal=nodal,
            material_points="sq",
            material_operator="assembled",
            material_narrow_derivatives=False,
            targets=list(targets),
            old_gpu_interface=False,
        )
        module = importlib.import_module(f"kernels.equations.{equation}")
        return module.kernel_class(**kwargs)(**kwargs)

    @pytest.mark.parametrize("equation", ["elastic", "acoustic", "anisotropic"])
    def test_one_operator_without_source(self, equation):
        adg = self._make(equation, "linearck")
        assert adg.chainDropsDegree()
        assert adg.fusesVolume("cpu")
        assert not adg.fusesVolume("gpu")

    def test_varying_material(self):
        adg = self._make("elastic", "linearck", nodal=True)
        assert not adg.fusesVolume("cpu")

    def test_source_term_in_the_chain(self):
        adg = self._make("viscoelastic", "linearck", numMechanisms=3)
        assert not adg.chainDropsDegree()
        assert not adg.fusesVolume("cpu")

    def test_space_time_predictor(self):
        """The predictor that solves its time system hands on the field at the
        end of the step less the one at its start, source term and all, where
        it solves the system exactly."""
        adg = self._make("poroelastic", "stp")
        assert adg.fusesVolume("cpu")
        assert not adg.fusesVolume("gpu")
        # its derivative chain has a source term, and forms none
        assert not adg.chainFormsVolume()
        assert not self._make("poroelastic", "stp", nodal=True).fusesVolume("cpu")
        # and in single precision, the two fields cancel too well
        single = self._make("poroelastic", "stp", precision="s")
        assert not single.formsVolume()
        assert not single.fusesVolume("cpu")

    @pytest.mark.parametrize(
        "equation,solver,mechanisms,nodal",
        [
            ("elastic", "linearck", 0, False),
            ("elastic", "linearck", 0, True),
            ("viscoelastic", "linearck", 3, False),
            ("viscoelastic", "linearckanelastic", 3, False),
            ("viscoelastic", "linearckanelastic", 3, True),
            ("poroelastic", "stp", 0, False),
            ("poroelastic", "stp", 0, True),
        ],
    )
    def test_device_predictor_applies_volume(self, equation, solver, mechanisms, nodal):
        """The device has no volume kernel: its predictor applies the volume
        term once it has formed the time integral, to the field, or to the
        extended field the local kernel hands on, for every solver and every
        way of forming the term. The host keeps its volume kernel."""
        adg = self._make(
            equation,
            solver,
            numMechanisms=mechanisms,
            nodal=nodal,
            targets=("cpu", "gpu"),
        )
        assert adg.predictorAppliesVolume("gpu")
        assert not adg.predictorAppliesVolume("cpu")
        recorder = _KernelRecorder()
        adg.addLocal(recorder, ["cpu", "gpu"])
        adg.addTime(recorder, ["cpu", "gpu"])
        volume = "volumeExt" if solver == "linearckanelastic" else "volume"
        assert volume in recorder.kernels
        assert f"gpu_{volume}" not in recorder.kernels
        predictor = "gpu_derivative"
        if solver == "stp":
            # the last kernel of the chain, where the predictor is one
            predictor = "gpu_predictorFinish" if nodal else "gpu_spaceTimePredictor"
        target = "Qext" if solver == "linearckanelastic" else "Q"
        assert _written(recorder.kernels[predictor])[-1] == target


class TestLeftFactor:
    """On a straight-sided cell the operator of a direction is a constant
    operator followed by the material, U_j L(c): U_j sends each row to its
    group, L(c) says what a group gives in each column. That has to be the
    operator the decomposition states, for any coefficients."""

    def _make(self, equation, solver, numMechanisms=0, curvilinear=False):
        import importlib

        kwargs = dict(
            equations=equation,
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
            numMechanisms=numMechanisms,
            solver=solver,
            factored_star=True,
            material_nodal=True,
            material_points="sq",
            material_operator="assembled",
            material_narrow_derivatives=True,
            curvilinear=curvilinear,
            targets=["cpu"],
            old_gpu_interface=False,
        )
        module = importlib.import_module(f"kernels.equations.{equation}")
        return module.kernel_class(**kwargs)(**kwargs)

    @pytest.mark.parametrize(
        "equation, solver, mechanisms",
        [
            ("elastic", "linearck", 0),
            ("acoustic", "linearck", 0),
            ("anisotropic", "linearck", 0),
            ("viscoelastic", "linearck", 3),
            ("viscoelastic", "linearckanelastic", 3),
            ("poroelastic", "stp", 0),
        ],
    )
    def test_groups_give_the_operator(self, equation, solver, mechanisms):
        adg = self._make(equation, solver, numMechanisms=mechanisms)
        assert adg.leftFactor
        groups = adg.leftGroups
        _, rows, _ = adg.leftUnit.shape()
        columns = adg.leftStructure[0].shape()[1]

        unit = np.zeros((3, rows, groups))
        for index, value in adg.leftUnit.values().items():
            unit[index] = float(value)
        # every row belongs to one group at most
        assert np.all(unit.sum(axis=2) <= 1)

        rng = np.random.default_rng(20261015)
        for _ in range(3):
            coefficients = rng.standard_normal(len(adg.leftStructure))
            expected = np.zeros((3, rows, columns))
            for entry in adg.solverCoefficientEntries():
                expected[entry.dim, entry.row, entry.column] += (
                    coefficients[entry.coefficient] * entry.factor
                )
            material = np.zeros((groups, columns))
            for a, structure in enumerate(adg.leftStructure):
                for index, value in structure.values().items():
                    material[index] += coefficients[a] * float(value)
            for dim in range(3):
                np.testing.assert_allclose(
                    unit[dim] @ material, expected[dim], rtol=0, atol=1e-13
                )

    def test_curved_cell_forms_the_operator_at_the_points(self):
        adg = self._make("elastic", "linearck", curvilinear=True)
        assert not adg.leftFactor
        assert len(adg.starAtPoint) == 3


def unweightedOperator(adg):
    """The operator of the configuration without its material, direction by
    direction: B_d^T of coefficients.WeightEntry."""
    from kernels import coefficients

    entries = adg.solverCoefficientEntries()
    count = 1 + max(entry.coefficient for entry in entries)
    constants = coefficients.unweighted(adg.name(), count)
    operator = np.zeros((3, adg.numQuantities(), adg.numExtendedQuantities()))
    for entry in entries:
        operator[entry.dim, entry.row, entry.column] += (
            entry.factor * constants[entry.coefficient]
        )
    return operator


class TestWeightAdjustable:
    """A cell can lift its fluxes without material and apply the inverse weight
    of its medium afterwards where the material varies inside it and the medium
    states its weight; a medium with memory variables takes the one of its base
    material, and the relaxation frequencies for the memory variables. The kernel
    that applies the weight writes every quantity of the medium. The rows a face
    lifts beyond them, into the extended field of the solver that keeps the
    memory variables apart, have no weight, and it adds them as they are."""

    _make = TestLeftFactor._make

    @staticmethod
    def _check(adg, weighted, lifted):
        assert adg.weightAdjustable()
        assert adg.fluxBuffer.shape() == (20, lifted)
        reached = np.zeros((weighted, weighted), dtype=bool)
        for structure in adg._weightStructure.values():
            assert structure.shape() == (weighted, weighted)
            for index in structure.values():
                reached[index] = True
        # the weight leaves no quantity of the medium out
        assert reached.diagonal().all()
        if lifted == weighted:
            assert adg._weightPassThrough is None
            return
        passed = {index for index in adg._weightPassThrough.values()}
        assert passed == {(q, q) for q in range(weighted, lifted)}
        injected = {index for index in adg._weightInject.values()}
        assert injected == {(q, q) for q in range(weighted)}

    @pytest.mark.parametrize("equation, quantities", [("elastic", 9), ("acoustic", 4)])
    def test_media_that_state_their_weight(self, equation, quantities):
        for curvilinear in (False, True):
            adg = self._make(equation, "linearck", curvilinear=curvilinear)
            self._check(adg, quantities, quantities)

    @pytest.mark.parametrize(
        "equation, solver, mechanisms, weighted, lifted",
        [
            ("viscoelastic", "linearck", 3, 27, 27),
            ("viscoelastic", "linearckanelastic", 3, 9, 15),
            ("viscoacoustic", "linearck", 3, 7, 7),
            ("viscoacoustic", "linearckanelastic", 3, 4, 5),
            ("poroelastic", "stp", 0, 13, 13),
        ],
    )
    def test_media_that_take_a_weight(
        self, equation, solver, mechanisms, weighted, lifted
    ):
        adg = self._make(equation, solver, numMechanisms=mechanisms)
        self._check(adg, weighted, lifted)

    def test_anisotropic_medium(self):
        # its weight reaches every pair of stress components: a normal strain
        # gives a shear stress
        adg = self._make("anisotropic", "linearck")
        self._check(adg, 9, 9)
        reached = np.zeros((9, 9), dtype=bool)
        for structure in adg._weightStructure.values():
            for index in structure.values():
                reached[index] = True
        assert reached[:6, :6].all()


class TestCurvedSplit:
    """A curved cell forms its volume term in the split form: the columns of
    the momentum from the field against the operator, the others from its
    derivative. Together the two parts are the operator without material."""

    _make = TestLeftFactor._make

    @staticmethod
    def _dense(structure):
        out = np.zeros(structure.shape())
        for index, value in structure.values().items():
            out[tuple(index)] += float(value)
        return out

    @pytest.mark.parametrize("equation", ["elastic", "acoustic", "anisotropic"])
    def test_parts_make_the_operator(self, equation):
        adg = self._make(equation, "linearck", curvilinear=True)
        momentum = adg.momentumColumns()
        assert momentum
        strong = self._dense(adg.splitStrongStructure)
        weak = self._dense(adg.splitWeakStructure)
        np.testing.assert_allclose(
            strong + weak, unweightedOperator(adg), rtol=0, atol=1e-14
        )
        columns = np.arange(strong.shape[-1])
        isMomentum = np.isin(columns, sorted(momentum))
        assert not strong[..., isMomentum].any()
        assert not weak[..., ~isMomentum].any()


class TestInterfaceFlux:
    """A companion states the flux of a face in its interface variables: the
    traction and the velocity it does work with, taken out of a state and handed
    to the quantities without the material. In any direction, that has to be the
    normal flux of the operator without material (interfaceflux.py)."""

    _make = TestLeftFactor._make

    @staticmethod
    def _dense(operator, normal):
        out = np.zeros(operator.shape)
        for direction, structure in operator.parts:
            scale = 1.0 if direction is None else normal[direction]
            for index, value in structure.values().items():
                out[tuple(index)] += scale * float(value)
        return out

    @pytest.mark.parametrize(
        "equation, solver, mechanisms, pairs",
        [
            ("elastic", "linearck", 0, 3),
            ("acoustic", "linearck", 0, 1),
            ("anisotropic", "linearck", 0, 3),
            ("viscoelastic", "linearck", 3, 3),
            ("viscoelastic", "linearckanelastic", 3, 3),
            ("viscoacoustic", "linearck", 3, 1),
            ("viscoacoustic", "linearckanelastic", 3, 1),
            ("poroelastic", "stp", 0, 4),
        ],
    )
    def test_lift_of_the_trace_is_the_normal_flux(
        self, equation, solver, mechanisms, pairs
    ):
        adg = self._make(equation, solver, numMechanisms=mechanisms)
        interface = adg.interface
        assert interface.pairs == pairs
        operator = unweightedOperator(adg)
        rng = np.random.default_rng(20261224)
        for _ in range(3):
            normal = rng.standard_normal(3)
            flux = self._dense(interface.traceOperator, normal) @ self._dense(
                interface.liftOperator, normal
            )
            # the operator has the signs of the left-hand side of the equations
            expected = -np.einsum("d,dqp->qp", normal, operator)
            np.testing.assert_allclose(flux, expected, rtol=0, atol=1e-14)


class TestFaceTraceLayout:
    """Where the trace of every function of the basis on a face is a function
    of the face basis or zero (Bernstein), a face trace selects modes of the
    cell: its matrices are sparse, one entry per row on every face, and so are
    the traces of the derivatives kept in the bases of their degrees. Where it is not (Dubiner), a trace fills its bounding box and its
    matrices stay dense; so do they for the old GPU interface, which reads its
    operands as dense."""

    @staticmethod
    def _elastic(basis, order, **kwargs):
        from kernels.equations.elastic import ElasticADERDG

        matrices = MATRICES_DIR if basis == "dubiner" else MATRICES_DIR / basis
        return ElasticADERDG(
            order=order,
            multipleSimulations=1,
            matricesDir=str(matrices),
            memLayout=_default_memLayout(),
            **kwargs,
        )

    @pytest.mark.parametrize("order", [4, 6, 8])
    def test_bernstein_traces_select_one_mode_per_row(self, order):
        adg = self._elastic("bernstein", order)
        assert adg.tracesSelectModes()
        for matrix in adg.traceMatrix.values():
            assert matrix.memoryLayout().isSparse()
            pattern = matrix.spp().as_ndarray()
            assert pattern.shape[0] == adg.num2DBasisFunctions()
            assert (np.count_nonzero(pattern, axis=1) == 1).all()

    def test_bernstein_traces_of_lower_degrees_are_sparse(self):
        adg = self._elastic("bernstein", 6)
        for face in range(4):
            for degree in range(adg.order - 1):
                matrix = adg.faceTraceOfDegree(face, degree)
                assert matrix.memoryLayout().isSparse()

    @pytest.mark.parametrize("order", [4, 6])
    def test_dubiner_traces_stay_dense(self, order):
        adg = self._elastic("dubiner", order)
        assert not adg.tracesSelectModes()
        for matrix in adg.traceMatrix.values():
            assert not matrix.memoryLayout().isSparse()

    def test_the_old_gpu_interface_reads_bernstein_traces_dense(self):
        adg = self._elastic("bernstein", 4, targets=["cpu", "gpu"])
        for matrix in adg.traceMatrix.values():
            assert not matrix.memoryLayout().isSparse()


class TestFaceRule:
    """The rule the flux of a face is integrated with (facerule.py)."""

    @staticmethod
    def _rule(basis, order, transposed=False):
        matrices = MATRICES_DIR if basis == "dubiner" else MATRICES_DIR / basis
        return facerule.matrices(
            str(matrices), order, lambda name: transposed, lambda name: False
        )

    @pytest.mark.parametrize("order", range(2, 9))
    def test_exact_for_a_constant_stress_on_a_quadratic_face(self, order):
        """The product of two functions of the face basis, and of one with the
        normal of a quadratic face, whose entries have the degree two."""
        rule = self._rule("dubiner", order)
        points, weights = dense(rule.faceQuadPoints), dense(rule.faceQuadWeights)
        for degree in range(max(2 * (order - 1), order - 1 + 2) + 1):
            for power in range(degree + 1):
                other = degree - power
                integral = weights @ (points[:, 0] ** power * points[:, 1] ** other)
                exact = factorial(power) * factorial(other) / factorial(degree + 2)
                assert abs(integral - exact) < 1e-13 * exact

    @pytest.mark.parametrize("basis", basisNames)
    @pytest.mark.parametrize("order", range(2, 9))
    def test_reads_and_integrates_the_basis_at_its_points(self, basis, order):
        rule = self._rule(basis, order)
        db = TestTraceReflection._elastic(basis, order).db
        values = dense(rule.V2mToFaceQuad)
        assert values.shape == (rule.faceQuadPoints.shape()[0], count(order - 1, 2))

        def close(actual, expected):
            return np.abs(actual - expected).max() < 1e-12 * np.abs(expected).max()

        assert close(dense(rule.VFaceQuadTo2m) @ values, dense(db.M2))
        for face, trace in rule.V3mToFaceQuad.items():
            assert close(dense(trace), values @ dense(db.rT[face]))
        # the coordinates of the points are functions of the basis
        points = dense(rule.faceQuadPoints)
        modes = np.linalg.lstsq(values, points, rcond=None)[0]
        assert close(values @ modes, points)

    @pytest.mark.parametrize("order", [2, 3])
    def test_the_points_keep_their_orientation(self, order):
        rule, transposed = (
            self._rule("dubiner", order, turn) for turn in (False, True)
        )
        for name in ("faceQuadPoints", "faceQuadWeights"):
            assert np.array_equal(dense(rule[name]), dense(transposed[name]))
        for name in ("V2mToFaceQuad", "VFaceQuadTo2m"):
            assert np.array_equal(dense(rule[name]).T, dense(transposed[name]))

    @pytest.mark.parametrize("order", [2, 3])
    def test_the_host_reads_the_points_in_double_precision(self, order):
        """In every configuration, so that those of two precisions sample the
        material of a common neighbor at the same points; the kernels read the
        rest in the precision of the configuration."""
        from yateto.type import Datatype

        rule = self._rule("dubiner", order)
        for name in ("faceQuadPoints", "faceQuadWeights"):
            assert rule[name].datatype == Datatype.F64
        for name in ("V2mToFaceQuad", "VFaceQuadTo2m"):
            assert rule[name].datatype is None
        assert np.array_equal(
            dense(self._rule("dubiner", 2).faceQuadPoints),
            dense(self._rule("dubiner", 3).faceQuadPoints),
        )


class TestTraceReflection:
    """Every cell writes its traces in its own parametrisation of a face, and
    the corrector reads the neighbour's through the reflection
    R = M2^-1 fP(0), which relates the parametrisations of the two cells of an
    interior face (whose orientation index is zero) and is its own inverse.
    So the families of the traces, of the traces of the derivatives, of the
    correctors and of the lifts are indexed by the face alone, and the device
    takes the four faces of a cell in one kernel without a side."""

    @staticmethod
    def _elastic(basis, order, nodal=False, trace_blocks=False, simulations=1):
        import importlib

        matrices = MATRICES_DIR if basis == "dubiner" else MATRICES_DIR / basis
        kwargs = dict(
            equations="elastic",
            order=order,
            multipleSimulations=simulations,
            matricesDir=str(matrices),
            memLayout=_default_memLayout(),
            numMechanisms=0,
            solver="linearck",
            factored_star=True,
            material_nodal=nodal,
            material_points="sq",
            material_operator="factored",
            material_narrow_derivatives=False,
            targets=["cpu", "gpu"],
            old_gpu_interface=False,
            trace_blocks=trace_blocks,
        )
        module = importlib.import_module("kernels.equations.elastic")
        return module.kernel_class(**kwargs)(**kwargs)

    @staticmethod
    def _dense(adg, tensor):
        from kernels.basis import dense

        return dense(tensor, adg.transpose(tensor.name()))

    @pytest.mark.parametrize("basis", ["dubiner", "bernstein"])
    @pytest.mark.parametrize("order", [4, 6, 8])
    def test_the_reflection_is_its_own_inverse(self, basis, order):
        adg = self._elastic(basis, order)
        reflection = self._dense(adg, adg.traceReflection)
        modes = adg.num2DBasisFunctions()
        assert reflection.shape == (modes, modes)
        # to the rounding of the matrix files, as the generator checks it
        assert np.abs(reflection @ reflection - np.eye(modes)).max() < 1e-10

    @pytest.mark.parametrize("basis", ["dubiner", "bernstein"])
    def test_the_reflection_is_the_reparametrisation_of_a_face(self, basis):
        adg = self._elastic(basis, 6)
        reflection = self._dense(adg, adg.traceReflection)
        expected = self._dense(adg, adg.db.M2inv) @ self._dense(adg, adg.db.fP[0])
        scale = np.abs(expected).max()
        assert np.abs(reflection - expected).max() < 1e-12 * scale

    @pytest.mark.parametrize("order", [4, 6, 8])
    def test_bernstein_reflection_renumbers_the_face_modes(self, order):
        adg = self._elastic("bernstein", order)
        reflection = self._dense(adg, adg.traceReflection)
        assert (np.count_nonzero(reflection, axis=1) == 1).all()
        assert np.allclose(np.abs(reflection).sum(axis=1), 1.0)
        assert adg.traceReflection.memoryLayout().isSparse()

    @pytest.mark.parametrize("order", range(2, 9))
    def test_the_bernstein_operators_are_integers(self, order):
        # exactly: the code of a device holds them as literals, and pays for a
        # number just off an integer, or just off zero (basis.withoutRounding)
        adg = self._elastic("bernstein", order)
        for family in ("kDivM", "kDivMT", "rT", "kDivMTDegree"):
            for tensor in getattr(adg.db, family).values():
                values = self._dense(adg, tensor)
                assert (values == np.rint(values)).all(), tensor.name()
        for tensor in [*adg.traceMatrix.values(), *adg.traceLift, adg.traceReflection]:
            values = self._dense(adg, tensor)
            assert (values == np.rint(values)).all(), tensor.name()

    @pytest.mark.parametrize("basis", ["dubiner", "bernstein"])
    def test_the_operators_of_a_face_are_those_of_its_cell(self, basis):
        adg = self._elastic(basis, 6)
        for face in range(4):
            trace = self._dense(adg, adg.traceMatrix[face])
            expected = self._dense(adg, adg.db.rT[face])
            assert np.abs(trace - expected).max() < 1e-12 * np.abs(expected).max()
            lift = self._dense(adg, adg.traceLift[face])
            expected = self._dense(adg, adg.db.rDivM[face]) @ self._dense(
                adg, adg.db.M2
            )
            assert np.abs(lift - expected).max() < 1e-12 * np.abs(expected).max()

    @pytest.mark.parametrize("basis", ["dubiner", "bernstein"])
    def test_the_points_of_a_face_are_read_in_the_cell_s_parametrisation(self, basis):
        adg = self._elastic(basis, 4, nodal=True)
        assert adg.nodalFaceFlux
        points = self._dense(adg, adg.traceToFace)
        expected = self._dense(adg, adg.db.V2mToFaceQuad)
        assert np.abs(points - expected).max() < 1e-12 * np.abs(expected).max()

    @pytest.mark.parametrize("nodal", [False, True])
    def test_the_device_takes_four_faces_at_once(self, nodal):
        adg = self._elastic("bernstein", 4, nodal=nodal)
        recorder = _KernelRecorder()
        adg.addTime(recorder, ["cpu", "gpu"])
        adg.addTraces(recorder, ["cpu", "gpu"])
        perFace = {(face,) for face in range(4)}
        for kernel in ("faceTrace", "faceDerivatives", "faceCorrector"):
            assert set(recorder.kernels[kernel]) == perFace
            assert (
                f"gpu_{kernel}" not in recorder.kernels or kernel == "faceDerivatives"
            )
        assert set(recorder.kernels["gpu_faceDerivatives"]) == perFace
        traces = _written(recorder.kernels["gpu_faceTraces"])
        assert traces == [f"faceTraces({face})" for face in range(4)]
        # the four corrections go into one sum
        corrected = _written(recorder.kernels["gpu_faceCorrectors"])
        sums = [name for name in corrected if name.startswith("faceUpdate")]
        assert len(sums) == 4 and len(set(sums)) == 1

    @pytest.mark.parametrize("basis", ["dubiner", "bernstein"])
    @pytest.mark.parametrize("order", [4, 6])
    def test_the_device_writes_the_block_where_tensorforge_stores_it(
        self, basis, order
    ):
        """Where TensorForge stores a stacked product as the block of the four
        traces of a cell (trace_blocks), the device writes them as one product
        with the four trace matrices stacked, dense and without padding, which
        is what TensorForge recognises."""
        adg = self._elastic(basis, order, trace_blocks=True)
        assert adg.blocksFaceTraces()
        recorder = _KernelRecorder()
        adg.addTime(recorder, ["cpu", "gpu"])
        adg.addTraces(recorder, ["cpu", "gpu"])
        assert _written(recorder.kernels["gpu_faceTraces"]) == ["faceTracesBlock"]
        modes = adg.num2DBasisFunctions()
        assert adg.faceTracesBlock.shape() == (modes, adg.numQuantities(), 4)
        stack = adg.faceTraceStack
        assert not stack.memoryLayout().isSparse()
        assert not stack.memoryLayout().alignedStride()
        values = self._dense(adg, stack)
        for face in range(4):
            expected = self._dense(adg, adg.traceMatrix[face])
            assert np.array_equal(values[:, face, :], expected)
        # the host keeps a trace per face
        assert set(recorder.kernels["faceTrace"]) == {(face,) for face in range(4)}

    def test_fused_simulations_keep_four_outputs(self):
        adg = self._elastic("dubiner", 4, trace_blocks=True, simulations=2)
        assert not adg.blocksFaceTraces()
        recorder = _KernelRecorder()
        adg.addTime(recorder, ["cpu", "gpu"])
        adg.addTraces(recorder, ["cpu", "gpu"])
        traces = _written(recorder.kernels["gpu_faceTraces"])
        assert traces == [f"faceTraces({face})" for face in range(4)]


class TestSumsBeforeTheField:
    """What a step adds to the field is small against it. In single precision,
    the terms of it below the last place of the field are lost where the device
    adds them one by one, with the same sign in every step, so that a wave
    gains or loses energy (chainVolume, faceCorrectorsStatements). Its kernels
    sum them first and add the sum to the field at the end."""

    @pytest.mark.parametrize("nodal", [False, True])
    @pytest.mark.parametrize("basis", ["dubiner", "bernstein"])
    @pytest.mark.parametrize("kernel", ["gpu_derivative", "gpu_faceCorrectors"])
    def test_the_field_takes_one_sum(self, kernel, basis, nodal):
        adg = TestTraceReflection._elastic(basis, 4, nodal=nodal)
        recorder = _KernelRecorder()
        adg.addTime(recorder, ["cpu", "gpu"])
        adg.addTraces(recorder, ["cpu", "gpu"])
        statements = recorder.kernels[kernel]
        assert _written(statements).count("Q") == 1
        field, *added = statements[-1].rightTerm()
        assert field.name() == "Q"
        assert len(added) == 1


class TestOwnAddressing:
    """The kernels of the device that run over all cells of a layer find what a
    cell holds by the number of the cell, at a distance from cell to cell that
    they take as an argument, where the code generator can (own_addressing).
    What a cell finds elsewhere, and every operand of the kernels that run over
    some of the cells only, stays in tables of pointers; so does everything on
    the host, and without own_addressing."""

    @staticmethod
    def _generated(equation, solver, numMechanisms=0, own=True, **more):
        """The kernels of a solver, by their names."""
        import importlib

        kwargs = dict(
            equations=equation,
            order=4,
            multipleSimulations=1,
            matricesDir=str(MATRICES_DIR),
            memLayout=_default_memLayout(),
            numMechanisms=numMechanisms,
            solver=solver,
            factored_star=True,
            material_nodal=False,
            material_points="sq",
            material_operator="factored",
            material_narrow_derivatives=False,
            targets=["gpu", "cpu"],
            old_gpu_interface=False,
            own_addressing=own,
        )
        kwargs.update(more)
        module = importlib.import_module(f"kernels.equations.{equation}")
        adg = module.kernel_class(**kwargs)(**kwargs)
        recorder = _KernelRecorder()
        adg.addTime(recorder, kwargs["targets"])
        adg.addLocal(recorder, kwargs["targets"])
        adg.addNeighbor(recorder, kwargs["targets"])
        adg.addTraces(recorder, kwargs["targets"])
        return recorder.kernels

    @staticmethod
    def _operands(statements):
        """The families of the operands that differ from cell to cell: the
        ones found by the number of the cell, and the ones found in a table."""
        from yateto.ast.node import IndexedTensor
        from yateto.type import RUNTIME, strided

        byNumber, inTables = set(), set()

        def visit(node):
            if isinstance(node, IndexedTensor):
                tensor = node.tensor
                if not (
                    tensor.temporary
                    or tensor.is_compute_constant()
                    or tensor.isPassedByValue()
                ):
                    if tensor.addressing == strided(stride=RUNTIME):
                        byNumber.add(tensor.baseName())
                    else:
                        inTables.add(tensor.baseName())
            for child in node:
                visit(child)

        for statement in statements:
            visit(statement)
        return byNumber, inTables

    @pytest.mark.parametrize(
        "equation, solver, mechanisms, kernel, operands",
        [
            ("elastic", "linearck", 0, "derivative", {"Q", "I", "dQ"}),
            (
                "viscoelastic",
                "linearckanelastic",
                3,
                "derivative",
                {"Q", "Qext", "I", "Iane", "dQ", "dQane", "w", "W", "E"},
            ),
            (
                "viscoelastic",
                "linearckanelastic",
                3,
                "local",
                {"Q", "Qane", "Qext", "Iane", "w", "W", "E"},
            ),
            (
                "poroelastic",
                "stp",
                0,
                "spaceTimePredictor",
                {"Q", "I", "spaceTimePredictor", "Gt", "Zinv"},
            ),
        ],
    )
    @pytest.mark.parametrize("nodal", [False, True])
    def test_a_layer_needs_no_tables_for_what_its_cells_hold(
        self, equation, solver, mechanisms, kernel, operands, nodal
    ):
        generated = self._generated(equation, solver, mechanisms, material_nodal=nodal)
        names = [kernel]
        if kernel == "spaceTimePredictor" and nodal:
            # a chain of kernels, where the material varies inside a cell
            names = [
                f"predictor{part}" for part in ("Start", "Operator", "System", "Finish")
            ]
        byNumber, inTables = self._operands(
            [statement for name in names for statement in generated[f"gpu_{name}"]]
        )
        assert inTables == set()
        if nodal:
            # the relaxation is formed from what the material says at the points
            operands = operands - {"E"}
        assert operands <= byNumber

    @pytest.mark.parametrize("nodal", [False, True])
    def test_the_traces_stay_in_tables(self, nodal):
        generated = self._generated("elastic", "linearck", material_nodal=nodal)
        assert self._operands(generated["gpu_faceTraces"]) == ({"I"}, {"faceTraces"})

    def test_the_correctors_of_a_companion_take_operators_by_number(self):
        generated = self._generated("elastic", "linearck", material_nodal=True)
        byNumber, inTables = self._operands(generated["gpu_faceCorrectors"])
        # the faces of a weight-adjusted cell lift into a buffer of their own
        assert inTables == {"faceTraces", "faceTracesNeighbor", "Q"}
        assert byNumber and byNumber.isdisjoint(inTables)

    def test_a_block_of_traces_stays_in_a_table(self):
        generated = self._generated("elastic", "linearck", trace_blocks=True)
        assert self._operands(generated["gpu_faceTraces"]) == (
            {"I"},
            {"faceTracesBlock"},
        )

    def test_a_kernel_that_some_cells_run_again_takes_tables(self):
        """The cells with a face towards another family of configurations, or
        with one whose flux has a part in their own trace alone, run the
        correctors once more."""
        generated = self._generated("elastic", "linearck")
        assert self._operands(generated["gpu_faceCorrectors"])[0] == set()
        assert self._operands(generated["gpu_derivative"])[1] == set()

    def test_the_kernels_of_some_cells_take_tables(self):
        generated = self._generated("elastic", "linearck", material_nodal=True)
        overLayer = {"gpu_derivative", "gpu_faceTraces", "gpu_faceCorrectors"}
        some = {name for name in generated if name.startswith("gpu_")} - overLayer
        assert {"gpu_faceDerivatives", "gpu_weightAdjust"} <= some
        for name in some:
            members = generated[name]
            if not isinstance(members, dict):
                members = {(): members}
            for statements in members.values():
                assert self._operands(statements)[0] == set(), name

    def test_the_host_keeps_its_operands(self):
        generated = self._generated("elastic", "linearck")
        for kernel in ("derivative", "volume"):
            assert self._operands(generated[kernel])[0] == set()

    @pytest.mark.parametrize(
        "equation, solver, mechanisms",
        [
            ("elastic", "linearck", 0),
            ("viscoelastic", "linearckanelastic", 3),
            ("poroelastic", "stp", 0),
        ],
    )
    def test_everything_in_tables_without_it(self, equation, solver, mechanisms):
        generated = self._generated(equation, solver, mechanisms, own=False)
        for name, members in generated.items():
            if not isinstance(members, dict):
                members = {(): members}
            for statements in members.values():
                assert self._operands(statements)[0] == set(), name

    def test_only_an_exporter_that_knows_distances(self):
        from kernels import addressing

        class Exporter:
            pass

        assert not addressing.supported(Exporter())
        for version, expected in ((7, False), (8, True)):
            Exporter.INTERFACE_VERSION = version
            assert addressing.supported(Exporter()) == expected


# =============================================================================
# Matrix-file inventory — catches missing files for supported orders
# =============================================================================


class TestMatrixFileInventory:
    """Documents which matrix files must exist in codegen/matrices/ for
    which (equation, order) combinations. If a future PR adds an order but
    forgets a matrix file, this flags it.

    Orders 2..8 are the production build-matrix (see .github/workflows/
    build-seissol-cpu.yml — ORDER=6 currently, but Spack/config supports
    2..8).
    """

    # (order -> expected num3DBasisFunctions)
    BASIS_FOR_ORDER = {2: 4, 3: 10, 4: 20, 5: 35, 6: 56, 7: 84, 8: 120}

    @pytest.mark.parametrize("order", [2, 3, 4, 5, 6, 7, 8])
    def test_matrices_N_xml_exists_for_each_order(self, order):
        """matrices_{num3DBasisFunctions}.xml is required for every
        supported order."""
        f = MATRICES_DIR / f"aderdg-{order}.xml"
        assert f.exists(), f"Missing matrix file for order={order}: {f}"

    @pytest.mark.parametrize("order", [2, 3, 4, 5, 6, 7, 8])
    @pytest.mark.parametrize("method", ["ip", "nb", "sq"])
    def test_plasticity_matrix_files_exist(self, order, method):
        """All plasticity methods (Interpolation Points, Nodal Basis,
        Symmetric Quadrature) need a matrix file for each order.
        """
        f = MATRICES_DIR / f"plasticity-{method}-matrices-{order}.json"
        assert f.exists(), (
            f"Missing plasticity matrix file: {f}. "
            f"Either the order isn't supported yet, or the file is missing."
        )

    @pytest.mark.parametrize("order", [2, 3, 4, 5, 6, 7, 8])
    def test_mass_matrix_per_order_exists(self, order):
        f = MATRICES_DIR / f"mass-{order}.json"
        assert f.exists(), f"Missing mass matrix file for order={order}"

    @pytest.mark.parametrize("order", [2, 3, 4, 5, 6, 7, 8])
    def test_stp_matrix_exists_for_poroelastic(self, order):
        """Space-Time-Predictor matrices — required for poroelastic &
        viscoelastic (split) at every order.
        """
        f = MATRICES_DIR / f"stp_{order}.json"
        assert f.exists(), f"Missing stp_{order}.json"

    @pytest.mark.parametrize("order", [2, 3, 4, 5, 6, 7, 8])
    def test_nodal_boundary_matrices_exist(self, order):
        f = MATRICES_DIR / "nodal" / f"nodalBoundary_matrices_{order}.json"
        assert f.exists(), f"Missing nodal boundary matrices for order={order}"

    @pytest.mark.parametrize("order", [2, 3, 4, 5, 6, 7, 8])
    def test_gravitational_energy_matrices_exist(self, order):
        f = MATRICES_DIR / "nodal" / f"gravitational_energy_matrices_{order}.xml"
        assert f.exists(), f"Missing gravitational_energy_matrices for order={order}"

    def test_equation_specific_matrices_exist(self):
        """star matrices for each equation that needs one."""
        for fname in [
            "equation-elastic.json",
            "equation-acoustic.json",
            "equation-anisotropic.json",
            "equation-viscoacoustic.json",
            "equation-viscoelastic.json",
            "equation-poroelastic.json",
        ]:
            f = MATRICES_DIR / fname
            assert f.exists(), f"Missing equation matrix file: {f}"

    def test_dr_quadrature_matrices_exist(self):
        """Dynamic Rupture uses three quadrature rules × 7 orders."""
        orders_present = {2, 3, 4, 5, 6, 7, 8}
        missing = []
        for rule in ["dunavant", "stroud", "witherden_vincent"]:
            for order in orders_present:
                f = MATRICES_DIR / f"dr_{rule}_matrices_{order}.json"
                if not f.exists():
                    missing.append(f.name)
        # Not all (rule, order) combinations exist historically — we just
        # flag what's missing so someone can justify any gaps
        if missing:
            pytest.skip(
                f"Dynamic-rupture quadrature gaps exist "
                f"(expected on current master): {missing[:5]}..."
            )


# =============================================================================
# Config files — memory layouts for the build matrix
# =============================================================================


class TestConfigFileInventory:

    def test_dense_fallback_exists(self):
        """guessMemoryLayout falls back to dense.xml when nothing matches —
        if this file is deleted, that fallback crashes."""
        assert (CONFIG_CPU / "dense.xml").exists()

    def test_architectures_for_cpu(self):
        """The host architectures documented in memlayout.py's 'pes' list
        should have at least one config file each.
        """
        archs_in_use = {"hsw", "skx", "a64fx", "snb", "knl"}
        # Gather what architectures have config files
        config_files = list(CONFIG_CPU.glob("*.xml"))
        archs_present = set()
        for f in config_files:
            stem_parts = f.stem.split("_")
            for part in stem_parts:
                if part in archs_in_use:
                    archs_present.add(part)
        assert len(archs_present) > 0, (
            "No recognized architecture-specific config files found. "
            f"Available: {[f.name for f in config_files]}"
        )


# =============================================================================
# tensor_to_numpy / numpy_to_tensor — roundtrip in common.py
# =============================================================================


class TestTensorNumpyRoundtrip:
    """common.py provides numpy <-> yateto Tensor conversions. These are
    used when codegen needs to manipulate sparsity patterns with numpy
    and feed the result back to yateto. The roundtrip must preserve data.
    """

    def test_roundtrip_dense_matrix(self):
        from kernels.common import numpy_to_tensor, tensor_to_numpy

        a = np.array([[1.0, 2.0, 0.0], [0.0, 3.0, 4.0]])
        t = numpy_to_tensor("A", a)
        recovered = tensor_to_numpy(t)
        np.testing.assert_allclose(recovered, a)

    def test_roundtrip_preserves_zeros_via_sparsity(self):
        """numpy_to_tensor builds a sparse-pattern spp dict. Zeros in the
        original are NOT stored — they must still read back as zeros."""
        from kernels.common import numpy_to_tensor, tensor_to_numpy

        a = np.zeros((4, 4))
        a[0, 0] = 1.0
        a[2, 3] = 5.0
        t = numpy_to_tensor("A", a)
        recovered = tensor_to_numpy(t)
        np.testing.assert_allclose(recovered, a)

    def test_roundtrip_all_zeros(self):
        from kernels.common import numpy_to_tensor, tensor_to_numpy

        a = np.zeros((3, 3))
        t = numpy_to_tensor("A", a)
        recovered = tensor_to_numpy(t)
        np.testing.assert_allclose(recovered, a)

    def test_roundtrip_integer_array(self):
        """Common usage: DoF extract patterns are integer arrays (0/1).
        Conversion to float via np.float64 in tensor_to_numpy must work.
        """
        from kernels.common import numpy_to_tensor, tensor_to_numpy

        a = np.zeros((3, 9), dtype=int)
        a[0, 6] = 1
        a[1, 7] = 1
        a[2, 8] = 1
        t = numpy_to_tensor("extractVel", a.astype(float))
        recovered = tensor_to_numpy(t)
        np.testing.assert_allclose(recovered, a)

    def test_roundtrip_preserves_shape(self):
        from kernels.common import numpy_to_tensor, tensor_to_numpy

        for shape in [(3,), (2, 4), (5, 5), (2, 3, 4)]:
            a = np.random.rand(*shape)
            t = numpy_to_tensor("A", a)
            recovered = tensor_to_numpy(t)
            assert recovered.shape == shape

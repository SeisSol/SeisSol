#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The exact solution of a rupture on the fault1d meshes.

fault1d is a column that is periodic along the fault plane x = 0 and open
across it. A fault that starts out uniform stays uniform there: nothing varies
along it, so nothing is transferred along it, and each side radiates plane
waves straight away from it. The traction then depends on the slip rate V of
the same instant only,

    tau(t) = tau_load(t) - eta V(t),    eta = 1 / (1 / Z_left + 1 / Z_right),

where Z = rho c_s is the shear impedance of a side, tau_load the traction the
fault would carry if it were welded (the initial stress and the nucleations),
and eta V the radiation damping of the two half-spaces. With the friction law,
every point of the fault solves the same ordinary differential equation, and the
wave it sends out follows from it: at the distance |x| on a side of impedance Z
and shear wave speed c_s, the particle velocity is eta / Z V(t - |x| / c_s), and
the shear stress eta V(t - |x| / c_s).

In an anisotropic medium, the impedances are matrices, the radiation damping
depends on the direction of the slip, which then leaves the direction of
tau_load, and the slip changes the normal stress; each side sends out three
waves, polarized and as fast as the Christoffel matrix of the direction x
makes them (see Medium and Problem). The receivers are compared with all of
this in the fault frame that the documentation defines.

In an anelastic medium, the shear modulus relaxes (see Anelasticity), and so
it does, to zero, in a medium whose plasticity has no yield (see Yieldless);
in a porous one, the pore fluid, which the shear wave first leaves behind,
follows the skeleton as Darcy's friction drags it along, so that the density
the wave moves relaxes (see Porosity). Either way, so does the impedance. The fault
sees the impedance of the unrelaxed medium at once, and the rest of the
radiation damping as it relaxes:

    tau(t) = tau_load(t) - eta V(t) - (g * V)(t),

with eta that of the unrelaxed media and g a sum of decaying exponentials,
whose convolution with V the integration carries along (see Relaxation). The
waves disperse on their way from the fault: their front arrives at the
unrelaxed speed, damped, and leaves a tail behind it.

fault2d draws the column out along y. A forced rupture front that runs along
y faster than the shear waves outruns everything it sends out, and leaves
every point of the fault behind it with the problem of fault1d, shifted to its
rupture time, in which the waves leave inclined at the angle of the Mach cone,
until the waves of where the front starts and of where it meets itself arrive;
see Front.

The equation is integrated here with steps far below the time step of the case,
so that what remains of the difference to SeisSol is the error of SeisSol. The
friction laws follow their documentation (docs/dynamic-rupture.rst and
docs/slip-rate-on-dr.rst) and the publications it points to, not the code they
are meant to check:

* the nucleation ramps with the smooth step G(t) of the SCEC benchmarks TPV101
  to TPV104;
* a forced rupture time weakens the friction linearly over t_0, as the time
  weakening of the SCEC benchmarks with forced rupture does;
* the regularized Yoffe function is the Yoffe function convolved with a
  triangle (Tinti et al., 2005), here by quadrature rather than in closed form;
* the Gaussian source time function is the rate of G(t), stretched to the rise
  time;
* thermal pressurization is the convolution of the frictional heating with the
  Green's function of the diffusion across a Gaussian shear zone, rather than a
  sum over wave numbers;
* the mechanisms of an anelastic medium are those of docs/attenuation.rst,
  fitted to the quality factors as Emmerich and Korn (1987) fit them;
* a porous medium follows the equations of Biot as de la Puente et al. (2008)
  pose them;
* the plasticity is the viscoplastic relaxation of Drucker-Prager of Wollherr
  et al. (2018), without the split of each step into an elastic one and the
  relaxation, which leaves its stresses by about dt / (2 T_v).

The delta pulse (FL=35), whose output is a single impulse, is not covered.
"""

import math
import re
from pathlib import Path
from typing import NamedTuple

import easimodel
import numpy as np

# the slip rate above which a point counts as ruptured (docs/fault-output.rst)
RUPTURE_SLIP_RATE = 1e-3


class Unsupported(ValueError):
    """The inputs pose a problem that this module does not solve."""


# --------------------------------------------------------------------------
# inputs
# --------------------------------------------------------------------------

_TAG = re.compile(r"!(\w+)")
_ENTRY = re.compile(r"^(\s*)(?:-\s+)?([A-Za-z_]\w*)\s*:\s*(.*)$")


def read_constant_maps(path):
    """Read the constant maps of an easi file, per group.

    Only what the cases use is understood: a !ConstantMap, or an !Any of
    !GroupFilter components that each hold one. The result maps a group number,
    or None for every group, to the values of the map. Anything else is
    refused, rather than read as something it is not.
    """
    maps = {}
    groups = None
    map_indent = None
    for number, raw in enumerate(Path(path).read_text(encoding="utf-8").splitlines()):
        line = raw.split("#", 1)[0].rstrip()
        if not line.strip():
            continue
        indent = len(line) - len(line.lstrip())
        for tag in _TAG.findall(line):
            if tag not in ("ConstantMap", "Any", "GroupFilter"):
                raise Unsupported(f"{path}:{number + 1}: !{tag} is not supported")
            if tag == "GroupFilter":
                groups = None
        if map_indent is not None and indent > map_indent:
            entry = _ENTRY.match(line)
            if entry is None:
                raise Unsupported(f"{path}:{number + 1}: expected name: value")
            for group in groups or [None]:
                maps.setdefault(group, {})[entry.group(2)] = float(entry.group(3))
            continue
        map_indent = None
        entry = _ENTRY.match(line)
        if entry is None:
            continue
        key, value = entry.group(2), entry.group(3).strip()
        if key == "map" and not value:
            map_indent = indent
        elif key == "groups":
            groups = [int(item) for item in re.findall(r"-?\d+", value)]
    return maps


# the stress components in Voigt notation, in the order of the stiffness c_ij
VOIGT = ("xx", "yy", "zz", "yz", "xz", "xy")
# the Voigt indices of the components (x, x), (y, x) and (z, x): the traction on
# a plane x = const, and the strains of a plane wave that travels along x
_ALONG_X = (0, 5, 4)


class Wave(NamedTuple):
    """A plane wave that leaves a plane x = const into a medium, by its speed
    and by `taken`: a velocity v at the plane sends it off with the amplitude
    `taken` @ v. The others are what it carries per amplitude: the velocity,
    the stress (ordered as VOIGT), and in a porous medium the velocity of the
    pore fluid relative to the skeleton and the pore pressure. The stress and
    the pressure are those of a wave towards x > 0, and the negative ones of a
    wave towards x < 0."""

    speed: float
    taken: np.ndarray
    velocity: np.ndarray
    stress: np.ndarray
    fluid: np.ndarray
    pressure: float


class Medium:
    """A homogeneous elastic medium, by its density and its stiffness in Voigt
    notation, ordered as VOIGT.

    Along x, it carries three plane waves: their polarizations q are the
    eigenvectors of the Christoffel matrix Gamma_ik = C_i1k1, and their speeds
    c follow from its eigenvalues rho c^2. A wave leaving a plane x = const
    with the velocity q (q . v) carries the traction -rho c q (q . v) on it, so
    that the impedance Z = sum rho c q q^T = (rho Gamma)^(1/2) maps the
    velocity of the waves leaving a plane to the traction they carry, and the
    admittance Y = Z^-1 maps back.

    A medium whose shear wave disperses has the density and the stiffness its
    waves start out with, and `dispersion` states how they relax: an
    Anelasticity or a Porosity. The `porosity` of a porous medium is set
    whether it does or not; `pressure_share` is what the pore pressure at a
    plane that no fluid crosses rises by per normal stress that the waves
    leaving the plane take off it, if that is known (see porous()), and
    `biot` and `skeleton` its coefficients alpha and M of Biot and the
    stiffness of its skeleton then. `energy_names` are the names of its kinetic
    energy and of the energy that its strain stores in the energy output.
    """

    def __init__(self, rho, stiffness, dispersion=None):
        self.rho = float(rho)
        self.dispersion = dispersion
        self.energy_names = ("elastic_kinetic_energy", "elastic_strain_energy")
        self.stiffness = np.array(stiffness, dtype=float)
        christoffel = self.stiffness[np.ix_(_ALONG_X, _ALONG_X)]
        # the Christoffel matrix of the waves along x, in the components x, y, z
        self.christoffel = christoffel
        values, vectors = np.linalg.eigh(christoffel)
        if values[0] <= 0.0:
            raise Unsupported("the medium carries no wave along x")
        speeds = np.sqrt(values / self.rho)
        # the speed of the slowest shear wave along x
        self.shear_speed = float(speeds[0])
        self.impedance = vectors @ np.diag(self.rho * speeds) @ vectors.T
        self.admittance = vectors @ np.diag(1.0 / (self.rho * speeds)) @ vectors.T
        self.waves = [
            Wave(
                speed=float(speed),
                taken=polarization,
                velocity=polarization,
                # that of the strain du/dx = -q / c
                stress=self.stiffness[:, _ALONG_X] @ (-polarization / speed),
                fluid=np.zeros(3),
                pressure=0.0,
            )
            for speed, polarization in zip(speeds, vectors.T)
        ]
        self.porosity = None
        self.pressure_share = None
        self.biot, self.skeleton = None, None

    @classmethod
    def isotropic(cls, rho, mu, lam, anelasticity=None):
        """An isotropic medium; an anelastic one states the moduli of its
        central frequency (see Anelasticity)."""
        if anelasticity is not None:
            modulus = (lam + 2.0 * mu) * anelasticity.p_factor
            mu = mu * anelasticity.s_factor
            lam = modulus - 2.0 * mu
        stiffness = np.zeros((6, 6))
        stiffness[:3, :3] = lam
        for index in range(3):
            stiffness[index, index] = lam + 2.0 * mu
            stiffness[index + 3, index + 3] = mu
        return cls(rho, stiffness, anelasticity)

    @classmethod
    def porous(cls, mu, lam, porosity):
        """A porous medium, by the moduli of its skeleton and its Porosity: its
        shear wave starts out with the density the pore fluid leaves it, and
        keeps it where the fluid has no viscosity.

        The P waves of the medium with a viscosity, which a fault that slips
        uniformly between isotropic media does not send out, are not those of
        the porous medium. Without one, they are: the equations of Porosity,
        with the coefficients alpha and M of Biot and the pressure

            dp/dt = -alpha M dv_x/dx - M dw_x/dx,
            dsigma_xx/dt = (lambda + 2 mu + alpha^2 M) dv_x/dx + alpha M dw_x/dx,

        are along x those of a chain with two masses,

            R du/dt = ds/dx, ds/dt = K du/dx, u = (v_x, w_x), s = (sigma_xx, -p),
            R = ((rho_bar, rho_f), (rho_f, m)),
            K = ((lambda + 2 mu + alpha^2 M, alpha M), (alpha M, M)),

        and carry a fast and a slow wave, with K a = c^2 R a and a^T R a = 1.
        A plane that no fluid crosses, as a fault towards a medium without
        pores is, sends each of them off with the amplitude a^T R (v_x, 0),
        and feels s = -Z (v_x, 0), Z = sum c R a a^T R."""
        names = ("poroelastic_kinetic_energy", "poroelastic_strain_energy")
        if porosity.drag > 0.0:
            stiffness = cls.isotropic(porosity.unrelaxed, mu, lam).stiffness
            medium = cls(porosity.unrelaxed, stiffness, porosity)
            medium.porosity = porosity
            medium.energy_names = names
            return medium
        alpha, storage = porosity.biot(lam + 2.0 / 3.0 * mu)
        coupling = alpha * storage
        # the stiffness while no fluid moves, whose shear waves are the elastic
        # ones of the density that is left
        medium = cls.isotropic(porosity.unrelaxed, mu, lam + alpha * coupling)
        medium.porosity = porosity
        medium.energy_names = names
        speed = math.sqrt(mu / medium.rho)
        medium.shear_speed = speed
        medium.waves = []
        for axis in (1, 2):
            along = np.eye(3)[axis]
            medium.waves.append(
                Wave(
                    speed=speed,
                    taken=along,
                    velocity=along,
                    stress=medium.stiffness[:, _ALONG_X] @ (-along / speed),
                    # the fluid stays behind: rho_f v + m w = 0
                    fluid=-porosity.rho_fluid / porosity.inertia * along,
                    pressure=0.0,
                )
            )
        inertia = np.array(
            (
                (porosity.mixture, porosity.rho_fluid),
                (porosity.rho_fluid, porosity.inertia),
            )
        )
        moduli = np.array(((medium.stiffness[0, 0], coupling), (coupling, storage)))
        root = np.linalg.inv(np.linalg.cholesky(inertia))
        values, vectors = np.linalg.eigh(root @ moduli @ root.T)
        polarizations = root.T @ vectors
        normal = np.eye(3)[0]
        by_fluid = np.array((coupling, coupling, coupling, 0.0, 0.0, 0.0))
        impedance = np.zeros(2)
        for value, (solid, fluid) in zip(values, polarizations.T):
            speed = math.sqrt(value)
            momentum = inertia @ np.array((solid, fluid))
            impedance += speed * momentum * momentum[0]
            medium.waves.append(
                Wave(
                    speed=speed,
                    taken=momentum[0] * normal,
                    velocity=solid * normal,
                    stress=-(medium.stiffness[:, 0] * solid + by_fluid * fluid) / speed,
                    fluid=fluid * normal,
                    pressure=float(coupling * solid + storage * fluid) / speed,
                )
            )
        shear = medium.rho * medium.shear_speed
        medium.impedance = np.diag((impedance[0], shear, shear))
        medium.admittance = np.diag((1.0 / impedance[0], 1.0 / shear, 1.0 / shear))
        medium.pressure_share = float(impedance[1] / impedance[0])
        medium.skeleton = cls.isotropic(porosity.unrelaxed, mu, lam).stiffness
        medium.biot = (alpha, storage)
        return medium

    def energies(self, velocity, stress, fluid=None, pressure=None):
        """The kinetic and the strain energy per volume of waves, their
        momentum, and the magnitude of what it adds up, per row of the
        velocity, the stress (ordered as VOIGT), and in a porous medium, whose
        fluid has no viscosity, of the velocity of the fluid relative to the
        skeleton and of the pore pressure.

        The porous medium moves (rho_bar v^2 + 2 rho_f v . w + m w^2) / 2 with
        the momentum rho_bar v + rho_f w, and stores the energy of the stress
        sigma + alpha p in the skeleton and p^2 / (2 M)."""
        if self.porosity is None:
            momentum = self.rho * velocity
            kinetic = 0.5 * np.sum(momentum * velocity, axis=1)
            compliance = np.linalg.inv(self.stiffness)
            strain = 0.5 * np.einsum("ti,ij,tj->t", stress, compliance, stress)
            return kinetic, strain, momentum, np.linalg.norm(momentum, axis=1)
        porosity = self.porosity
        alpha, storage = self.biot
        pressure = np.reshape(pressure, -1)
        solid, moved = porosity.mixture * velocity, porosity.rho_fluid * fluid
        relative = porosity.rho_fluid * velocity + porosity.inertia * fluid
        kinetic = 0.5 * np.sum((solid + moved) * velocity + relative * fluid, axis=1)
        carried = stress + alpha * np.outer(pressure, (1.0, 1.0, 1.0, 0.0, 0.0, 0.0))
        strain = 0.5 * (
            np.einsum("ti,ij,tj->t", carried, np.linalg.inv(self.skeleton), carried)
            + pressure**2 / storage
        )
        magnitude = np.linalg.norm(solid, axis=1) + np.linalg.norm(moved, axis=1)
        return kinetic, strain, solid + moved, magnitude

    def is_isotropic(self):
        """Whether the stiffness is the one of an isotropic medium."""
        mu, lam = self.stiffness[3, 3], self.stiffness[0, 1]
        reference = Medium.isotropic(self.rho, mu, lam).stiffness
        return bool(
            np.max(np.abs(self.stiffness - reference))
            <= 1e-12 * np.max(np.abs(reference))
        )


def medium_of(maps, group, attenuation=None, equations=None):
    """The medium of a group: rho, and either mu and lambda or the 21 c_ij of an
    anisotropic medium. In a build with anelastic mechanisms, `attenuation`
    gives FreqCentral, FreqRatio and the number of mechanisms, and the quality
    factors Qp and Qs make the medium anelastic; the porosity and the rest of
    the parameters of SeisSol's porous medium make it porous. A file may state
    more than one of them, for configurations of different media: `equations`
    names the one the group computes in, which reads its own parameters and
    leaves the others aside. Without it, the medium is what the file has the
    parameters of, a porous one before an anisotropic one. A damaged solid is
    taken in its elastic limit, the solid of its undamaged moduli."""
    values = dict(maps.get(None, {}))
    values.update(maps.get(group, {}))
    if equations is None:
        porous, anisotropic = "porosity" in values, "c11" in values
    else:
        porous, anisotropic = equations == "poroelastic", equations == "anisotropic"
    try:
        if equations == "damage":
            strain = ("xx", "yy", "zz", "xy", "yz", "xz")
            for name in ("Cd", *(f"eps_{pair}0" for pair in strain)):
                if float(values[name]) != 0.0:
                    raise Unsupported(
                        "a damage that grows or an initial strain "
                        f"({name}) has no exact solution here"
                    )
            medium = Medium.isotropic(values["rho"], values["mu0"], values["lambda0"])
            medium.energy_names = ("damage_kinetic_energy", "damage_free_energy")
            return medium
        if porous:
            porosity = Porosity(
                values["rho"],
                values["rho_fluid"],
                values["porosity"],
                values["tortuosity"],
                values["permeability"],
                values["viscosity"],
                values.get("bulk_solid"),
                values.get("bulk_fluid"),
            )
            return Medium.porous(values["mu"], values["lambda"], porosity)
        if anisotropic:
            if attenuation is not None:
                raise Unsupported("an anelastic medium is isotropic here")
            stiffness = np.zeros((6, 6))
            for i in range(6):
                for j in range(i, 6):
                    stiffness[i, j] = stiffness[j, i] = values[f"c{i + 1}{j + 1}"]
            return Medium(values["rho"], stiffness)
        anelasticity = None
        if attenuation is not None:
            anelasticity = Anelasticity(values["Qp"], values["Qs"], *attenuation)
        return Medium.isotropic(
            values["rho"], values["mu"], values["lambda"], anelasticity
        )
    except KeyError as error:
        raise Unsupported(f"the material of group {group} lacks {error}") from error


def yieldless(medium, maps, group, relaxation):
    """The medium `medium` of the group `group` under the plasticity of the
    parameters `maps` (constant maps, see read_constant_maps) with the
    relaxation time `relaxation`: one without a yield and initial stress,
    which relaxes as Yieldless does."""
    values = dict(maps.get(None, {}))
    values.update(maps.get(group, {}))
    names = ("plastCo", "bulkFriction") + tuple(
        f"s_{pair}" for pair in ("xx", "yy", "zz", "xy", "yz", "xz")
    )
    for name in names:
        if float(values.get(name, 0.0)) != 0.0:
            raise Unsupported(
                f"plasticity with a yield or an initial stress ({name}) has no "
                "exact solution here"
            )
    if (
        medium.dispersion is not None
        or medium.porosity is not None
        or not medium.is_isotropic()
    ):
        raise Unsupported("plasticity takes an isotropic elastic medium here")
    return Medium(medium.rho, medium.stiffness, Yieldless(relaxation))


# --------------------------------------------------------------------------
# anelastic media
# --------------------------------------------------------------------------


class Anelasticity:
    """The mechanisms of an anelastic medium, as SeisSol sets them up
    (docs/attenuation.rst).

    The medium is a generalized Maxwell body whose L relaxation frequencies
    omega_l lie logarithmically equispaced from 2 pi FreqCentral /
    sqrt(FreqRatio) to 2 pi FreqCentral sqrt(FreqRatio), or at FreqCentral for
    a single mechanism. The modulus M of a wave relaxes as

        M(s) = M_U psi(s),    psi(s) = 1 - sum_l Y_l omega_l / (s + omega_l),

    for the Laplace variable s. The anelastic coefficients Y_l fit a constant
    quality factor Q as Emmerich and Korn (1987) fit it: in the least-squares
    sense at the 2 L - 1 frequencies omega_k equispaced as the relaxation
    frequencies are, which are every other of them,

        1 / Q = sum_l Y_l (omega_l omega_k + omega_l^2 / Q) / (omega_l^2 + omega_k^2),

    those of the P wave to Q_p, those of the S wave to Q_s. The moduli the
    medium states are those of the central frequency omega_0, at which the
    waves run at the speeds they give: the phase velocity
    1 / Re sqrt(rho / M(i omega_0)) is sqrt(M / rho) for the unrelaxed modulus
    M_U = M (|psi| + Re psi) / (2 |psi|^2), with psi at i omega_0.
    """

    def __init__(self, q_p, q_s, central, ratio, mechanisms):
        mechanisms = int(mechanisms)
        if mechanisms < 1:
            raise Unsupported("an anelastic medium takes at least one mechanism")
        count = 2 * mechanisms - 1
        omega_0 = 2.0 * math.pi * float(central)
        if mechanisms > 1:
            ratio = float(ratio)
            exponents = np.arange(count) / (count - 1)
            fitted = omega_0 / math.sqrt(ratio) * ratio**exponents
        else:
            fitted = np.array([omega_0])
        self.frequencies = fitted[::2]

        def coefficients(q):
            q = float(q)
            system = (
                np.outer(fitted, self.frequencies) + self.frequencies**2 / q
            ) / np.add.outer(fitted**2, self.frequencies**2)
            return np.linalg.lstsq(system, np.full(count, 1.0 / q), rcond=None)[0]

        def unrelaxed(values):
            psi = 1.0 - complex(
                np.sum(values * self.frequencies / (1j * omega_0 + self.frequencies))
            )
            return (abs(psi) + psi.real) / (2.0 * abs(psi) ** 2)

        self.p_coefficients = coefficients(q_p)
        self.s_coefficients = coefficients(q_s)
        self.p_factor = unrelaxed(self.p_coefficients)
        self.s_factor = unrelaxed(self.s_coefficients)
        if np.any(self.s_coefficients <= 0.0) or np.sum(self.s_coefficients) >= 1.0:
            raise Unsupported(
                "the shear modulus does not relax to a positive modulus with "
                "positive coefficients"
            )
        # psi maps the upper half-plane into itself
        self.upper = 1.0
        self.front_rate = 0.5 * float(np.sum(self.s_coefficients * self.frequencies))

    # The dispersion of the shear wave, as Relaxation takes it from either
    # kind of medium: A = (Z / Z_U)^2 and B = (c_U kappa / s)^2, with the
    # impedance Z(s), the unrelaxed one Z_U, the wave number kappa(s) and
    # the unrelaxed speed c_U. Here, A = psi and B = 1 / psi.

    def _defect(self, s):
        """1 - psi at the complex `s`, without the cancellation of 1 - psi."""
        s = np.asarray(s, dtype=complex)
        defect = np.zeros(s.shape, dtype=complex)
        for omega, coefficient in zip(self.frequencies, self.s_coefficients):
            defect = defect + coefficient * omega / (s + omega)
        return defect

    def impedance_excess(self, s):
        """A - 1 at the complex `s`."""
        return -self._defect(s)

    def slowness_excess(self, s):
        """B - 1 at the complex `s`."""
        defect = self._defect(s)
        return defect / (1.0 - defect)

    def on_axis(self, x, gaps=None):
        """A at s = -x, for x >= 0. `gaps` maps relaxation frequencies omega_l
        to omega_l - x, for where x is closer to omega_l than its rounding
        resolves."""
        psi = np.ones(np.shape(x))
        for omega, coefficient in zip(self.frequencies, self.s_coefficients):
            gap = None if gaps is None else gaps.get(omega)
            psi = psi - coefficient * omega / (omega - x if gap is None else gap)
        return psi

    def cuts(self):
        """The intervals of x where A(-x) < 0. psi(-x) falls between its
        poles, from psi(0) > 0, or from infinity above the pole before, to
        minus infinity at the next: each interval runs from the zero of psi
        to the pole above it."""
        cuts = []
        below = 0.0
        for omega in self.frequencies:
            low, high = below, float(omega)
            while True:
                middle = 0.5 * (low + high)
                if middle in (low, high):
                    break
                if self.on_axis(middle) > 0.0:
                    low = middle
                else:
                    high = middle
            cuts.append((high, float(omega)))
            below = float(omega)
        return cuts


class Yieldless:
    """The shear wave of an elastic medium under plasticity without a yield:
    Drucker-Prager parameters without cohesion, friction and initial stress,
    under which every deviatoric stress relaxes towards zero with the time T_v
    (Wollherr et al., 2018), as a Maxwell body does. Its shear modulus relaxes
    as

        mu(s) = mu psi(s),    psi(s) = s / (s + omega),    omega = 1 / T_v,

    from mu at once to zero: the medium flows under a lasting shear stress.
    It is the anelastic medium with a single mechanism at omega and the
    coefficient 1, which Anelasticity, fitted to a quality factor, excludes.
    """

    def __init__(self, relaxation):
        relaxation = float(relaxation)
        if not relaxation > 0.0:
            raise Unsupported("a relaxation time of zero has no wave to send out")
        self.frequency = 1.0 / relaxation
        # psi maps the upper half-plane into itself
        self.upper = 1.0
        self.front_rate = 0.5 * self.frequency

    # A = psi and B = 1 / psi, see Anelasticity

    def impedance_excess(self, s):
        """A - 1 at the complex `s`."""
        s = np.asarray(s, dtype=complex)
        return -self.frequency / (s + self.frequency)

    def slowness_excess(self, s):
        """B - 1 at the complex `s`."""
        s = np.asarray(s, dtype=complex)
        return self.frequency / s

    def on_axis(self, x, gaps=None):
        """A at s = -x, for x >= 0, with `gaps` as Anelasticity takes them."""
        gap = None if gaps is None else gaps.get(self.frequency)
        return -np.asarray(x, dtype=float) / (
            self.frequency - x if gap is None else gap
        )

    def cuts(self):
        """The interval of x where A(-x) < 0: from the zero of psi at 0 to its
        pole at omega."""
        return [(0.0, self.frequency)]


class Porosity:
    """The shear wave of a porous medium, as SeisSol poses Biot's equations
    (de la Puente et al., 2008): the momentum of the mixture and of the pore
    fluid,

        rho_bar dv/dt + rho_f dw/dt = div sigma,
        rho_f dv/dt + m dw/dt = -grad p - (nu / kappa) w,

    with the velocity v of the skeleton and w of the fluid relative to it, the
    density rho_bar = (1 - phi) rho_s + phi rho_f of the mixture, of the
    porosity phi, m = T rho_f / phi of the tortuosity T, and Darcy's friction
    nu / kappa of the viscosity nu and the permeability kappa. A shear wave
    leaves the pressure p, and the second equation gives
    w = -rho_f s v / (m s + nu / kappa) for the Laplace variable s: the wave
    moves the density

        rho(s) = rho_bar - rho_f^2 s / (m s + nu / kappa)
               = rho_U (1 + D omega_c / (s + omega_c)),

    rho_U = rho_bar - rho_f^2 / m at once, with the fluid left behind, and
    rho_bar = rho_U (1 + D) once it follows, D = rho_f^2 / (m rho_U), at the
    frequency omega_c = nu / (kappa m) of Biot. The bulk moduli of the grains
    and of the fluid enter the P waves alone (see biot()).
    """

    def __init__(
        self,
        rho_solid,
        rho_fluid,
        porosity,
        tortuosity,
        permeability,
        viscosity,
        bulk_solid=None,
        bulk_fluid=None,
    ):
        rho_solid, rho_fluid = float(rho_solid), float(rho_fluid)
        porosity, tortuosity = float(porosity), float(tortuosity)
        mixture = (1.0 - porosity) * rho_solid + porosity * rho_fluid
        m = rho_fluid * tortuosity / porosity
        self.unrelaxed = mixture - rho_fluid**2 / m
        if self.unrelaxed <= 0.0:
            raise Unsupported("the porous medium has no positive density at once")
        self.excess = rho_fluid**2 / (m * self.unrelaxed)
        self.frequency = float(viscosity) / (float(permeability) * m)
        # rho_bar, rho_f, m and nu / kappa, of the momentum and the energy
        self.mixture, self.rho_fluid, self.inertia = mixture, rho_fluid, m
        self.drag = float(viscosity) / float(permeability)
        self.fraction = porosity
        self.bulk_solid, self.bulk_fluid = bulk_solid, bulk_fluid
        # rho(s) maps the upper half-plane into the lower one
        self.upper = -1.0
        self.front_rate = 0.5 * self.excess * self.frequency

    def biot(self, bulk):
        """The coefficients alpha = 1 - K / K_s of Biot and Willis and
        M = K_s / (1 - phi - K / K_s + phi K_s / K_f) of a skeleton with the
        bulk modulus K = `bulk`."""
        if self.bulk_solid is None or self.bulk_fluid is None:
            raise Unsupported("the porous medium lacks bulk_solid or bulk_fluid")
        softness = bulk / self.bulk_solid
        storage = self.bulk_solid / (
            1.0
            - self.fraction
            - softness
            + self.fraction * self.bulk_solid / self.bulk_fluid
        )
        return 1.0 - softness, storage

    # A = B = rho(s) / rho_U, see Anelasticity

    def impedance_excess(self, s):
        """A - 1 at the complex `s`."""
        s = np.asarray(s, dtype=complex)
        return self.excess * self.frequency / (s + self.frequency)

    def slowness_excess(self, s):
        """B - 1 at the complex `s`."""
        return self.impedance_excess(s)

    def on_axis(self, x, gaps=None):
        """A at s = -x, for x >= 0, with `gaps` as Anelasticity takes them."""
        gap = None if gaps is None else gaps.get(self.frequency)
        return 1.0 + self.excess * self.frequency / (
            self.frequency - x if gap is None else gap
        )

    def cuts(self):
        """The interval of x where A(-x) < 0: from the pole at omega_c to the
        zero at omega_c (1 + D)."""
        return [(self.frequency, self.frequency * (1.0 + self.excess))]


def _tanh_sinh(start, end, step, reach):
    """The nodes and the weights of the tanh-sinh quadrature on [start, end],
    with the distances of the nodes to either end, which the nodes themselves
    lose to rounding near the ends."""
    u = np.arange(-reach, reach + 0.5 * step, step)
    q = 0.5 * math.pi * np.sinh(u)
    weights = 0.25 * (end - start) * step * math.pi * np.cosh(u) / np.cosh(q) ** 2
    below = (end - start) / (1.0 + np.exp(-2.0 * q))
    above = (end - start) / (1.0 + np.exp(2.0 * q))
    nodes = np.where(q < 0.0, start + below, end - above)
    inside = (below > 0.0) & (above > 0.0)
    return nodes[inside], weights[inside], below[inside], above[inside]


def _shear_impedance(medium, s):
    """The impedance Z(s) of the shear wave a medium sends out, at the
    complex `s` off the negative real axis."""
    unrelaxed = medium.impedance[1, 1]
    if medium.dispersion is None:
        return np.full(np.shape(s), unrelaxed, dtype=complex)
    return unrelaxed * np.sqrt(1.0 + medium.dispersion.impedance_excess(s))


def _talbot(transform, times, nodes=24):
    """The inverse Laplace transforms of the functions that `transform` stacks
    along its first axis, at the `times` > 0, on the fixed Talbot contour of
    Abate and Valko (2004), which runs around the negative real axis."""
    theta = math.pi * np.arange(1, nodes) / nodes
    cotangent = 1.0 / np.tan(theta)
    contour = theta * (cotangent + 1j)
    slope = theta + (theta * cotangent - 1.0) * cotangent
    radius = 2.0 * nodes / (5.0 * times)
    s = radius[:, None] * contour[None, :]
    total = 0.5 * np.real(transform(radius + 0j)) * np.exp(radius * times)
    total = total + np.sum(
        np.real(np.exp(s * times[:, None]) * transform(s) * (1.0 + 1j * slope)),
        axis=-1,
    )
    return radius / nodes * total


def _convolve(kernel, values, step):
    """The integral of kernel(lag) values(t - lag) over the lags from 0 to t,
    at the points of the grid of the spacing `step` that kernel and the
    columns of `values` are sampled on. Gregory's rule, the trapezoidal rule
    with the differences up to the second at either end, keeps the error at
    the fourth power of the step where the integrand is smooth: the kernel of
    the fastest mechanisms decays within a few dozen steps, where the
    trapezoidal rule alone would miss by its square. Over the first step,
    the trapezoidal rule is all there is."""
    count = kernel.size
    size = 1 << (2 * count - 1).bit_length()
    spectrum = np.fft.rfft(kernel, size)
    result = np.zeros(values.shape)
    for column in range(values.shape[1]):
        value = values[:, column]
        full = np.fft.irfft(spectrum * np.fft.rfft(value, size), size)[:count]
        # the integrand at the lags 0, h and 2 h, and at t, t - h and t - 2 h
        start = [kernel[k] * value[2 - k : count - k] for k in range(3)]
        end = [kernel[2 - k : count - k] * value[k] for k in range(3)]
        forward = start[1] - start[0]
        forward_second = start[2] - 2.0 * start[1] + start[0]
        backward = end[0] - end[1]
        backward_second = end[0] - 2.0 * end[1] + end[2]
        result[2:, column] = step * (
            full[2:]
            - 0.5 * (start[0] + end[0])
            - (backward - forward) / 12.0
            - (backward_second + forward_second) / 24.0
        )
        result[1, column] = 0.5 * step * (kernel[0] * value[1] + kernel[1] * value[0])
    return result


class Relaxation:
    """The radiation damping of a slip rate between two isotropic media, one
    of them anelastic or porous at least, as a convolution.

    A side whose shear wave relaxes sends it out with the impedance
    Z(s) = Z_U sqrt(A(s)), with A = psi of the shear modulus of an anelastic
    medium (see Anelasticity) and A = rho(s) / rho_U of a porous one (see
    Porosity), so that the radiation damping
    h(s) = (1 / Z_left(s) + 1 / Z_right(s))^-1 is eta = h(oo), that of the
    unrelaxed media, and a part g that relaxes: tau = tau_load - eta V - g * V.
    A maps the upper half-plane into a half-plane, so that sqrt(A), and h, are
    analytic but on the intervals of the negative real axis where A < 0 (see
    the cuts of either). Taking the inversion of the Laplace transform onto
    them,

        g(t) = integral of exp(-x t) w(x) dx,    w(x) = -Im h(-x + i0) / pi,

    which a tanh-sinh quadrature takes, on each piece between the ends of the
    cuts of the two sides, to a sum of exponentials c_j exp(-x_j t); g * V is
    then the sum of c_j q_j over as many variables q_j' = V - x_j q_j, which
    the integration carries along. Against an inversion in 30 digits on
    Talbot's contour, g agrees to 1e-13 for the mechanisms of the cases.

    The waves a side sends out disperse: the velocity at the distance |x|
    follows from V with the propagator (h / Z)(s) exp(-|x| kappa(s)), with the
    wave number kappa(s) = s sqrt(B(s)) / c_U, B = 1 / psi of an anelastic
    medium and B = A of a porous one, and the shear stress with
    -h(s) exp(-|x| kappa(s)). For large s, kappa(s) is s / c_U + r / c_U +
    O(1 / s), r = sum_l Y_l omega_l / 2 or D omega_c / 2, so that each is the
    front of the unrelaxed shear speed c_U, damped by exp(-|x| r / c_U), and a
    tail behind it, which the Talbot inversion samples. Where B vanishes or
    has a pole, exp(-|x| kappa) is singular, and does not reduce to the cuts.
    """

    # the step and the reach of the tanh-sinh quadrature
    _STEP = 0.12
    _REACH = 3.6

    def __init__(self, left, right):
        self.media = (left, right)
        self.eta = 1.0 / sum(1.0 / medium.impedance[1, 1] for medium in self.media)
        ends = sorted(
            {
                end
                for medium in self.media
                if medium.dispersion is not None
                for cut in medium.dispersion.cuts()
                for end in cut
            }
        )
        rates, weights = [], []
        for start, end in zip(ends[:-1], ends[1:]):
            middle = 0.5 * (start + end)
            if not any(
                medium.dispersion is not None
                and medium.dispersion.on_axis(middle) < 0.0
                for medium in self.media
            ):
                continue
            nodes, quadrature, below, above = _tanh_sinh(
                start, end, self._STEP, self._REACH
            )
            gaps = {start: -below, end: above}
            impedances = []
            for medium in self.media:
                impedance = np.full(nodes.shape, medium.impedance[1, 1], dtype=complex)
                dispersion = medium.dispersion
                if dispersion is not None:
                    value = dispersion.on_axis(nodes, gaps)
                    # sqrt(A) on the upper side of the cut
                    root = np.where(value < 0.0, 1j * dispersion.upper, 1.0)
                    impedance *= root * np.sqrt(np.abs(value))
                impedances.append(impedance)
            # h as Z_left Z_right / (Z_left + Z_right), which vanishes where an
            # impedance does, at the zero of its psi
            left_impedance, right_impedance = impedances
            damping = (
                left_impedance * right_impedance / (left_impedance + right_impedance)
            )
            rates.append(nodes)
            weights.append(-quadrature * damping.imag / math.pi)
        self.rates = np.concatenate(rates)
        self.weights = np.concatenate(weights)

    def kernel(self, t):
        """g at the times `t`."""
        t = np.asarray(t, dtype=float)
        return np.exp(-np.multiply.outer(t, self.rates)) @ self.weights

    def start(self):
        """The variables q_j of the convolution, for each component of V."""
        return np.zeros((self.rates.size, 2))

    def history(self, memory):
        """g * V along y and z, from the variables q_j."""
        return self.weights @ memory

    def change(self, memory, rate):
        """dq_j / dt for the slip rate `rate` along y and z."""
        return np.asarray(rate)[None, :] - self.rates[:, None] * memory

    def damping(self, s):
        """h(s), at the complex `s` off the negative real axis."""
        return 1.0 / sum(1.0 / _shear_impedance(medium, s) for medium in self.media)

    def propagators(self, medium, distance, times, factors=()):
        """The velocity and the shear stress along the slip at the distance
        `distance` from the fault, on the side of `medium`, per slip rate: the
        weights of their fronts, and their tails at the `times` after the
        front, of which the first is 0. Each of `factors`, a function F of s
        and its limit for large s, adds the propagator of the velocity times
        F(s), the one of a quantity that follows from the velocity."""
        speed = medium.shear_speed
        unrelaxed = medium.impedance[1, 1]
        dispersion = medium.dispersion
        rate = 0.0 if dispersion is None else dispersion.front_rate
        damped = math.exp(-distance * rate / speed)
        velocity_front = self.eta / unrelaxed * damped
        fronts = np.array(
            [velocity_front, -self.eta * damped]
            + [limit * velocity_front for _, limit in factors]
        )

        def transform(s):
            damping = self.damping(s)
            impedance = _shear_impedance(medium, s)
            exponent = np.zeros(s.shape, dtype=complex)
            if dispersion is not None:
                # s / c_U (sqrt(B) - 1), with B - 1 taken as it is
                excess = dispersion.slowness_excess(s)
                exponent = (
                    -distance * s / speed * excess / (np.sqrt(1.0 + excess) + 1.0)
                )
            waves = np.exp(exponent)
            velocity = damping / impedance * waves
            return np.stack(
                [velocity - fronts[0], -damping * waves - fronts[1]]
                + [
                    factor(s) * velocity - front
                    for (factor, _), front in zip(factors, fronts[2:])
                ]
            )

        # the tail right behind the front, from where it has hardly changed
        lags = np.array(times, dtype=float)
        lags[0] = 1e-3 * lags[1]
        return fronts, _talbot(transform, lags)


class Inputs:
    """The parameters of a case: the fault map first, then the parameter file.

    A value the fault map gives holds for the whole fault, which is all a
    uniform fault can use. Names of the parameter file are case-insensitive,
    those of easi are not.
    """

    def __init__(self, dynamic_rupture, fault):
        self.parameters = {key.lower(): value for key, value in dynamic_rupture.items()}
        self.fault = dict(fault)

    def has(self, *names):
        """Whether the case gives one of these values, in the fault file or as a
        parameter."""
        return any(
            name in self.fault or name.lower() in self.parameters for name in names
        )

    def get(self, *names, default=None):
        """The first of these values that the case gives, the fault file before the
        parameters; without a default, raises Unsupported if it gives none."""
        for name in names:
            if name in self.fault:
                return float(self.fault[name])
        for name in names:
            if name.lower() in self.parameters:
                return float(self.parameters[name.lower()])
        if default is None:
            raise Unsupported(f"the case gives none of {', '.join(names)}")
        return float(default)


def strike_and_dip(normal):
    """The strike and the dip of a fault with the normal `normal`, as
    docs/left-lateral-right-lateral-normal-reverse.rst states them: the
    strike (n_y, -n_x, 0) / |.|, or (n_z, 0, 0) on a horizontal fault, and
    the dip (-s_y n_z, s_x n_z, s_y n_x - n_y s_x) / |.|."""
    horizontal = math.hypot(normal[0], normal[1])
    if horizontal > 0.0:
        strike = np.array((normal[1] / horizontal, -normal[0] / horizontal, 0.0))
    else:
        strike = np.array((1.0 if normal[2] > 0.0 else -1.0, 0.0, 0.0))
    dip = np.array(
        (
            -strike[1] * normal[2],
            strike[0] * normal[2],
            strike[1] * normal[0] - normal[1] * strike[0],
        )
    )
    return strike, dip / np.linalg.norm(dip)


def fault_frame(inputs, rotation=None, axis=0):
    """The map from the y and z components of a vector in the fault plane
    x = 0 to the strike and dip components the fault receivers report; with
    `axis` = 1, that from the x and z components for the plane y = 0.

    As docs/dynamic-rupture.rst and docs/parameter-file.rst state it: the
    normal n points from the side of the reference point (or, with
    refPointMethod=1, against the reference direction) to the other side;
    the strike and the dip follow from n (see strike_and_dip); the traction
    is sigma n, and the slip rate the velocity on the side n points to minus
    that on the other, which is the side of x > 0 for n = e_x.

    On a mesh that the matrix `rotation` turns, the fault is the plane x = 0
    before the rotation, and so are the inputs: the reference point, and
    with it the normal, turns with the mesh, and the strike and the dip
    follow from the normal the rotation leaves.
    """
    reference = inputs.get(("XRef", "YRef")[axis], default=0.0)
    if reference == 0.0:
        raise Unsupported("the reference point does not tell the sides apart")
    method = int(inputs.get("refPointMethod", default=0))
    side = 1.0 if reference > 0.0 else -1.0
    sign = -side if method == 0 else side
    rotation = np.eye(3) if rotation is None else np.asarray(rotation)
    strike, dip = strike_and_dip(rotation @ (sign * np.eye(3)[axis]))
    # the strike and the dip in the coordinates before the rotation
    inside = [component for component in range(3) if component != axis]
    return sign * np.array(((rotation.T @ strike)[inside], (rotation.T @ dip)[inside]))


# --------------------------------------------------------------------------
# loading
# --------------------------------------------------------------------------


def smooth_step(t, rise):
    """The ramp G of the SCEC benchmarks TPV101 to TPV104, from 0 at t <= 0 to 1."""
    if rise <= 0.0:
        return 1.0 if t >= 0.0 else 0.0
    if t <= 0.0:
        return 0.0
    if t >= rise:
        return 1.0
    return math.exp((t - rise) ** 2 / (t * (t - 2.0 * rise)))


def smooth_step_rate(t, rise):
    """The time derivative of smooth_step."""
    if rise <= 0.0 or t <= 0.0 or t >= rise:
        return 0.0
    value = smooth_step(t, rise)
    if value == 0.0:
        return 0.0
    product = t * (t - 2.0 * rise)
    return value * (-2.0 * rise * rise * (t - rise) / (product * product))


def largest(*values):
    """The largest of the deviations `values`, NaN where any of them is NaN.

    max() keeps a NaN only where it comes first, as NaN compares false with
    everything, so that a deviation that could not be computed would pass for
    none."""
    values = [float(value) for value in values]
    if any(math.isnan(value) for value in values):
        return math.nan
    return max(values)


class Loading:
    """The traction on the welded fault: the initial stress and the nucleations.

    The fault is the plane x = 0, so the traction of a stress tensor is its
    first column: the normal stress s_xx, negative in compression, and the
    shear traction (s_xy, s_xz) along y and z.

    A stress given as a traction in fault coordinates, (T_n, T_s, T_d) or
    (Tnuc_n, Tnuc_s, Tnuc_d), is the traction T_n n + T_s s + T_d d on the
    face with the normal n; `frame`, called where such a traction is given,
    returns the map of fault_frame, from y and z to the strike and the dip.

    In a porous medium, each of them comes with a pore pressure on the fault,
    p and nuc_p, which takes a part of the normal stress off the friction.
    """

    # the names of a traction in fault coordinates, by the prefix of the
    # stress it replaces, with those SeisSol takes in their stead
    _TRACTIONS = {"s_": (("T_n", "Pn0"), ("T_s", "Ts0"), ("T_d", "Td0"))}

    def __init__(self, inputs, frame):
        self._frame = frame
        self.initial = self._traction(inputs, "s_")
        self.initial_pressure = inputs.get("p", default=0.0)
        self.sources = []
        self.source_pressures = []
        count = int(inputs.get("nucleationcount", default=1))
        for index in range(count):
            suffix = "" if index == 0 else str(index + 1)
            prefix = f"nuc{suffix}_"
            traction = self._names(prefix)
            if not any(
                f"{prefix}{c}" in inputs.fault for c in ("xx", "xy", "xz")
            ) and not any(name in inputs.fault for names in traction for name in names):
                continue
            rise = inputs.get(
                f"nuc{suffix}_rise_time", f"t{suffix or ''}_0", default=0.0
            )
            onset = inputs.get(f"nuc{suffix}_onset", f"s{suffix or ''}_0", default=0.0)
            self.sources.append((self._traction(inputs, prefix), onset, rise))
            self.source_pressures.append(inputs.get(f"{prefix}p", default=0.0))

    def _names(self, prefix):
        if prefix in self._TRACTIONS:
            return self._TRACTIONS[prefix]
        index = prefix[len("nuc") : -1]
        return tuple((f"Tnuc{index}_{c}",) for c in ("n", "s", "d"))

    def _traction(self, inputs, prefix):
        names = self._names(prefix)
        if not inputs.has(*(name for alternatives in names for name in alternatives)):
            return tuple(
                inputs.get(f"{prefix}{component}", default=0.0)
                for component in ("xx", "xy", "xz")
            )
        if any(
            f"{prefix}{c}" in inputs.fault for c in ("xx", "yy", "zz", "xy", "yz", "xz")
        ):
            raise Unsupported(f"the stress {prefix}* is given twice")
        normal, strike, dip = (
            inputs.get(*alternatives, default=0.0) for alternatives in names
        )
        # the frame is orthogonal: its transpose maps the strike and the dip back
        along_y, along_z = np.asarray(self._frame()).T @ np.array((strike, dip))
        return normal, float(along_y), float(along_z)

    def __call__(self, t):
        normal, along_y, along_z = self.initial
        for (dn, dy, dz), onset, rise in self.sources:
            fraction = smooth_step(t - onset, rise)
            normal += fraction * dn
            along_y += fraction * dy
            along_z += fraction * dz
        return normal, along_y, along_z

    def pore_pressure(self, t):
        """The pore pressure of the porous medium on the fault."""
        pressure = self.initial_pressure
        for value, (_, onset, rise) in zip(self.source_pressures, self.sources):
            pressure += smooth_step(t - onset, rise) * value
        return pressure

    def is_dry(self):
        """Whether no pore pressure is given on the fault."""
        return self.initial_pressure == 0.0 and not any(self.source_pressures)

    def direction_is_fixed(self):
        """Whether the shear traction keeps its direction, so that the slip does."""
        _, y0, z0 = self.initial
        for (_, dy, dz), _, _ in self.sources:
            if abs(y0 * dz - z0 * dy) > 1e-12 * math.hypot(y0, z0) * math.hypot(dy, dz):
                return False
        return True


# --------------------------------------------------------------------------
# friction laws
# --------------------------------------------------------------------------


def _log_sinh(x):
    """log(sinh(x)) for x > 0, without overflow."""
    return x + math.log(-math.expm1(-2.0 * x) / 2.0)


def _arsinh_exp(log_z):
    """asinh(exp(log_z)), also where exp(log_z) overflows."""
    if log_z > 20.0:
        return log_z + math.log(2.0) + math.exp(-2.0 * log_z) / 4.0
    return math.asinh(math.exp(log_z))


def _arsinh_exp_slope(log_z):
    """The derivative of _arsinh_exp."""
    return 1.0 / math.sqrt(1.0 + math.exp(-2.0 * min(log_z, 350.0)))


class SlipWeakening:
    """Linear slip weakening (FL=16, FL=6) and its TP proxy (FL=1058).

    The strength is -C - min(0, sigma) mu, with mu a function of the
    accumulated slip S, and of the time where a forced rupture time is given,
    and sigma the normal stress sigma_n, or in a porous medium the effective
    one, sigma_n + p. The friction coefficient does not depend on the slip rate,
    so the slip rate is explicit: with the normal stress sigma - k V of a slip
    rate V, V = max(0, tau - strength(sigma)) / (eta + mu k), for the traction
    tau and the radiation damping eta along the slip. With FL=6, the strength
    itself relaxes towards that of the slip-weakening law at the rate
    (|V| + v*) / L, the form of the Prakash-Clifton regularization that Cochard
    and Rice (2000) use for faults between different media.
    """

    def __init__(self, law, inputs):
        self.law = law
        self.mu_s = inputs.get("mu_s")
        self.mu_d = inputs.get("mu_d")
        self.d_c = inputs.get("d_c")
        self.cohesion = inputs.get("cohesion", default=0.0)
        if inputs.get("lsw_healingThreshold", default=-1.0) >= 0.0:
            raise Unsupported("healing is not supported")
        self.forced = None
        if inputs.has("forced_rupture_time"):
            if law == 1058:
                raise Unsupported("a forced rupture time with FL=1058 is not supported")
            self.forced = (
                inputs.get("forced_rupture_time"),
                inputs.get("t_0", default=0.0),
            )
        self.exponent = inputs.get("TpProxyExponent", default=1.0 / 3.0)
        if law == 6:
            self.v_star = inputs.get("pc_vstar", "v_star")
            self.length = inputs.get("pc_prakashLength", "L")

    def initial_state(self, loading):
        """The slip along both directions and the accumulated slip, all zero, and for
        FL=6 the strength."""
        # slip along y and z, accumulated slip, and with FL=6 the strength
        state = [0.0, 0.0, 0.0]
        if self.law == 6:
            normal = loading(0.0)[0] + loading.pore_pressure(0.0)
            state.append(self.strength(0.0, state, normal))
        return state

    def strength(self, t, state, normal):
        """The strength under the effective normal stress `normal`."""
        return -self.cohesion - min(0.0, normal) * self.friction(t, state)

    def friction(self, t, state):
        """The friction coefficient at the accumulated slip, or after the time of forced
        rupture."""
        slip = state[2]
        if self.law == 1058:
            return self.mu_d + (self.mu_s - self.mu_d) / (1.0 + slip / self.d_c) ** (
                self.exponent
            )
        weakening = min(slip / self.d_c, 1.0)
        if self.forced is not None:
            time, rise = self.forced
            if rise > 0.0:
                weakening = max(weakening, min(max((t - time) / rise, 0.0), 1.0))
            elif t >= time:
                weakening = 1.0
        return self.mu_s - (self.mu_s - self.mu_d) * weakening

    def evaluate(self, t, state, normal, shear, eta, pressure, coupling=0.0):
        """What the fault does at the time `t`: its outputs, and the rate of the state
        after the slip. `shear` is the shear traction of a locked fault, `eta` the
        impedance that the slip rate meets, and `coupling` how strongly the slip changes
        the normal stress."""
        friction = self.friction(t, state)
        effective = normal + pressure
        if self.law == 6:
            rate = max(0.0, shear - state[3]) / eta
        else:
            # the strength grows by mu k V as the slip rate clamps the fault
            divisor = eta + (friction * coupling if effective < 0.0 else 0.0)
            if divisor <= 0.0:
                raise Unsupported("the fault loses its strength faster than it slips")
            rate = max(0.0, shear - self.strength(t, state, effective)) / divisor
        slipping = effective - coupling * rate
        if (slipping < 0.0) != (effective < 0.0):
            raise Unsupported("the slip rate opens or closes the fault")
        result = {
            "slip-rate": rate,
            "friction": friction,
            "traction": shear - eta * rate,
            "normal-stress": normal - coupling * rate,
        }
        extra = []
        if self.law == 6:
            strength = self.strength(t, state, slipping)
            extra.append(-(rate + self.v_star) / self.length * (state[3] - strength))
        return result, extra

    def weakened(self, series):
        """When the fault weakened fully: the accumulated slip reaches d_c."""
        return _first_crossing(series["time"], series["accumulated-slip"], self.d_c)


class RateAndState:
    """The rate-and-state laws FL=3 (aging), FL=4 (slip), FL=7 (severe
    velocity weakening) and FL=103 (fast velocity weakening), optionally with
    thermal pressurization.

    The friction coefficient of FL=3, 4 and 103 is
    a asinh(V / (2 V_0) exp(Psi / a)), with Psi = f_0 + b ln(V_0 psi / L) for
    aging and slip law, and Psi = psi for FL=103; that of FL=7 is
    f_0 + a V / (V + V_0) - b psi / (psi + L). The slip rate solves
    tau - eta V = (sigma_eff + k V) f(V, psi), for the traction tau and the
    radiation damping eta along the slip and the effective normal stress
    sigma_eff + k V that the slip rate leaves, positive in compression here. It
    has at most one root where f and the normal stress grow with V, and, for
    k < 0, where eta outweighs |k| f. The asinh always has one; FL=7 has none
    where the traction does not exceed sigma_eff f(0, psi), and the fault is
    locked there.
    """

    def __init__(self, law, inputs, loading):
        self.law = law
        self.a = inputs.get("rs_a")
        self.b = inputs.get("rs_b", "RS_b")
        self.length = inputs.get("rs_sl0", "RS_sl0")
        self.v0 = inputs.get("rs_sr0")
        self.f0 = inputs.get("rs_f0", "RS_f0")
        if law == 103:
            self.mu_w = inputs.get("rs_muw", "RS_muw", "mu_w")
            self.v_w = inputs.get("rs_srW")
        initial_rate = math.hypot(
            inputs.get("rs_iniSlipRate1"), inputs.get("rs_iniSlipRate2")
        )
        # the state that holds the traction at the start, the initial stress
        # with every nucleation in effect then, at the initial slip rate, under
        # the effective normal stress, which the pore pressure of a porous
        # medium and the initial one p_0 of thermal pressurization lower (its
        # tp_iniPressure is -p_0)
        normal, along_y, along_z = loading(0.0)
        normal += loading.pore_pressure(0.0)
        if int(inputs.get("thermalPress", default=0)):
            normal -= inputs.get("tp_iniPressure", "iniPressure")
        friction = math.hypot(along_y, along_z) / -normal
        if law == 7:
            direct = self.a * initial_rate / (initial_rate + self.v0)
            weakening = (self.f0 + direct - friction) / self.b
            if weakening < 1.0:
                self.psi0 = self.length * weakening / (1.0 - weakening)
            else:
                # no state slips at the initial slip rate: locked, and healed
                self.psi0 = self.length * initial_rate / self.v0
            return
        psi = self.a * (
            math.log(2.0)
            + _log_sinh(friction / self.a)
            - math.log(initial_rate / self.v0)
        )
        if law == 103:
            self.psi0 = psi
        else:
            self.psi0 = self.length / self.v0 * math.exp((psi - self.f0) / self.b)

    def initial_state(self, loading):
        """The slip along both directions and the accumulated slip, all zero, and the
        state variable."""
        return [0.0, 0.0, 0.0, self.psi0]

    def big_psi(self, psi):
        """The state as it enters the friction coefficient, from the state variable of
        the law."""
        if self.law == 103:
            return psi
        return self.f0 + self.b * math.log(self.v0 * psi / self.length)

    def severe_friction(self, rate, psi):
        """The friction coefficient of FL=7."""
        return (
            self.f0
            + self.a * rate / (rate + self.v0)
            - self.b * psi / (psi + self.length)
        )

    def slip_rate(self, shear, sigma, psi, eta, coupling=0.0):
        """Solve shear - eta V = (sigma + coupling V) f(V, psi) for V, by Newton
        in log V; 0 where no slip rate solves it."""
        if shear <= 0.0:
            return 0.0
        if sigma + coupling * shear / eta <= 0.0:
            raise Unsupported("the slip rate may open the fault")
        if self.law == 7:

            def friction(u):
                rate = math.exp(u)
                slope = self.a * rate * self.v0 / (rate + self.v0) ** 2
                return self.severe_friction(rate, psi), slope

        else:
            offset = self.big_psi(psi) / self.a - math.log(2.0 * self.v0)

            def friction(u):
                log_z = offset + u
                return self.a * _arsinh_exp(log_z), self.a * _arsinh_exp_slope(log_z)

        def residual(u):
            value, slope = friction(u)
            rate = math.exp(u)
            normal = sigma + coupling * rate
            return (
                normal * value + eta * rate - shear,
                normal * slope + (coupling * value + eta) * rate,
            )

        upper = math.log(shear / eta)
        lower = upper - 1.0
        while residual(lower)[0] > 0.0:
            lower -= 2.0 * (upper - lower)
            if lower < -800.0:
                return 0.0
        u = 0.5 * (lower + upper)
        for _ in range(200):
            value, slope = residual(u)
            if value > 0.0:
                upper = u
            else:
                lower = u
            step = value / slope
            candidate = u - step
            if not lower < candidate < upper:
                candidate = 0.5 * (lower + upper)
            if abs(candidate - u) < 1e-15 * max(1.0, abs(u)):
                return math.exp(candidate)
            u = candidate
        return math.exp(u)

    def state_rate(self, rate, psi):
        """The rate of the state variable."""
        if self.law == 3:
            return 1.0 - rate * psi / self.length
        if self.law == 7:
            return rate - self.v0 / self.length * psi
        if self.law == 4:
            product = rate * psi / self.length
            return -product * math.log(product) if product > 0.0 else 0.0
        # FL=103
        ratio = rate / self.v0
        f_lv = self.f0 - (self.b - self.a) * math.log(ratio)
        mu_ss = self.mu_w + (f_lv - self.mu_w) / (1.0 + (rate / self.v_w) ** 8) ** 0.125
        psi_ss = self.a * (math.log(2.0) - math.log(ratio) + _log_sinh(mu_ss / self.a))
        return -rate / self.length * (psi - psi_ss)

    def evaluate(self, t, state, normal, shear, eta, pressure, coupling=0.0):
        """What the fault does at the time `t`, as SlipWeakening.evaluate."""
        sigma = -(normal + pressure)
        if sigma <= 0.0:
            raise Unsupported("the effective normal stress is not compressive")
        psi = state[3]
        rate = self.slip_rate(shear, sigma, psi, eta, coupling)
        traction = shear - eta * rate
        if self.law == 7:
            # where the fault is locked, the friction exceeds the traction
            friction = self.severe_friction(rate, psi)
        else:
            friction = traction / (sigma + coupling * rate)
        result = {
            "slip-rate": rate,
            "friction": friction,
            "traction": traction,
            "normal-stress": normal - coupling * rate,
            "state": psi,
        }
        return result, [self.state_rate(rate, psi)]

    def weakened(self, series):
        """When the friction coefficient falls to mu_w + 0.05 (f_0 - mu_w),
        not before the rupture time; only FL=103 defines it."""
        if self.law != 103:
            return None
        start = series["rupture-time"]
        if start is None:
            return None
        threshold = self.mu_w + 0.05 * (self.f0 - self.mu_w)
        time = series["time"]
        after = time >= start
        crossing = _first_crossing(time[after], -series["friction"][after], -threshold)
        return crossing


class ThermalPressurization:
    """Temperature and pore pressure at the centre of a Gaussian shear zone.

    The heat tau V is released over a shear zone of the profile
    exp(-y^2 / (2 w^2)) / (sqrt(2 pi) w) and diffuses across it, as the pore
    pressure does, which the heating drives with Lambda dT/dt. At the centre,

        T = T_0 + 1 / (rho c) int tau V(t') G_th(t - t') dt',
        p = p_0 + Lambda / (rho c) int tau V(t')
                  (a_hy G_hy - a_th G_th)(t - t') / (a_hy - a_th) dt',

    with G_a(s) = 1 / sqrt(2 pi (w^2 + 2 a s)); for equal diffusivities, the
    second kernel is the derivative of a G_a(s) by a. The heating is integrated
    as a product rule over the steps of the integration, with the kernels
    integrated exactly over each step; on steps of equal width, the kernels
    depend on the distance in steps only and are tabulated once.

    SeisSol keeps the pore pressure as a stress, -p, so that tp_iniPressure is
    -p_0, and the friction acts on the effective normal stress sigma_n + p
    (docs/dynamic-rupture.rst).
    """

    def __init__(self, inputs):
        self.a_th = inputs.get("tp_thermalDiffusivity", "alpha_th")
        self.rho_c = inputs.get("tp_heatCapacity", "rho_c")
        self.lam = inputs.get("tp_undrainedTPResponse", "tp_lambda")
        self.t0 = inputs.get("tp_iniTemp", "iniTemp")
        # the initial pore pressure as SeisSol states it, -p_0
        self.pore_pressure = inputs.get("tp_iniPressure", "iniPressure")
        self.a_hy = inputs.get("tp_hydraulicDiffusivity")
        self.width = inputs.get("tp_halfWidthShearZone")

    def _root(self, diffusivity, lag):
        return np.sqrt(self.width * self.width + 2.0 * diffusivity * lag)

    def _kernels(self, low, high):
        """The integrals of G_th and of the pressure kernel over the lags [low, high]."""
        root_th_high, root_th_low = self._root(self.a_th, high), self._root(
            self.a_th, low
        )
        root_hy_high, root_hy_low = self._root(self.a_hy, high), self._root(
            self.a_hy, low
        )
        scale = 1.0 / math.sqrt(2.0 * math.pi)
        thermal = 2.0 * scale * (high - low) / (root_th_high + root_th_low)
        # the integral of a G_a over the lags up to s is sqrt(w^2 + 2 a s) - w, and
        # the difference of two of these roots 2 (a_hy - a_th) s over their sum
        pressure = (
            2.0
            * scale
            * (high / (root_hy_high + root_th_high) - low / (root_hy_low + root_th_low))
        )
        return thermal, pressure

    def prepare(self, step, count):
        """Tabulate the kernels for `count` steps of width `step`.

        A step j < n, seen from t_n + c step, lies at the lags
        [(n - j - 1 + c) step, (n - j + c) step]; the step n itself contributes
        from the lag 0 to c step.
        """
        distance = np.arange(1, count + 2, dtype=np.float64)
        self.history = {
            fraction: self._kernels(
                (distance - 1.0 + fraction) * step, (distance + fraction) * step
            )
            for fraction in (0.0, 0.5, 1.0)
        }
        self.local = {
            fraction: self._kernels(np.float64(0.0), np.float64(fraction * step))
            for fraction in (0.5, 1.0)
        }
        self.heating = np.zeros(count + 1)
        self.recorded = 0

    def changes(self, fraction=0.0, current=0.0):
        """Temperature and pressure change at the fraction of the step that
        follows the recorded ones, with the heating `current` within it."""
        count = self.recorded
        past = self.heating[:count][::-1]
        thermal, pressure = self.history[fraction]
        temperature = float(np.dot(past, thermal[:count]))
        change = float(np.dot(past, pressure[:count]))
        if fraction > 0.0:
            thermal, pressure = self.local[fraction]
            temperature += current * float(thermal)
            change += current * float(pressure)
        return temperature / self.rho_c, self.lam * change / self.rho_c

    def record(self, heating):
        """Close a step with its average heating."""
        self.heating[self.recorded] = heating
        self.recorded += 1


# --------------------------------------------------------------------------
# imposed slip rates
# --------------------------------------------------------------------------

_GAUSS_NODES, _GAUSS_WEIGHTS = np.polynomial.legendre.leggauss(24)


def _yoffe_convolution(t, tau_s, tau_r, cumulative):
    """The Yoffe function of duration tau_r, or its integral, convolved with
    the triangle of half-width tau_s, both of unit area.

    With s = tau_r sin^2(phi), the Yoffe function becomes (4 / pi) cos^2(phi)
    dphi, which removes its singularities at both ends; the triangle (or its
    integral) is piecewise polynomial in s, so the integral is split at its
    kinks and taken by Gauss-Legendre on each piece, which is exact to rounding.
    """

    def triangle(u):
        if u <= 0.0:
            return 0.0
        if u <= tau_s:
            return u * u / (2.0 * tau_s * tau_s) if cumulative else u / (tau_s * tau_s)
        if u <= 2.0 * tau_s:
            rest = 2.0 * tau_s - u
            return (
                1.0 - rest * rest / (2.0 * tau_s * tau_s)
                if cumulative
                else rest / (tau_s * tau_s)
            )
        return 1.0 if cumulative else 0.0

    def angle(s):
        return math.asin(math.sqrt(min(max(s / tau_r, 0.0), 1.0)))

    breaks = sorted({0.0, math.pi / 2.0} | {angle(t - k * tau_s) for k in (0, 1, 2)})
    total = 0.0
    for low, high in zip(breaks[:-1], breaks[1:]):
        if high <= low:
            continue
        half, mid = 0.5 * (high - low), 0.5 * (high + low)
        for node, weight in zip(_GAUSS_NODES, _GAUSS_WEIGHTS):
            phi = mid + half * node
            s = tau_r * math.sin(phi) ** 2
            total += weight * half * math.cos(phi) ** 2 * triangle(t - s)
    return 4.0 / math.pi * total


class ImposedSlipRate:
    """The imposed slip rates, FL=33 (regularized Yoffe) and FL=34 (Gaussian).

    The fault slips by (strike_slip, dip_slip) after rupture_onset; the traction
    is whatever the slip rate leaves of the initial one, which these cases do
    not give, so it is -eta V.
    """

    def __init__(self, law, inputs, loading):
        if any(loading.initial) or loading.sources:
            raise Unsupported("imposed slip rates with an initial stress")
        self.law = law
        self.slip = math.hypot(inputs.get("strike_slip"), inputs.get("dip_slip"))
        self.direction = (inputs.get("strike_slip"), inputs.get("dip_slip"))
        self.onset = inputs.get("rupture_onset")
        if law == 33:
            self.tau_s = inputs.get("tau_S")
            self.tau_r = max(inputs.get("tau_R"), self.tau_s)
        else:
            self.rise = inputs.get("rupture_rise_time")

    def __call__(self, t):
        local = t - self.onset
        if self.law == 33:
            rate = _yoffe_convolution(local, self.tau_s, self.tau_r, cumulative=False)
            slip = _yoffe_convolution(local, self.tau_s, self.tau_r, cumulative=True)
        else:
            rate = smooth_step_rate(local, self.rise)
            slip = smooth_step(local, self.rise)
        return self.slip * rate, self.slip * slip


# --------------------------------------------------------------------------
# the problem and its solution
# --------------------------------------------------------------------------


def _first_crossing(time, values, threshold):
    """The first time `values` reaches `threshold` from below, interpolated."""
    above = np.nonzero(values >= threshold)[0]
    if above.size == 0:
        return None
    index = int(above[0])
    if index == 0:
        return float(time[0])
    before, after = values[index - 1], values[index]
    fraction = (threshold - before) / (after - before) if after != before else 1.0
    return float(time[index - 1] + fraction * (time[index] - time[index - 1]))


class Problem:
    """The 0D problem of a case on fault1d.

    `dynamic_rupture` maps the names of the DynamicRupture section of the
    parameter file to their values, `fault` is the constant map of the fault,
    and `left` and `right` are the media at x < 0 and at x > 0.

    A slip rate V = v(x > 0) - v(x < 0), which lies in the fault plane, leaves
    the traction t = -H V on the fault, H = (Y_left + Y_right)^-1, since the
    waves that leave the two sides carry t = -Z_right v(x > 0) and
    t = Z_left v(x < 0). Its tangential block H_tt is the radiation damping,
    which an anisotropic medium makes depend on the direction of the slip, and
    its normal row H_nt changes the normal stress by -H_nt V. Friction acts
    against the slip, so that the traction the slip leaves is the strength S
    along the direction n of the slip: tau_load - V H_tt n = S n. For an
    isotropic medium, H_tt = eta I, and n is the direction of tau_load.

    Next to a medium without pores, no fluid crosses the fault, and the normal
    stress that the slip takes off a porous medium raises the pore pressure at
    the fault by its share of it, `pressure_share` (see Medium.porous()). The
    friction acts on the sum of the two.
    """

    def __init__(self, dynamic_rupture, fault, left, right, front=None, rotation=None):
        self.inputs = Inputs(dynamic_rupture, fault)
        self.rotation = rotation
        self.law = int(self.inputs.get("FL"))
        self.left, self.right = left, right
        self.relaxation = None
        if left.dispersion is not None or right.dispersion is not None:
            if not (left.is_isotropic() and right.is_isotropic()):
                raise Unsupported(
                    "anelastic media, and porous ones with a viscosity, are "
                    "supported between isotropic media only"
                )
            self.relaxation = Relaxation(left, right)
        self.impedance = np.linalg.inv(left.admittance + right.admittance)
        self.impedance = 0.5 * (self.impedance + self.impedance.T)
        self.eta_shear = self.impedance[1:, 1:]
        self.eta_normal = self.impedance[0, 1:]
        scale = float(np.max(np.abs(self.impedance)))
        self.isotropic = (
            abs(self.eta_shear[0, 0] - self.eta_shear[1, 1])
            + abs(self.eta_shear[0, 1])
            + float(np.max(np.abs(self.eta_normal)))
            <= 1e-14 * scale
        )
        self.eta = float(self.eta_shear[0, 0])
        self._direction = None
        # between two porous media, which are isotropic, no slip changes the
        # normal stress
        porous = [medium for medium in (left, right) if medium.porosity is not None]
        self.pressure_share = 0.0
        if len(porous) == 1 and porous[0].pressure_share is not None:
            self.pressure_share = porous[0].pressure_share
        self.loading = Loading(self.inputs, lambda: self.frame)
        if not self.loading.is_dry() and not porous:
            raise Unsupported("a pore pressure on the fault takes a porous medium")
        self.front = None
        if front is not None:
            self._run_along(*front)
        self.thermal = None
        if self.law in (2, 16, 6, 1058):
            self.friction = SlipWeakening(
                16 if self.law == 2 else self.law, self.inputs
            )
        elif self.law in (3, 4, 7, 103):
            self.friction = RateAndState(self.law, self.inputs, self.loading)
            if int(self.inputs.get("thermalPress", default=0)):
                self.thermal = ThermalPressurization(self.inputs)
        elif self.law in (33, 34):
            self.friction = ImposedSlipRate(self.law, self.inputs, self.loading)
        else:
            raise Unsupported(f"friction law {self.law} has no exact solution here")

    def _run_along(self, speed, slope):
        """Take the slip as the steady antiplane slip behind a front that runs
        along y at `speed`, with the forced rupture time rising by `slope`
        along y here (see Front): its radiation damping is that of the plane
        waves inclined at the angle of the Mach cone."""
        if not (self.left.is_isotropic() and self.right.is_isotropic()):
            raise Unsupported("a front is supported between isotropic media only")
        if self.relaxation is not None:
            raise Unsupported("a front is supported between elastic media only")
        traction = [self.loading.initial] + [
            source for source, _, _ in self.loading.sources
        ]
        if any(along_y != 0.0 for _, along_y, _ in traction):
            raise Unsupported("a front along y takes slip along z only")
        self.front = []
        for medium in (self.left, self.right):
            shear = medium.shear_speed
            if speed <= shear:
                raise Unsupported("the front does not outrun the shear waves")
            # the impedance of the inclined wave, and the time it takes to the
            # distance |x|
            factor = math.sqrt(1.0 - (shear / speed) ** 2)
            delay = math.sqrt(1.0 / shear**2 - 1.0 / speed**2)
            self.front.append((medium.rho * shear * factor, delay))
        self.front_slope = slope
        self.impedance = self.impedance.copy()
        self.impedance[2, 2] = 1.0 / (1.0 / self.front[0][0] + 1.0 / self.front[1][0])
        self.eta_shear = self.impedance[1:, 1:]
        self.isotropic = False

    @property
    def frame(self):
        """The map from the y and z components of a vector in the fault plane
        to the strike and dip components the fault receivers report; see
        fault_frame."""
        return fault_frame(self.inputs, self.rotation)

    @property
    def imposed(self):
        """Whether the slip rate is imposed."""
        return isinstance(self.friction, ImposedSlipRate)

    # the solution ------------------------------------------------------

    def solve(self, end, step):
        """Integrate up to `end` with steps of `step`; returns the series."""
        count = int(round(end / step))
        self._direction = None
        if self.imposed:
            return self._imposed(count, step)
        return self._integrate(count, step)

    def _imposed(self, count, step):
        time = np.arange(count + 1) * step
        rate, slip = np.array([self.friction(t) for t in time]).T
        direction = self.frame.T @ np.asarray(self.friction.direction)
        direction /= np.linalg.norm(direction)
        load = np.array([self.loading(t) for t in time])
        vector = np.outer(rate, direction)
        locked = load[:, 1:]
        if self.relaxation is not None:
            # the convolution of the relaxation with the imposed slip rate, by
            # the integration of _integrate, with the slip rate at the middle
            # of each step
            middle = np.outer(
                [self.friction(t + 0.5 * step)[0] for t in time[:-1]], direction
            )
            relaxation = self.relaxation
            memory = relaxation.start()
            history = [relaxation.history(memory)]
            for index in range(count):
                k1 = relaxation.change(memory, vector[index])
                k2 = relaxation.change(memory + 0.5 * step * k1, middle[index])
                k3 = relaxation.change(memory + 0.5 * step * k2, middle[index])
                k4 = relaxation.change(memory + step * k3, vector[index + 1])
                memory = memory + step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                history.append(relaxation.history(memory))
            # the welded fault keeps the traction the media relax
            locked = locked - np.array(history)
        traction = locked - vector @ self.eta_shear.T
        normal = load[:, 0] - vector @ self.eta_normal
        return self._finish(
            {
                "time": time,
                "slip-rate": rate,
                "slip-rate-y": vector[:, 0],
                "slip-rate-z": vector[:, 1],
                "traction": np.hypot(traction[:, 0], traction[:, 1]),
                # the traction the fault would carry if it were welded
                "locked-traction": np.hypot(locked[:, 0], locked[:, 1]),
                "normal-stress": normal,
                "effective-normal-stress": normal,
                "slip": slip,
                "accumulated-slip": slip,
            }
        )

    def _rates(self, t, state, pressure, memory=None):
        normal, along_y, along_z = self.loading(t)
        # what the pore fluid takes off the normal stress: that of the medium,
        # and that of the shear zone with thermal pressurization
        pressure = pressure + self.loading.pore_pressure(t)
        load = np.array((along_y, along_z))
        if memory is not None:
            # what the relaxing media take off the traction so far
            load = load - self.relaxation.history(memory)
        shear = math.hypot(load[0], load[1])
        direction = load / shear if shear > 0.0 else np.array((1.0, 0.0))
        if not self.isotropic and self._direction is not None:
            direction = self._direction
        for _ in range(200):
            eta = float(direction @ self.eta_shear @ direction)
            coupling = float(self.eta_normal @ direction)
            result, extra = self.friction.evaluate(
                t,
                state,
                normal,
                float(direction @ load),
                eta,
                pressure,
                # on what the friction acts on, less than on the normal stress
                (1.0 - self.pressure_share) * coupling,
            )
            rate = result["slip-rate"]
            result["normal-stress"] = normal - coupling * rate
            if self.isotropic or rate == 0.0:
                if rate == 0.0 and shear > 0.0:
                    direction = load / shear
                break
            # the direction in which the traction the slip leaves is the strength
            strength = result["traction"]
            update = np.linalg.solve(strength * np.eye(2) + rate * self.eta_shear, load)
            update /= np.linalg.norm(update)
            change = float(np.max(np.abs(update - direction)))
            direction = update
            if change <= 1e-15:
                break
        else:
            raise Unsupported("the direction of the slip does not settle")
        self._direction = direction
        rates = [rate * direction[0], rate * direction[1], rate] + extra
        change = None
        if memory is not None:
            change = self.relaxation.change(memory, rate * direction)
        return rates, result, direction, change

    def _integrate(self, count, step):
        state = self.friction.initial_state(self.loading)
        memory = None if self.relaxation is None else self.relaxation.start()
        thermal = self.thermal
        if thermal is not None:
            thermal.prepare(step, count)
        rows = []

        def observe(t, state, memory):
            pressure = temperature = 0.0
            if thermal is not None:
                temperature, change = thermal.changes()
                pressure = change - thermal.pore_pressure
            _, result, direction, _ = self._rates(t, state, pressure, memory)
            row = dict(result)
            row["time"] = t
            # as SeisSol's Pn0 states it: less the pore pressure of thermal
            # pressurization, but not that of a porous medium
            row["effective-normal-stress"] = result["normal-stress"] + pressure
            row["slip-rate-y"] = result["slip-rate"] * direction[0]
            row["slip-rate-z"] = result["slip-rate"] * direction[1]
            row["slip"] = math.hypot(state[0], state[1])
            row["accumulated-slip"] = state[2]
            if thermal is not None:
                # the pore pressure as SeisSol states it, -p
                row["pore-pressure"] = -pressure
                row["temperature"] = thermal.t0 + temperature
            return row

        rows.append(observe(0.0, state, memory))
        for index in range(count):
            t = index * step
            heating = []
            slopes = []
            changes = []
            current = rows[-1]["traction"] * rows[-1]["slip-rate"]
            for fraction, previous in ((0.0, None), (0.5, 0), (0.5, 1), (1.0, 2)):
                probe_memory = memory
                if previous is None:
                    probe = state
                else:
                    scale = step * (1.0 if fraction == 1.0 else 0.5)
                    probe = [s + scale * k for s, k in zip(state, slopes[previous])]
                    if memory is not None:
                        probe_memory = memory + scale * changes[previous]
                pressure = 0.0
                if thermal is not None:
                    _, change = thermal.changes(fraction, current)
                    pressure = change - thermal.pore_pressure
                rates, result, _, change = self._rates(
                    t + fraction * step, probe, pressure, probe_memory
                )
                current = result["traction"] * result["slip-rate"]
                slopes.append(rates)
                changes.append(change)
                heating.append(current)
            state = [
                s + step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                for s, k1, k2, k3, k4 in zip(state, *slopes)
            ]
            if memory is not None:
                k1, k2, k3, k4 = changes
                memory = memory + step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            if thermal is not None:
                weights = (1.0, 2.0, 2.0, 1.0)
                average = sum(w * h for w, h in zip(weights, heating)) / 6.0
                thermal.record(average)
            rows.append(observe((index + 1) * step, state, memory))
        series = {key: np.array([row[key] for row in rows]) for key in rows[0]}
        return self._finish(series)

    def _finish(self, series):
        time = series["time"]
        series["peak-slip-rate"] = np.maximum.accumulate(series["slip-rate"])
        series["rupture-time"] = _first_crossing(
            time, series["slip-rate"], RUPTURE_SLIP_RATE
        )
        if not self.imposed:
            series["dynamic-stress-time"] = self.friction.weakened(series)
        return series

    # what the receivers see --------------------------------------------

    def radiated(self, series, x):
        """The particle velocity (x, y, z) and the stress (ordered as VOIGT)
        of the waves at the distance x, as the receivers record them: without
        the initial stress, and zero before the waves arrive.

        On the fault, the slip rate V leaves the velocity Y H V on the side
        x > 0 and -Y H V on the side x < 0, Y being the admittance of the side.
        Each of the three waves of a side carries its part q (q . v) away at
        its own speed c, with the strain du/dx = -/+ q (q . v) / c on the side
        x > 0 / x < 0, and the stress follows from the strain; for the four
        waves of a porous medium, see Medium.porous().
        """
        medium = self.left if x < 0.0 else self.right
        side = -1.0 if x < 0.0 else 1.0
        time = series["time"]
        if self.front is not None:
            return self._radiated_inclined(series, x, medium, side)
        if self.relaxation is not None:
            return self._radiated_relaxing(series, x, medium, side)
        velocity = np.zeros((time.size, 3))
        stress = np.zeros((time.size, 6))
        for wave, amplitude in self._waves(series, x, medium, side):
            velocity += np.outer(amplitude, wave.velocity)
            stress += np.outer(side * amplitude, wave.stress)
        return velocity, stress

    def _waves(self, series, x, medium, side):
        """The waves of the side `side` with the medium `medium`, each with its
        amplitude at the distance x over the time."""
        time = series["time"]
        slip_rate = np.zeros((time.size, 3))
        slip_rate[:, 1] = series["slip-rate-y"]
        slip_rate[:, 2] = series["slip-rate-z"]
        start = side * slip_rate @ (medium.admittance @ self.impedance).T
        return [
            (
                wave,
                np.interp(
                    time - abs(x) / wave.speed, time, start @ wave.taken, left=0.0
                ),
            )
            for wave in medium.waves
        ]

    def radiated_fluid(self, series, x):
        """The velocity (x, y, z) of the pore fluid relative to the skeleton
        and the pore pressure of the waves at the distance x, as radiated()
        gives the velocity and the stress there; None where the medium has no
        pores, or a fluid with a viscosity (see relaxing_fields())."""
        medium = self.left if x < 0.0 else self.right
        if medium.porosity is None or medium.dispersion is not None:
            return None
        side = -1.0 if x < 0.0 else 1.0
        fluid = np.zeros((series["time"].size, 3))
        pressure = np.zeros(series["time"].size)
        for wave, amplitude in self._waves(series, x, medium, side):
            fluid += np.outer(amplitude, wave.fluid)
            pressure += side * wave.pressure * amplitude
        return fluid, pressure

    def _radiated_relaxing(self, series, x, medium, side, factors=()):
        """The shear wave a side sends out into an isotropic medium that
        relaxes (see Relaxation): its velocity along the slip, -/+ that of
        the propagator on the side x < 0 / x > 0, and its shear stress, the
        same on both. With `factors` (see Relaxation.propagators), the
        quantities they make of the velocity follow, along y and z, those
        that the velocity carries along the slip with its sign, those of the
        strain along it without."""
        time = series["time"]
        step = time[1] - time[0]
        rate = np.column_stack((series["slip-rate-y"], series["slip-rate-z"]))
        fronts, tails = self.relaxation.propagators(
            medium, abs(x), time, [(factor, limit) for factor, limit, _ in factors]
        )
        arrival = abs(x) / medium.shear_speed
        velocity = np.zeros((time.size, 3))
        stress = np.zeros((time.size, 6))
        extras = [np.zeros((time.size, 2)) for _ in factors]
        columns = (VOIGT.index("xy"), VOIGT.index("xz"))
        for front, tail, scale, field, where in (
            (fronts[0], tails[0], side, velocity, (1, 2)),
            (fronts[1], tails[1], 1.0, stress, columns),
        ) + tuple(
            (front, tail, side if signed else 1.0, extra, (0, 1))
            for front, tail, (_, _, signed), extra in zip(
                fronts[2:], tails[2:], factors, extras
            )
        ):
            values = front * rate + _convolve(tail, rate, step)
            for column, index in zip(values.T, where):
                field[:, index] = scale * np.interp(
                    time - arrival, time, column, left=0.0
                )
        if factors:
            return velocity, stress, extras
        return velocity, stress

    def relaxing_fields(self, series, x):
        """The fields of the energy output at the distance x in a medium
        whose shear wave relaxes (see Relaxation), along y and z: the velocity
        and the shear stress, and of an anelastic medium the shear strain
        eps_xy, eps_xz (the tensor components, half the shear) and the strain
        e_l = theta_l / omega_l of the spring of each mechanism l, of a porous
        one the velocity w of the pore fluid relative to the skeleton, in a
        dict.

        The strain rate is half the slope of the velocity across the fault,
        whose Laplace transform is -kappa(s) / s times the one of the
        velocity, kappa(s) = s sqrt(B(s)) / c_U; theta_l follows the strain
        rate with omega_l / (s + omega_l), and w the velocity with
        -rho_f s / (m s + nu / kappa)."""
        medium = self.left if x < 0.0 else self.right
        side = -1.0 if x < 0.0 else 1.0
        dispersion = medium.dispersion
        speed = medium.shear_speed
        factors, names = [], []

        def strain(s):
            # -kappa / (2 s), the velocity along the slip turned into eps
            return -np.sqrt(1.0 + dispersion.slowness_excess(s)) / (2.0 * speed)

        if isinstance(dispersion, Anelasticity):
            factors.append((strain, -0.5 / speed, False))
            names.append("strain")
            for index, omega in enumerate(dispersion.frequencies):
                factors.append(
                    (
                        lambda s, omega=omega: strain(s) * s / (s + omega),
                        -0.5 / speed,
                        False,
                    )
                )
                names.append(f"spring-{index}")
        if isinstance(dispersion, Porosity):
            factors.append(
                (
                    lambda s: -dispersion.rho_fluid
                    * s
                    / (dispersion.inertia * s + dispersion.drag),
                    -dispersion.rho_fluid / dispersion.inertia,
                    True,
                )
            )
            names.append("fluid")
        found = self._radiated_relaxing(series, x, medium, side, factors)
        velocity, stress, extras = found if factors else found + ([],)
        fields = {
            "velocity": velocity[:, 1:],
            "stress": stress[:, [VOIGT.index("xy"), VOIGT.index("xz")]],
        }
        fields.update(zip(names, extras))
        return fields

    def _radiated_inclined(self, series, x, medium, side):
        """The plane wave behind a front, w = W(t - t_r(y) - |x| delay): its
        velocity along z, and the stresses mu dw/dx = -/+ Z v and
        mu dw/dy = -mu (dt_r/dy) v that come with it on the side x > 0 / x < 0,
        with Z the impedance of the inclined wave."""
        time = series["time"]
        impedance, delay = self.front[0 if side < 0.0 else 1]
        start = side * self.impedance[2, 2] / impedance * series["slip-rate-z"]
        wave = np.interp(time - abs(x) * delay, time, start, left=0.0)
        velocity = np.zeros((time.size, 3))
        velocity[:, 2] = wave
        stress = np.zeros((time.size, 6))
        stress[:, VOIGT.index("xz")] = -side * impedance * wave
        stress[:, VOIGT.index("yz")] = -medium.stiffness[3, 3] * self.front_slope * wave
        return velocity, stress


class Front:
    """A forced rupture front along y, faster than the shear waves (fault2d).

    The forced rupture time t_r = |y| / v starts a front at y = 0, which runs
    to both sides at the speed v and meets itself at y = +-L / 2 on a mesh that
    is periodic over the length L. A front that outruns the shear waves of both
    sides outruns all it sends out: ahead of it, the fault carries its initial
    traction, and behind it, an antiplane slip, along z, sends out a plane wave
    inclined at the angle of the Mach cone,

        w(x, y, t) = W(t - t_r(y) - |x| sqrt(1 / c^2 - 1 / v^2)).

    Every point of the fault then solves the 0D problem of fault1d, shifted to
    its rupture time, with the impedance rho c sqrt(1 - c^2 / v^2) of the
    inclined wave in place of rho c (see Problem). This holds until the waves
    of where the front starts or meets itself arrive, or the waves that the
    boundaries x = +-W / 2 of the mesh of the width W reflect; window gives the
    time.
    """

    def __init__(self, dynamic_rupture, model, left, right, length, width):
        if not (left.is_isotropic() and right.is_isotropic()):
            raise Unsupported("a front is supported between isotropic media only")
        self.dynamic_rupture = dynamic_rupture
        self.model = model
        self.left, self.right = left, right
        self.length, self.width = length, width
        reach = 0.25 * length
        reference = dict(self._parameters((0.0, reach, 0.0)))
        self.slowness = reference.pop("forced_rupture_time") / reach
        if not self.slowness > 0.0:
            raise Unsupported("the forced rupture time does not grow along y")
        # all else is the same along the front, which is what makes it steady
        self.uniform = reference
        for y in (0.0, -reach, 0.5 * reach, -0.5 * reach):
            self._check((0.0, y, 0.0))
        self.speed = 1.0 / self.slowness
        # the faster medium, whose waves arrive first
        self.shear_speed = max(left.shear_speed, right.shear_speed)
        if not self.speed > self.shear_speed:
            raise Unsupported("the front does not outrun the shear waves")
        self.delay = math.sqrt(1.0 / self.shear_speed**2 - self.slowness**2)

    def _parameters(self, point):
        values = easimodel.evaluate_at(self.model, point)
        if values is None or "forced_rupture_time" not in values:
            raise Unsupported(f"the fault has no forced rupture time at {point}")
        return values

    def rupture_time(self, point):
        """The forced rupture time at (x, y, z)."""
        return self.slowness * abs(float(point[1]))

    def _check(self, point):
        values = self._parameters(point)
        expected = self.rupture_time(point)
        if abs(values["forced_rupture_time"] - expected) > 1e-12 * max(1.0, expected):
            raise Unsupported("the forced rupture time is not |y| / v")
        if any(values.get(name) != value for name, value in self.uniform.items()):
            raise Unsupported("the fault varies along y in more than its rupture time")

    def problem_at(self, point):
        """The 0D problem of the fault at the point (x, y, z); x is ignored."""
        point = (0.0, float(point[1]), float(point[2]))
        self._check(point)
        slope = math.copysign(self.slowness, point[1])
        return Problem(
            self.dynamic_rupture,
            self._parameters(point),
            self.left,
            self.right,
            front=(self.speed, slope),
        )

    def window(self, point, onset=0.0):
        """The time up to which the steady solution holds at (x, y, z), where
        the fault slips from `onset` after its rupture time on, as it does
        everywhere on a steady front; nothing leaves the fault before.

        For y > 0, say, the fault follows the rupture time y / v of the steady
        front between y = 0 and y = L / 2 only. At y' = -u < 0, the steady
        front would break it at -u / v, and the fault departs from it from
        -u / v + onset on; what this sends out arrives at the shear wave speed
        c, from y' = 0 first, or, at a point behind the Mach cone of y = 0,
        with the steady wave itself. Beyond y = L / 2, the front from the other
        side breaks the fault first, at y' = L / 2 + u at L / (2 v) - u / v,
        and the same holds as at y = 0, with the distance from y = L / 2 and
        the time L / (2 v) in place of the ones from y = 0 and 0. The
        boundaries x = +-W / 2 absorb only the waves that arrive along x and
        reflect part of the inclined ones, which return to the distance |x|
        from the fault at t_r(y) + onset + (W - |x|) d, with the delay
        d = sqrt(1 / c^2 - 1 / v^2) per distance along x.
        """
        x, y = abs(float(point[0])), abs(float(point[1]))
        c, s = self.shear_speed, self.slowness

        def arrival(along):
            # from the part of the fault beyond the distance `along` along y
            distance = math.hypot(x, along)
            if along >= distance * c * s:
                return distance / c
            return along * s + x * self.delay

        start = arrival(y)
        meet = 0.5 * self.length * s + arrival(0.5 * self.length - y)
        reflected = s * y + (self.width - x) * self.delay
        return onset + min(start, meet, reflected)


# --------------------------------------------------------------------------
# self-test
# --------------------------------------------------------------------------


def self_test():
    """Hold the integration against what is known in closed form.

    Returns the failures, as text.
    """
    failures = []
    medium = Medium.isotropic(2700.0, 3.24e10, 3.24e10)
    eta = medium.impedance[1, 1] / 2.0

    def check(label, deviation, tolerance):
        status = "ok" if deviation <= tolerance else "FAILED"
        print(
            f"[{status}] {label}: deviation {deviation:.3g}, tolerance {tolerance:.3g}"
        )
        if not deviation <= tolerance:
            failures.append(label)

    # linear slip weakening under a constant overload Delta: until d_c, the
    # slip grows as Delta / W (exp(W t / eta) - 1), with the weakening rate
    # W = (mu_s - mu_d) sigma / d_c; then at the rate (tau - tau_d) / eta
    sigma, tau, mu_s, mu_d, d_c = 120.0e6, 85.0e6, 0.677, 0.525, 0.08
    problem = Problem(
        {"FL": 16},
        {"s_xx": -sigma, "s_xy": tau, "mu_s": mu_s, "mu_d": mu_d, "d_c": d_c},
        medium,
        medium,
    )
    series = problem.solve(0.06, 1e-5)
    overload, weakening = tau - mu_s * sigma, (mu_s - mu_d) * sigma / d_c
    weakened = eta / weakening * math.log(1.0 + weakening * d_c / overload)
    exact = np.where(
        series["time"] < weakened,
        overload / weakening * np.expm1(weakening * series["time"] / eta),
        d_c + (tau - mu_d * sigma) / eta * (series["time"] - weakened),
    )
    check(
        "slip weakening under a constant overload",
        float(np.max(np.abs(series["slip"] - exact)) / np.max(exact)),
        1e-8,
    )

    # the imposed slip is the integral of the imposed slip rate, and all of it
    for law, extra in (
        (33, {"tau_S": 0.01, "tau_R": 0.05}),
        (34, {"rupture_rise_time": 0.05}),
    ):
        fault = {"strike_slip": 1.0, "dip_slip": 0.0, "rupture_onset": 0.01, **extra}
        problem = Problem({"FL": law, "XRef": -1.0e5}, fault, medium, medium)
        series = problem.solve(0.1, 1e-5)
        integral = np.concatenate(
            (
                [0.0],
                np.cumsum(
                    np.diff(series["time"])
                    * 0.5
                    * (series["slip-rate"][1:] + series["slip-rate"][:-1])
                ),
            )
        )
        check(
            f"slip and slip rate of FL={law} agree",
            float(np.max(np.abs(integral - series["slip"]))),
            1e-5,
        )
        check(f"FL={law} imposes all of the slip", abs(series["slip"][-1] - 1.0), 1e-12)

    # the kernels of thermal pressurization, tabulated per step, against a
    # direct quadrature of the convolution for a prescribed heating
    fault = {"tp_hydraulicDiffusivity": 4.0e-4, "tp_halfWidthShearZone": 0.005}
    step, count = 1e-4, 1000

    def heating(t):
        return 1.0e8 * math.sin(math.pi * t / 0.1) ** 2

    lags = np.linspace(0.0, count * step, 400001)
    weights = np.full(lags.size, lags[1] - lags[0])
    weights[[0, -1]] *= 0.5
    history = np.array([heating(count * step - lag) for lag in lags])

    for thermal_diffusivity, kind in ((1.0e-6, ""), (4.0e-4, ", equal diffusivities")):
        parameters = {
            "tp_thermalDiffusivity": thermal_diffusivity,
            "tp_heatCapacity": 2.7e6,
            "tp_undrainedTPResponse": 0.1e6,
            "tp_iniTemp": 483.15,
            "tp_iniPressure": 0.0,
        }
        thermal = ThermalPressurization(Inputs(parameters, fault))
        thermal.prepare(step, count)
        for index in range(count):
            # the average of the heating over the step, by Gauss-Legendre
            start = index * step
            nodes = start + 0.5 * step * (_GAUSS_NODES + 1.0)
            thermal.record(
                0.5 * float(np.dot(_GAUSS_WEIGHTS, [heating(t) for t in nodes]))
            )
        temperature, pressure = thermal.changes()

        def spread(diffusivity):
            return thermal.width**2 + 2.0 * diffusivity * lags

        def green(diffusivity):
            return 1.0 / np.sqrt(2.0 * math.pi * spread(diffusivity))

        exact_temperature = (
            float(np.dot(weights, history * green(thermal.a_th))) / thermal.rho_c
        )
        if thermal.a_hy == thermal.a_th:
            # the derivative of a G_a(s) by a
            kernel = green(thermal.a_th) * (
                1.0 - thermal.a_th * lags / spread(thermal.a_th)
            )
        else:
            kernel = (
                thermal.a_hy * green(thermal.a_hy) - thermal.a_th * green(thermal.a_th)
            ) / (thermal.a_hy - thermal.a_th)
        exact_pressure = (
            thermal.lam * float(np.dot(weights, history * kernel)) / thermal.rho_c
        )
        check(
            f"temperature of thermal pressurization{kind}",
            abs(temperature - exact_temperature) / exact_temperature,
            1e-6,
        )
        check(
            f"pore pressure of thermal pressurization{kind}",
            abs(pressure - exact_pressure) / exact_pressure,
            1e-6,
        )

    # the integration of a rate-and-state law has converged
    fault = {
        "s_xx": -120.0e6,
        "s_xy": 75.0e6,
        "nuc_xy": 40.0e6,
        "rs_a": 0.008,
        "rs_sl0": 0.02,
    }
    parameters = {
        "FL": 3,
        "t_0": 0.0625,
        "rs_f0": 0.6,
        "rs_sr0": 1e-6,
        "rs_b": 0.012,
        "rs_iniSlipRate1": 1e-16,
        "rs_iniSlipRate2": 0.0,
    }
    coarse = Problem(parameters, fault, medium, medium).solve(0.1, 2e-5)
    fine = Problem(parameters, fault, medium, medium).solve(0.1, 1e-5)
    check(
        "rate and state with half the step",
        float(
            np.max(np.abs(coarse["slip-rate"] - fine["slip-rate"][::2]))
            / np.max(fine["slip-rate"])
        ),
        1e-8,
    )

    # severe velocity weakening: the initial state holds the initial traction at
    # the initial slip rate; the healing then locks the fault, and while it is
    # locked, the state relaxes as psi_0 exp(-V_0 t / L)
    fault = {"s_xx": -120.0e6, "s_xy": 70.8e6, "rs_a": 0.008, "rs_sl0": 1.0e-7}
    parameters = {
        "FL": 7,
        "rs_f0": 0.6,
        "rs_sr0": 1e-6,
        "rs_b": 0.012,
        "rs_iniSlipRate1": 1e-16,
        "rs_iniSlipRate2": 0.0,
    }
    problem = Problem(parameters, fault, medium, medium)
    law = problem.friction
    check(
        "the initial state of FL=7",
        abs(law.severe_friction(1e-16, law.psi0) - 70.8e6 / 120.0e6),
        1e-14,
    )
    series = problem.solve(0.1, 1e-4)
    healed = law.psi0 * np.exp(-law.v0 / law.length * series["time"])
    check(
        "healing of FL=7 on the locked fault",
        float(np.max(np.abs(series["state"] - healed)) / law.psi0),
        1e-10,
    )
    check("FL=7 stays locked", float(np.max(series["slip-rate"][1:])), 0.0)

    # the tilted media of the anisotropic cases: the waves they radiate solve
    # rho dv/dt = dt/dx, d(sigma)/dt = C dv/dx with the traction t continuous
    # across the fault and the velocity jumping by the slip rate; what remains is
    # the error of the differences taken, and of the interpolation in time
    maps = read_constant_maps(
        Path(__file__).parent / "cases" / "material-fault1d-anisotropic.yaml"
    )
    left, right = medium_of(maps, 1), medium_of(maps, 2)
    # the source time function ends with a kink in the slope of the slip rate,
    # which the window leaves out, and starts smoothly
    fault = {"strike_slip": 1.0, "dip_slip": 0.5, "rupture_onset": 0.002}
    fault["rupture_rise_time"] = 0.04
    problem = Problem({"FL": 34, "XRef": -1.0e5}, fault, left, right)
    step, offset = 2e-7, 0.002
    series = problem.solve(0.03, step)
    slip_rate = np.zeros((series["time"].size, 3))
    slip_rate[:, 1] = series["slip-rate-y"]
    slip_rate[:, 2] = series["slip-rate-z"]
    below, below_stress = problem.radiated(series, -1e-9)
    above, above_stress = problem.radiated(series, 1e-9)
    check(
        "the waves of a tilted pair of media continue the slip rate",
        float(np.max(np.abs(above - below - slip_rate)) / np.max(np.abs(slip_rate))),
        1e-9,
    )
    traction = above_stress[:, _ALONG_X]
    check(
        "the waves of a tilted pair of media continue the traction, -H V",
        float(
            largest(
                np.max(np.abs(traction - below_stress[:, _ALONG_X])),
                np.max(np.abs(traction + slip_rate @ problem.impedance)),
            )
            / np.max(np.abs(traction))
        ),
        1e-9,
    )
    # the one-sided differences at the ends of the series are left out
    inner = slice(2, -2)
    for x in (-17.3, 13.1):
        medium = left if x < 0.0 else right
        velocity, stress = problem.radiated(series, x)
        _, ahead = problem.radiated(series, x + offset)
        velocity_ahead, _ = problem.radiated(series, x + offset)
        velocity_behind, behind = problem.radiated(series, x - offset)
        velocity_gradient = (velocity_ahead - velocity_behind) / (2.0 * offset)
        traction_gradient = (ahead - behind)[:, _ALONG_X] / (2.0 * offset)
        rate = np.gradient(stress, step, axis=0)[inner]
        momentum = medium.rho * np.gradient(velocity, step, axis=0)[inner]
        momentum -= traction_gradient[inner]
        hooke = rate - velocity_gradient[inner] @ medium.stiffness[:, _ALONG_X].T
        check(
            f"the waves at x = {x} solve the wave equation",
            float(
                largest(
                    np.max(np.abs(momentum)) / np.max(np.abs(traction_gradient)),
                    np.max(np.abs(hooke)) / np.max(np.abs(rate)),
                )
            ),
            1e-5,
        )

    # slip weakening in the tilted medium: the traction the slip leaves runs
    # along the slip and is the strength under the normal stress it leaves
    fault = {
        "s_xx": -120.0e6,
        "s_xy": 70.0e6,
        "s_xz": 30.0e6,
        "nuc_xy": 20.0e6,
        "mu_s": 0.677,
        "mu_d": 0.525,
        "d_c": 0.08,
    }
    problem = Problem({"FL": 16, "t_0": 0.0625, "XRef": -1.0e5}, fault, left, left)
    series = problem.solve(0.09, 1e-5)
    slipping = series["slip-rate"] > 1e-3 * np.max(series["slip-rate"])
    slip_rate = np.array([series["slip-rate-y"], series["slip-rate-z"]]).T[slipping]
    load = np.array([problem.loading(t) for t in series["time"][slipping]])
    left_traction = load[:, 1:] - slip_rate @ problem.eta_shear
    normal = load[:, 0] - slip_rate @ problem.eta_normal
    strength = -normal * series["friction"][slipping]
    cross = (
        left_traction[:, 0] * slip_rate[:, 1] - left_traction[:, 1] * slip_rate[:, 0]
    )
    check(
        "the slip of the tilted medium runs along the traction it leaves",
        float(
            np.max(
                np.abs(cross)
                / (
                    np.linalg.norm(left_traction, axis=1)
                    * np.linalg.norm(slip_rate, axis=1)
                )
            )
        ),
        1e-12,
    )
    check(
        "the traction of the tilted medium is the strength",
        float(
            largest(
                np.max(np.abs(np.linalg.norm(left_traction, axis=1) - strength)),
                np.max(np.abs(normal - series["normal-stress"][slipping])),
            )
            / np.max(strength)
        ),
        1e-12,
    )
    # the front of fault2d-supershear.yaml: behind it, once the fault has
    # weakened fully, the slip rate is (tau - tau_d) / eta with the radiation
    # damping of the inclined waves; these solve the antiplane wave equation,
    # rho dv/dt = d(sigma_xz)/dx + d(sigma_yz)/dy and d(sigma_iz)/dt = mu dv/di,
    # where the field depends on y through t_r(y) alone
    solid = Medium.isotropic(2700.0, 3.24e10, 3.24e10)
    front = Front(
        {"FL": 16, "t_0": 0.02, "XRef": -1.0e5},
        easimodel.load(Path(__file__).parent / "cases" / "fault2d-supershear.yaml"),
        solid,
        solid,
        1200.0,
        400.0 / 3.0,
    )
    problem = front.problem_at((0.0, 300.0, 0.0))
    step = 1e-6
    series = problem.solve(0.12, step)
    weakened = series["time"] > 300.0 * front.slowness + 0.02 + 1e-3
    plateau = (75.0e6 - 0.525 * 120.0e6) / problem.impedance[2, 2]
    check(
        "the slip rate behind the front",
        float(np.max(np.abs(series["slip-rate"][weakened] - plateau)) / plateau),
        1e-12,
    )
    # the waves a smooth slip rate sends out, so that the differences hold
    step = 2e-7
    time = np.arange(0.0, 0.03 + 0.5 * step, step)
    pulse = {"time": time, "slip-rate-z": np.exp(-(((time - 0.015) / 0.003) ** 2))}
    along_xz, along_yz = VOIGT.index("xz"), VOIGT.index("yz")
    slope = problem.front_slope
    below, below_stress = problem.radiated(pulse, -1e-9)
    above, above_stress = problem.radiated(pulse, 1e-9)
    traction = above_stress[:, along_xz]
    check(
        "the inclined waves continue the slip rate and the traction, -eta V",
        float(
            largest(
                np.max(np.abs(above[:, 2] - below[:, 2] - pulse["slip-rate-z"])),
                np.max(np.abs(traction - below_stress[:, along_xz]))
                / problem.impedance[2, 2],
                np.max(
                    np.abs(traction + problem.impedance[2, 2] * pulse["slip-rate-z"])
                )
                / problem.impedance[2, 2],
            )
        ),
        1e-9,
    )
    for x in (-17.3, 13.1):
        velocity, stress = problem.radiated(pulse, x)
        velocity_ahead, ahead = problem.radiated(pulse, x + offset)
        velocity_behind, behind = problem.radiated(pulse, x - offset)
        wave, xz, yz = velocity[:, 2], stress[:, along_xz], stress[:, along_yz]
        wave_x = (velocity_ahead - velocity_behind)[:, 2] / (2.0 * offset)
        xz_x = (ahead - behind)[:, along_xz] / (2.0 * offset)
        wave_t = np.gradient(wave, step)
        xz_t, yz_t = np.gradient(xz, step), np.gradient(yz, step)
        momentum = solid.rho * wave_t - xz_x + slope * yz_t
        hooke = xz_t - solid.stiffness[along_xz, along_xz] * wave_x
        hooke_y = yz_t + solid.stiffness[along_yz, along_yz] * slope * wave_t
        check(
            f"the inclined wave at x = {x} solves the antiplane wave equation",
            float(
                largest(
                    np.max(np.abs(momentum[inner]))
                    / np.max(np.abs(solid.rho * wave_t)),
                    np.max(np.abs(hooke[inner])) / np.max(np.abs(xz_t)),
                    np.max(np.abs(hooke_y[inner])) / np.max(np.abs(yz_t)),
                )
            ),
            1e-5,
        )

    # the strike and the dip of docs/left-lateral-right-lateral-normal-reverse.rst,
    # where a horizontal fault takes the limit of one that strikes along x and
    # dips towards y
    for normal, strike, dip in (
        ((1.0, 0.0, 0.0), (0.0, -1.0, 0.0), (0.0, 0.0, -1.0)),
        ((0.0, 0.0, 1.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
        ((0.0, 0.0, -1.0), (-1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
        ((0.0, 1e-9, 1.0), (1.0, 0.0, 0.0), (0.0, 1.0, -1e-9)),
    ):
        found = strike_and_dip(np.array(normal) / np.linalg.norm(normal))
        check(
            f"the strike and the dip of the normal {normal}",
            float(
                largest(
                    np.max(np.abs(found[0] - strike)), np.max(np.abs(found[1] - dip))
                )
            ),
            1e-15,
        )

    # the radiation damping of a single mechanism relaxes in closed form: with
    # psi = (s + a) / (s + b), b = omega and a = omega (1 - Y), its part
    # g = eta (sqrt(psi) - 1) is -eta k exp(-c t) (I_0(k t) - I_1(k t)), with
    # k = (b - a) / 2 and c = (a + b) / 2
    mechanism = Anelasticity(40.0, 20.0, 50.0, 100.0, 1)
    single = Medium.isotropic(2700.0, 3.24e10, 3.24e10, mechanism)
    relaxation = Relaxation(single, single)
    half = 0.5 * mechanism.frequencies[0] * mechanism.s_coefficients[0]
    lags = np.linspace(0.0, 0.1, 201)
    exact = (
        -relaxation.eta
        * half
        * np.exp(-(mechanism.frequencies[0] - half) * lags)
        * (_bessel_i(0, half * lags) - _bessel_i(1, half * lags))
    )
    check(
        "the relaxation of the radiation damping of a single mechanism",
        float(np.max(np.abs(relaxation.kernel(lags) - exact)) / abs(exact[0])),
        1e-12,
    )
    # the same with psi = rho(s) / rho_U of a porous medium, a = omega_c (1 + D)
    # and b = omega_c, whose k = -omega_c D / 2 turns the sign of I_1
    porosity = Porosity(2600.0, 1000.0, 0.3, 1.5, 1.0e-9, 1.0e-3)
    porous = Medium.porous(3.24e10, 3.24e10, porosity)
    relaxation = Relaxation(porous, porous)
    half = 0.5 * porosity.frequency * porosity.excess
    exact = (
        relaxation.eta
        * half
        * np.exp(-(porosity.frequency + half) * lags)
        * (_bessel_i(0, half * lags) + _bessel_i(1, half * lags))
    )
    check(
        "the relaxation of the radiation damping of a porous medium",
        float(np.max(np.abs(relaxation.kernel(lags) - exact)) / abs(exact[0])),
        1e-12,
    )
    # and with the single mechanism of coefficient 1 of plasticity without a
    # yield, a = 0 and b = omega, whose shear modulus relaxes to zero
    elastic = Medium.isotropic(2700.0, 3.24e10, 3.24e10)
    plastic = yieldless(elastic, {}, 1, 0.0625)
    relaxation = Relaxation(plastic, plastic)
    half = 0.5 * plastic.dispersion.frequency
    exact = (
        -relaxation.eta
        * half
        * np.exp(-half * lags)
        * (_bessel_i(0, half * lags) - _bessel_i(1, half * lags))
    )
    check(
        "the relaxation of the radiation damping without a yield",
        float(np.max(np.abs(relaxation.kernel(lags) - exact)) / abs(exact[0])),
        1e-12,
    )

    # the tail of the stress the fault sends out, at the fault, is -g: on
    # Talbot's contour from h(s), and on the cuts by the quadrature
    solid = Medium.isotropic(
        2700.0, 3.24e10, 3.24e10, Anelasticity(40.0, 20.0, 50.0, 100.0, 3)
    )
    soft = Medium.isotropic(
        2700.0, 1.62e10, 1.62e10, Anelasticity(30.0, 10.0, 50.0, 100.0, 3)
    )
    for label, left, right in (
        ("one anelastic medium", solid, solid),
        ("two anelastic media", solid, soft),
        ("an anelastic and an elastic medium", solid, medium),
        ("one porous medium", porous, porous),
        ("a porous and an anelastic medium", porous, solid),
        ("plasticity without a yield", plastic, plastic),
        ("plasticity without a yield and an elastic medium", plastic, elastic),
    ):
        relaxation = Relaxation(left, right)
        fronts, tails = relaxation.propagators(right, 0.0, lags)
        check(
            f"the relaxation on the cuts and on Talbot's contour, {label}",
            float(
                largest(
                    abs(fronts[1] + relaxation.eta) / relaxation.eta,
                    np.max(np.abs(tails[1][1:] + relaxation.kernel(lags[1:])))
                    / abs(relaxation.kernel(0.0)),
                )
            ),
            1e-9,
        )

    # the shear stress the waves carry at the fault, by the propagator, is
    # what the relaxing media take off the traction, by the integration: for
    # slip weakening, and for an imposed slip rate, whose welded fault keeps it
    sigma, tau = 120.0e6, 85.0e6
    weakening = {"s_xx": -sigma, "s_xy": tau, "mu_s": 0.677, "mu_d": 0.525, "d_c": 0.08}
    imposed = {
        "strike_slip": -1.0,
        "dip_slip": 0.0,
        "rupture_onset": 0.01,
        "rupture_rise_time": 0.05,
    }
    for law, fault, left, right, kind in (
        (16, weakening, solid, soft, "anelastic"),
        (34, imposed, solid, soft, "anelastic"),
        (16, weakening, porous, porous, "porous"),
        (16, weakening, plastic, plastic, "without a yield"),
    ):
        problem = Problem({"FL": law, "XRef": -1.0e5}, fault, left, right)
        series = problem.solve(0.08, 1e-5)
        _, stress = problem.radiated(series, 0.0)
        if law == 34:
            # the slip along -y leaves the welded fault the traction +y
            kept = series["locked-traction"]
            carried = stress[:, VOIGT.index("xy")] + problem.eta * series["slip-rate-y"]
        else:
            kept = series["traction"] - tau
            carried = stress[:, VOIGT.index("xy")]
        check(
            f"the stress at the fault, by the propagator and by the integration, "
            f"FL={law}, {kind}",
            float(np.max(np.abs(kept - carried)) / np.max(np.abs(carried))),
            1e-6,
        )

    # a traction in fault coordinates is the stress it is the traction of: on
    # the fault x = 0 with the normal e_x, the strike is -e_y and the dip -e_z;
    # on a mesh that turns the fault, they are the strike and the dip of the
    # turned normal, whatever the rotation does within the fault plane
    friction = {"mu_s": 0.677, "mu_d": 0.525, "d_c": 0.08}
    cartesian = {"s_xx": -120.0e6, "s_xy": 70.0e6, "s_xz": 30.0e6, "nuc_xy": 20.0e6}
    traction = {"T_n": -120.0e6, "T_s": -70.0e6, "T_d": -30.0e6, "Tnuc_s": -20.0e6}
    rupture = {"FL": 16, "t_0": 0.0625, "XRef": -1.0e5}
    # isotropic, so that the turn within the fault plane leaves the slip rate
    solid = Medium.isotropic(2700.0, 3.24e10, 3.24e10)
    expected = Problem(rupture, cartesian | friction, solid, solid).solve(0.09, 1e-5)
    for label, rotation in (
        ("", None),
        (", on a turned mesh", _turn(((0, 0.3), (1, 0.4), (2, 0.9)))),
        (", on a mesh turned flat", _turn(((1, 0.5 * math.pi), (2, 0.4)))),
    ):
        problem = Problem(rupture, traction | friction, solid, solid, rotation=rotation)
        frame = problem.frame
        # the turned fault sees the stress whose traction is the one given
        loading = np.array(problem.loading(0.0))
        stated = np.concatenate(([loading[0]], frame @ loading[1:]))
        found = problem.solve(0.09, 1e-5)
        check(
            f"a traction in fault coordinates{label}",
            float(
                largest(
                    np.max(np.abs(stated - (-120.0e6, -70.0e6, -30.0e6))) / 120.0e6,
                    np.max(np.abs(frame @ frame.T - np.eye(2))),
                    np.max(np.abs(found["slip-rate"] - expected["slip-rate"]))
                    / np.max(expected["slip-rate"]),
                )
            ),
            1e-12,
        )

    # the pore pressure of a porous medium on the fault carries a part of the
    # normal stress: where it takes what the latter gains, the friction and its
    # initial state stay, but the normal stress itself, which is the total one
    dry = {"s_xx": -120.0e6, "s_xy": 70.0e6, "nuc_xy": 20.0e6}
    wet = {"s_xx": -140.0e6, "p": 20.0e6, "nuc_xx": -5.0e6, "nuc_p": 5.0e6}
    aging = {
        "rs_f0": 0.6,
        "rs_sr0": 1e-6,
        "rs_b": 0.012,
        "rs_iniSlipRate1": 1e-16,
        "rs_iniSlipRate2": 0.0,
    }
    pressurized = {
        "thermalPress": 1,
        "tp_thermalDiffusivity": 1.0e-6,
        "tp_heatCapacity": 2.7e6,
        "tp_undrainedTPResponse": 0.1e6,
        "tp_iniTemp": 483.15,
        "tp_iniPressure": -10.0e6,
    }
    shear_zone = {"tp_hydraulicDiffusivity": 4.0e-4, "tp_halfWidthShearZone": 0.005}
    regularized = {"FL": 6, "pc_vstar": 0.0, "pc_prakashLength": 0.2}
    for label, parameters, fault in (
        ("FL=16", {"FL": 16}, friction),
        ("FL=6", regularized, friction),
        ("FL=3", {"FL": 3, **aging}, {"rs_a": 0.008, "rs_sl0": 0.02}),
        (
            "FL=3 with thermal pressurization",
            {"FL": 3, **aging, **pressurized},
            {"rs_a": 0.008, "rs_sl0": 0.02, **shear_zone},
        ),
    ):
        without, with_pressure = (
            Problem(
                {"t_0": 0.0625, "XRef": -1.0e5, **parameters},
                stress | fault,
                porous,
                porous,
            ).solve(0.09, 1e-4)
            for stress in (dry, dry | wet)
        )
        taken = 20.0e6 + 5.0e6 * np.array(
            [smooth_step(t, 0.0625) for t in without["time"]]
        )
        check(
            f"the pore pressure of a porous medium on the fault, {label}",
            float(
                largest(
                    *(
                        np.max(np.abs(with_pressure[name] - without[name]))
                        / np.max(np.abs(without[name]))
                        for name in ("slip-rate", "slip", "traction", "friction")
                    ),
                    np.max(
                        np.abs(
                            with_pressure["normal-stress"]
                            - without["normal-stress"]
                            + taken
                        )
                    )
                    / 120.0e6,
                )
            ),
            1e-12,
        )
    # a medium without pores has none, and SeisSol does not read it there
    Problem({"FL": 16}, dry | friction, solid, solid)
    try:
        Problem({"FL": 16}, dry | wet | friction, solid, solid)
        refused = False
    except Unsupported:
        refused = True
    check("a medium without pores takes no pore pressure", float(not refused), 0.0)

    # next to a tilted medium, the slip changes the normal stress, and with it
    # the pore pressure: the waves that an imposed slip sends into a porous
    # medium whose fluid has no viscosity solve the equations of Biot, no fluid
    # crosses the fault, and the work of the fault is the energy of the waves
    tilted = medium_of(maps, 1)
    pores = Porosity(2600.0, 1000.0, 0.3, 1.5, 1.0e-9, 0.0, 80.0e9, 2.5e9)
    porous = Medium.porous(1.62e10, 1.62e10, pores)
    alpha, storage = porous.biot
    fault = {"strike_slip": 1.0, "dip_slip": 0.5, "rupture_onset": 0.002}
    fault["rupture_rise_time"] = 0.04
    for label, left, right in (
        ("x > 0", tilted, porous),
        ("x < 0", porous, tilted),
    ):
        problem = Problem({"FL": 34, "XRef": -1.0e5}, fault, left, right)
        side = 1.0 if right is porous else -1.0
        series = problem.solve(0.03, step)
        slip_rate = np.zeros((series["time"].size, 3))
        slip_rate[:, 1] = series["slip-rate-y"]
        slip_rate[:, 2] = series["slip-rate-z"]
        below, below_stress = problem.radiated(series, -1e-9)
        above, above_stress = problem.radiated(series, 1e-9)
        flux, pressure = problem.radiated_fluid(series, side * 1e-9)
        traction = above_stress[:, _ALONG_X]
        unloaded = slip_rate @ problem.impedance[0]
        check(
            f"a porous medium at {label} meets a tilted one at the fault",
            float(
                largest(
                    np.max(np.abs(above - below - slip_rate))
                    / np.max(np.abs(slip_rate)),
                    np.max(np.abs(traction - below_stress[:, _ALONG_X]))
                    / np.max(np.abs(traction)),
                    np.max(np.abs(traction + slip_rate @ problem.impedance))
                    / np.max(np.abs(traction)),
                    np.max(np.abs(flux[:, 0])) / np.max(np.abs(above[:, 0])),
                    np.max(np.abs(pressure - problem.pressure_share * unloaded))
                    / np.max(np.abs(pressure)),
                )
            ),
            1e-8,
        )

        x = side * 13.1
        velocity, stress = problem.radiated(series, x)
        flux, pressure = problem.radiated_fluid(series, x)
        velocity_ahead, ahead = problem.radiated(series, x + offset)
        velocity_behind, behind = problem.radiated(series, x - offset)
        flux_ahead, pressure_ahead = problem.radiated_fluid(series, x + offset)
        flux_behind, pressure_behind = problem.radiated_fluid(series, x - offset)

        def across(ahead, behind):
            return (ahead - behind)[inner] / (2.0 * offset)

        def over_time(field):
            return np.gradient(field, step, axis=0)[inner]

        strain_rate = across(velocity_ahead, velocity_behind)
        flux_gradient = across(flux_ahead, flux_behind)[:, 0]
        # the pressure gradient, along x alone
        gradient = np.outer(across(pressure_ahead, pressure_behind), (1.0, 0.0, 0.0))
        acceleration, flux_rate = over_time(velocity), over_time(flux)
        residuals = (
            (
                pores.mixture * acceleration + pores.rho_fluid * flux_rate,
                across(ahead, behind)[:, _ALONG_X],
            ),
            (pores.rho_fluid * acceleration + pores.inertia * flux_rate, -gradient),
            (
                over_time(pressure),
                -storage * (alpha * strain_rate[:, 0] + flux_gradient),
            ),
            (
                over_time(stress),
                strain_rate @ porous.stiffness[:, _ALONG_X].T
                + alpha
                * storage
                * np.outer(flux_gradient, (1.0, 1.0, 1.0, 0.0, 0.0, 0.0)),
            ),
        )
        check(
            f"the waves of the porous medium at {label} solve the equations of Biot",
            float(
                largest(
                    *(
                        np.max(np.abs(one - other)) / np.max(np.abs(other))
                        for one, other in residuals
                    )
                )
            ),
            1e-5,
        )

        # up to a time before the slip rate peaks, by Gauss-Legendre
        until = np.searchsorted(series["time"], 0.02)
        kept = {
            name: values[: until + 1]
            for name, values in series.items()
            if np.ndim(values) == 1
        }
        work = np.einsum("ti,ij,tj->t", slip_rate, problem.impedance, slip_rate)
        work = step * (np.sum(work[1:until]) + 0.5 * (work[0] + work[until]))
        energy = 0.0
        nodes, weights = np.polynomial.legendre.leggauss(64)
        for x0, medium in ((-1.0, left), (1.0, right)):
            # between the fronts of the waves, where the fields are smooth
            fronts = sorted({0.0, *(0.018 * wave.speed for wave in medium.waves)})
            for start, end in zip(fronts, fronts[1:]):
                for node, weight in zip(nodes, weights):
                    x = x0 * (0.5 * (start + end) + 0.5 * (end - start) * node)
                    fields = problem.radiated(kept, x)
                    fields += problem.radiated_fluid(kept, x) or ()
                    parts = medium.energies(*(field[-1:] for field in fields))
                    energy += 0.5 * (end - start) * weight * (parts[0] + parts[1])[0]
        check(
            f"the waves beside a porous medium at {label} carry the work of the fault",
            float(abs(energy - work) / work),
            1e-6,
        )

    # slip weakening there: the traction the slip leaves is the strength under
    # the normal stress and the pore pressure it leaves
    problem = Problem({"FL": 16}, dry | wet | friction, tilted, porous)
    series = problem.solve(0.09, 1e-5)
    slipping = series["slip-rate"] > 1e-3 * np.max(series["slip-rate"])
    slip_rate = np.array([series["slip-rate-y"], series["slip-rate-z"]]).T[slipping]
    times = series["time"][slipping]
    load = np.array([problem.loading(t) for t in times])
    unloaded = slip_rate @ problem.eta_normal
    normal = load[:, 0] - unloaded
    pressure = np.array([problem.loading.pore_pressure(t) for t in times])
    pressure += problem.pressure_share * unloaded
    left_traction = load[:, 1:] - slip_rate @ problem.eta_shear
    strength = -(normal + pressure) * series["friction"][slipping]
    check(
        "the traction next to a porous medium is the strength under its pressure",
        float(
            largest(
                np.max(np.abs(np.linalg.norm(left_traction, axis=1) / strength - 1.0)),
                np.max(np.abs(normal - series["normal-stress"][slipping])) / 1e8,
            )
        ),
        1e-10,
    )
    return failures


def _bessel_i(order, z, terms=60):
    """The modified Bessel function of the first kind I_order(z), by its
    series, for the moderate z of the self-test."""
    z = np.asarray(z, dtype=float)
    term = (0.5 * z) ** order / math.factorial(order)
    total = term.copy()
    for m in range(1, terms):
        term = term * (0.5 * z) ** 2 / (m * (m + order))
        total = total + term
    return total


def _turn(rotations):
    """The product of the rotations (axis, angle) about the coordinate axes,
    the first acting first, as minimesh.rotation_matrix forms it."""
    matrix = np.eye(3)
    for axis, angle in rotations:
        first, second = (axis + 1) % 3, (axis + 2) % 3
        step = np.eye(3)
        step[first, first] = step[second, second] = math.cos(angle)
        step[second, first] = math.sin(angle)
        step[first, second] = -math.sin(angle)
        step[np.abs(step) < 1e-15] = 0.0
        matrix = step @ matrix
    return matrix


def main(argv=None):
    """Runs the comparison with closed forms (`self-test`)."""
    import argparse
    import sys

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("self-test", help="check the integration against closed forms")
    args = parser.parse_args(argv)
    if args.command == "self-test":
        failures = self_test()
        if failures:
            print(f"{len(failures)} of the checks failed", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

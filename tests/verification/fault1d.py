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

The P waves of a porous column that starts out with a pore pressure of its own
do not know of the slip, but the fault knows of them: they change its normal
stress and its pore pressure, which differs between its sides where the fault
holds the pore fluid back (see PorousColumn).

A fault that may open sends out P waves of its own while its two sides move
apart and back together (see FaultOpening).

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
* the nonlinear radiation damping is the traction that Barall and Harris (2023)
  add to the strength of the fault;
* thermal pressurization is the convolution of the frictional heating with the
  Green's function of the diffusion across a Gaussian shear zone, rather than a
  sum over wave numbers;
* the slip rate above which flashes of heat weaken the contacts of the fault
  falls with the temperature of the shear zone as Noda et al. (2009) state it;
* a fault that opens is a free surface on both sides of the gap, but for what its
  bond and the pore fluid in the gap still hold, and closes as soon as the gap
  has no width any more;
* the dilatancy is that of Segall and Rice (1995), whose porosity is a further
  unknown of the differential equation, and the pressure that it takes from the
  pore fluid a convolution with what the flow of the fluid leaves of it;
* the mechanisms of an anelastic medium are those of docs/attenuation.rst,
  fitted to the quality factors as Emmerich and Korn (1987) fit them;
* a porous medium follows the equations of Biot as de la Puente et al. (2008)
  pose them, and a fault that holds back the pore fluid lets through what the
  difference of the pore pressure drives through its conductance;
* the plasticity is the viscoplastic relaxation of Drucker-Prager of Wollherr
  et al. (2018), without the split of each step into an elastic one and the
  relaxation, which leaves its stresses by about dt / (2 T_v).

The delta pulse (FL=35), whose output is a single impulse, is not covered.
"""

import math
import re
from pathlib import Path

import easimodel
import numpy as np

# the slip rate above which a point counts as ruptured (docs/fault-output.rst)
RUPTURE_SLIP_RATE = 1e-3
# how often a fault may open and close within one step of the solution
TURNS_PER_STEP = 20


class Unsupported(ValueError):
    """The inputs pose a problem that this module does not solve."""


# --------------------------------------------------------------------------
# inputs
# --------------------------------------------------------------------------

_TAG = re.compile(r"!(\w+)")
_ENTRY = re.compile(r"^(\s*)(?:-\s+)?([A-Za-z_]\w*)\s*:\s*(.*)$")


def _number(text):
    """A number of an easi file; YAML writes infinity as .inf."""
    return math.inf if text.strip().lower() == ".inf" else float(text)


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
                maps.setdefault(group, {})[entry.group(2)] = _number(entry.group(3))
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
    Anelasticity or a Porosity.
    """

    def __init__(self, rho, stiffness, dispersion=None):
        self.rho = float(rho)
        self.dispersion = dispersion
        self.stiffness = np.array(stiffness, dtype=float)
        christoffel = self.stiffness[np.ix_(_ALONG_X, _ALONG_X)]
        # the Christoffel matrix of the waves along x, in the components x, y, z
        self.christoffel = christoffel
        values, vectors = np.linalg.eigh(christoffel)
        if values[0] <= 0.0:
            raise Unsupported("the medium carries no wave along x")
        self.speeds = np.sqrt(values / self.rho)
        self.polarizations = vectors
        self.impedance = vectors @ np.diag(self.rho * self.speeds) @ vectors.T
        self.admittance = vectors @ np.diag(1.0 / (self.rho * self.speeds)) @ vectors.T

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
        shear wave starts out with the density the pore fluid leaves it. Its
        P waves, which a fault that slips uniformly in it does not send out,
        are not those of the porous medium."""
        stiffness = cls.isotropic(porosity.unrelaxed, mu, lam).stiffness
        return cls(porosity.unrelaxed, stiffness, porosity)

    def is_isotropic(self):
        """Whether the stiffness is the one of an isotropic medium."""
        mu, lam = self.stiffness[3, 3], self.stiffness[0, 1]
        reference = Medium.isotropic(self.rho, mu, lam).stiffness
        return bool(
            np.max(np.abs(self.stiffness - reference))
            <= 1e-12 * np.max(np.abs(reference))
        )

    @property
    def shear_speed(self):
        """The speed of the slowest of the waves along x."""
        return float(self.speeds[0])


def medium_of(maps, group, attenuation=None):
    """The medium of a group: rho, and either mu and lambda or the 21 c_ij of an
    anisotropic medium. In a build with anelastic mechanisms, `attenuation`
    gives FreqCentral, FreqRatio and the number of mechanisms, and the quality
    factors Qp and Qs make the medium anelastic; the porosity and the rest of
    the parameters of SeisSol's porous medium make it porous."""
    values = dict(maps.get(None, {}))
    values.update(maps.get(group, {}))
    try:
        if "porosity" in values:
            porosity = Porosity(
                values["rho"],
                values["rho_fluid"],
                values["porosity"],
                values["tortuosity"],
                values["permeability"],
                values["viscosity"],
                values["bulk_solid"],
                values["bulk_fluid"],
            )
            return Medium.porous(values["mu"], values["lambda"], porosity)
        if "c11" in values:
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
    if medium.dispersion is not None or not medium.is_isotropic():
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
    frequency omega_c = nu / (kappa m) of Biot.

    The bulk moduli of the grains and of the pore fluid matter to the P waves
    only (see PorousColumn).
    """

    def __init__(
        self,
        rho_solid,
        rho_fluid,
        porosity,
        tortuosity,
        permeability,
        viscosity,
        bulk_solid=math.inf,
        bulk_fluid=math.inf,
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
        self.porosity = porosity
        self.bulk_solid, self.bulk_fluid = float(bulk_solid), float(bulk_fluid)
        # rho(s) maps the upper half-plane into the lower one
        self.upper = -1.0
        self.front_rate = 0.5 * self.excess * self.frequency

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


# --------------------------------------------------------------------------
# the P waves of porous media
# --------------------------------------------------------------------------


def in_series(conductances):
    """The hydraulic conductance of skins that lie on top of each other, by
    those of each, of which zero seals and an infinite one is none."""
    if any(conductance == 0.0 for conductance in conductances):
        return 0.0
    resistance = sum(1.0 / conductance for conductance in conductances)
    return 1.0 / resistance if resistance > 0.0 else math.inf


class PorousColumn:
    """The P waves that an initial pore pressure sends through a column of two
    porous media, with a fault at x = 0 between them that may hold back the
    pore fluid, and with outflow planes at its ends.

    Along x, the velocity v of the skeleton and w of the fluid relative to it,
    the stress sigma and the pore pressure p follow Biot's equations (see
    Porosity),

        R0 dV/dt + D V = dT/dx,    dT/dt = C dV/dx,

    with V = (v, w), T = (sigma, -p), and

        R0 = [[rho_bar, rho_f], [rho_f, m]],    D = diag(0, nu / kappa),
        C = [[lambda + 2 mu + alpha^2 M, alpha M], [alpha M, M]],

    where lambda and mu are the moduli of the skeleton and K its bulk modulus,
    alpha = 1 - K / K_s and M = K_s / (alpha - phi (1 - K_s / K_f)), with the
    bulk moduli K_s of the grains and K_f of the fluid. For the Laplace
    variable s and R(s) = R0 + D / s,

        V'' - (s K)^2 V = -C^-1 T0',    K(s) = (C^-1 R(s))^(1/2),

    with the initial traction T0 = (0, -p0). Where p0 is a polynomial in x, so
    is one solution, the sum of (s K)^(-2 j - 2) C^-1 T0^(2 j + 1) over j >= 0,
    to which the waves exp(-/+ s K x) A add, a fast and a slow one along the
    eigenvectors of K, with the traction -/+ Z exp(-/+ s K x) A of the
    impedance Z = C K. The column consists of layers with a polynomial p0 each.
    V and T are continuous from one to the next, but for the pore pressure at
    the fault, whose hydraulic conductance k lets the flow w = k (p(-0) - p(+0))
    through. The outflow planes absorb the waves of the impedance Z(oo) that
    the media have at once, with T = -/+ Z(oo) V, and reflect a part of those
    that have relaxed.

    The slip lies in the fault plane: it has no part in these waves.

    The solution on s = a + i omega is the Fourier transform of exp(-a t) times
    the one over the time t. A Fourier series over four times the duration
    inverts it, with a so large that next to nothing is left after that time.
    """

    # the frequencies of the series, and what is left after its period
    _FREQUENCIES = 1 << 14
    _REST = 1e-10

    def __init__(self, left, right, layers, conductance, end):
        """The column of the media `left` at x < 0 and `right` at x > 0, up to
        the time `end`. The `layers` follow each other along x, each given by
        its ends and the numpy.polynomial.Polynomial of its initial pore
        pressure; one of them ends at the fault, whose conductance is
        `conductance` (m / (Pa s))."""
        starts, ends, _ = zip(*layers)
        if starts[1:] != ends[:-1] or 0.0 not in starts[1:]:
            raise ValueError("the layers leave gaps, or the fault within one of them")
        period = 4.0 * end
        self._damping = -math.log(self._REST) / period
        self._step = 0.5 * period / self._FREQUENCIES
        self.times = self._step * np.arange(math.ceil(end / self._step) + 2)
        self._s = self._damping + 2j * math.pi / period * np.arange(
            self._FREQUENCIES + 1
        )
        # takes the traction to the size of the velocity
        self._scale = 1.0 / left.impedance[1, 1]
        sides = [self._side(medium) for medium in (left, right)]
        self.layers = [
            (start, end, pressure, sides[0 if end <= 0.0 else 1])
            for start, end, pressure in layers
        ]
        self._amplitudes = self._solve(conductance)

    def _side(self, medium):
        """What the waves of a medium need, see the class: its matrices, and
        per s the slownesses of the fast and the slow wave, the projectors on
        their eigenvectors, the impedance Z and (s K)^-2."""
        pores = medium.dispersion
        if not isinstance(pores, Porosity) or not math.isfinite(pores.bulk_solid):
            raise Unsupported("a pore pressure takes porous media on both sides")
        mu, lam = medium.stiffness[3, 3], medium.stiffness[0, 1]
        alpha = 1.0 - (lam + 2.0 / 3.0 * mu) / pores.bulk_solid
        storage = pores.bulk_solid / (
            alpha - pores.porosity * (1.0 - pores.bulk_solid / pores.bulk_fluid)
        )
        coupling = alpha * storage
        stiffness = np.array(
            [[lam + 2.0 * mu + alpha * coupling, coupling], [coupling, storage]]
        )
        inertia = np.array(
            [[pores.mixture, pores.rho_fluid], [pores.rho_fluid, pores.inertia]]
        )
        s = self._s[:, None, None]
        square = np.linalg.solve(stiffness, inertia + np.diag([0.0, pores.drag]) / s)
        half = 0.5 * np.trace(square, axis1=1, axis2=2)
        product = np.linalg.det(square)
        root = np.sqrt(half**2 - product)
        # the larger eigenvalue first, from which the smaller one follows without
        # a difference
        slow = half + np.where((root * half.conj()).real < 0.0, -root, root)
        fast = product / slow
        gap = (slow - fast)[:, None, None]
        waves = [
            (np.sqrt(fast), (slow[:, None, None] * np.eye(2) - square) / gap),
            (np.sqrt(slow), (square - fast[:, None, None] * np.eye(2)) / gap),
        ]
        slowness = sum(value[:, None, None] * projector for value, projector in waves)
        # the root of a matrix of two rows with positive eigenvalues
        at_once = np.linalg.solve(stiffness, inertia)
        root = math.sqrt(np.linalg.det(at_once))
        at_once = (at_once + root * np.eye(2)) / math.sqrt(
            np.trace(at_once) + 2.0 * root
        )
        return {
            "moduli": (lam, mu),
            "alpha": alpha,
            "storage": storage,
            "stiffness": stiffness,
            "inertia": inertia,
            "drag": pores.drag,
            # the stress along y and z that the strains of V' leave
            "across": np.array([lam + alpha * coupling, coupling]),
            "waves": waves,
            "impedance": stiffness @ slowness,
            "impedance-at-once": stiffness @ at_once,
            "inverse": np.linalg.inv(square) / s**2,
        }

    def _state(self, index, x):
        """V and the change of T since the start, the latter scaled, at `x` in
        the layer `index`: the matrix by which the amplitudes of its waves make
        them, of those from its start and of those from its end, and what the
        polynomial adds."""
        start, end, pressure, side = self.layers[index]
        parts = []
        for sign, distance in ((-1.0, x - start), (1.0, end - x)):
            decay = sum(
                np.exp(-self._s * slowness * distance)[:, None, None] * projector
                for slowness, projector in side["waves"]
            )
            traction = sign * self._scale * side["impedance"] @ decay
            parts.append(np.concatenate((decay, traction), axis=1))
        velocity = np.zeros((self._s.size, 2), dtype=complex)
        slope = np.zeros((self._s.size, 2), dtype=complex)
        operator = side["inverse"] @ np.linalg.inv(side["stiffness"])
        for order in range(1, pressure.degree() + 1, 2):
            # T0 = (0, -p0)
            velocity -= operator[:, :, 1] * pressure.deriv(order)(x)
            slope -= operator[:, :, 1] * pressure.deriv(order + 1)(x)
            operator = side["inverse"] @ operator
        change = self._scale * slope @ side["stiffness"].T / self._s[:, None]
        return np.concatenate(parts, axis=2), np.concatenate((velocity, change), axis=1)

    def _solve(self, conductance):
        """The amplitudes of the waves of all layers, per s."""
        last = len(self.layers) - 1
        # conditions that rows of (V, T) meet: per condition, the sum over ends
        # of layers of a matrix times (V, T) there is zero
        absorbed = [
            self._scale * self.layers[index][3]["impedance-at-once"]
            for index in (0, last)
        ]
        conditions = [[(0, 0, np.hstack((-absorbed[0], np.eye(2))))]]
        for index in range(last):
            before, after = np.eye(4), -np.eye(4)
            if self.layers[index][1] == 0.0:
                # w / k + p(+0) - p(-0) = 0, times what keeps it finite
                share = 0.0
                if conductance > 0.0:
                    share = 1.0 / (1.0 + self._scale / conductance)
                before[3] = (0.0, 1.0 - share, 0.0, share)
                after[3] = (0.0, 0.0, 0.0, -share)
            conditions.append([(index, 1, before), (index + 1, 0, after)])
        conditions.append([(last, 1, np.hstack((absorbed[1], np.eye(2))))])

        size = 4 * (last + 1)
        matrix = np.zeros((self._s.size, size, size), dtype=complex)
        known = np.zeros((self._s.size, size), dtype=complex)
        row = 0
        for condition in conditions:
            rows = slice(row, row + condition[0][2].shape[0])
            for index, end, factor in condition:
                x = self.layers[index][end]
                by_waves, rest = self._state(index, x)
                rest[:, 3] -= self._scale * self.layers[index][2](x) / self._s
                matrix[:, rows, 4 * index : 4 * index + 4] += factor @ by_waves
                known[:, rows] -= rest @ factor.T
            row = rows.stop
        return np.linalg.solve(matrix, known[:, :, None])

    def _layer(self, x, side=1):
        """The index of a layer that holds `x`, at the fault the one on `side`."""
        return next(
            index
            for index, (start, end, _, _) in enumerate(self.layers)
            if start <= x <= end and (x != 0.0 or (end <= 0.0) == (side < 0))
        )

    def fields(self, x, side=1):
        """What the receivers record at the distance `x` from the fault at the
        `times`: the velocity v along x and w as "velocity" and "filtration",
        the stress along x and across it as "stress" and "stress-across", and
        the pore pressure as "pressure". At the fault, `side` is that of the
        sign."""
        index = self._layer(x, side)
        by_waves, rest = self._state(index, x)
        amplitudes = self._amplitudes[:, 4 * index : 4 * index + 4]
        transform = (by_waves @ amplitudes)[:, :, 0] + rest
        values = np.fft.irfft(transform, 2 * self._FREQUENCIES, axis=0)
        values = values[: self.times.size] / self._step
        values *= np.exp(self._damping * self.times)[:, None]
        change = values[:, 2:] / self._scale
        _, _, pressure, medium = self.layers[index]
        strain = change @ np.linalg.inv(medium["stiffness"])
        return {
            "velocity": values[:, 0],
            "filtration": values[:, 1],
            "stress": change[:, 0],
            "stress-across": strain @ medium["across"],
            "pressure": pressure(x) - change[:, 1],
        }

    def energies(self, x):
        """The densities of the energies of docs/energy-output.rst at the
        distance `x` at the `times`: the "kinetic" energy
        (rho_bar v^2 + 2 rho_f v w + m w^2) / 2, the "strain" energy of the
        skeleton under the stress sigma + alpha p, with p^2 / (2 M) of the
        pores, what Darcy's friction dissipates as "dissipation-rate", and the
        "momentum" rho_bar v + rho_f w along x."""
        medium = self.layers[self._layer(x)][3]
        fields = self.fields(x)
        velocity = np.column_stack((fields["velocity"], fields["filtration"]))
        pressure = fields["pressure"]
        lam, mu = medium["moduli"]
        stress = fields["stress"] + medium["alpha"] * pressure
        across = fields["stress-across"] + medium["alpha"] * pressure
        squares = stress**2 + 2.0 * across**2
        trace = stress + 2.0 * across
        skeleton = squares - lam / (3.0 * lam + 2.0 * mu) * trace**2
        momentum = velocity @ medium["inertia"]
        return {
            "kinetic": 0.5 * np.sum(velocity * momentum, axis=1),
            "strain": skeleton / (4.0 * mu) + pressure**2 / (2.0 * medium["storage"]),
            "dissipation-rate": medium["drag"] * fields["filtration"] ** 2,
            "momentum": momentum[:, 0],
        }


def initial_pore_pressure(model, extent):
    """The layers of a PorousColumn between the ends `extent`, from the easi
    model `model` of an initial state (see easimodel): a pore pressure that
    varies along x only, as a polynomial between the planes at which the model
    has another component."""
    planes = {float(extent[0]), 0.0, float(extent[1])}
    planes.update(
        plane for plane in easimodel.planes(model, "x") if extent[0] < plane < extent[1]
    )
    planes = sorted(planes)
    layers = []
    for start, end in zip(planes[:-1], planes[1:]):
        middle, half = 0.5 * (start + end), 0.5 * (end - start)
        nodes = middle + half * np.polynomial.chebyshev.chebpts1(9)
        others = middle + half * np.linspace(-0.99, 0.99, 25)
        values = {}
        for x in np.concatenate((nodes, others)):
            states = [
                easimodel.evaluate_at(model, (x, y, z))
                for y, z in ((0.0, 0.0), (-7.1, 23.9))
            ]
            if any(state is None for state in states) or states[0] != states[1]:
                raise Unsupported("the initial state is not one along x only")
            if any(value != 0.0 for name, value in states[0].items() if name != "p"):
                raise Unsupported("the initial state is more than a pore pressure")
            values[x] = states[0]["p"]
        pressure = np.polynomial.Polynomial.fit(
            nodes, [values[x] for x in nodes], 8, domain=(start, end)
        )
        largest_value = max(abs(value) for value in values.values())
        pressure = pressure.trim(1e-12 * largest_value)
        if any(abs(pressure(x) - values[x]) > 1e-10 * largest_value for x in others):
            raise Unsupported(
                "the initial pore pressure is no polynomial between planes"
            )
        layers.append((start, end, pressure))
    return layers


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

    def choice(self, name, *choices):
        """The one of `choices` that the parameter file names, by default the
        first."""
        chosen = (
            str(self.parameters.get(name.lower(), choices[0])).strip("'\" ").lower()
        )
        if chosen not in choices:
            raise Unsupported(f"{name} = {chosen!r} is not supported")
        return chosen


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
    p and nuc_p, which takes a part of the normal stress off the friction. The
    P waves of a PorousColumn `column` add their normal stress and their pore
    pressure; where the latter differs between the sides of the fault, the
    friction takes the mean of both or the larger one, as strengthPorePressure
    states.
    """

    # the names of a traction in fault coordinates, by the prefix of the
    # stress it replaces, with those SeisSol takes in their stead
    _TRACTIONS = {"s_": (("T_n", "Pn0"), ("T_s", "Ts0"), ("T_d", "Td0"))}

    def __init__(self, inputs, frame, column=None):
        self._frame = frame
        self.waves = None
        rule = inputs.choice("strengthPorePressure", "mean", "maximum")
        if column is not None:
            left, right = (column.fields(0.0, side) for side in (-1, 1))
            pressures = left["pressure"], right["pressure"]
            pressure = 0.5 * (pressures[0] + pressures[1])
            if rule == "maximum":
                pressure = np.maximum(*pressures)
            self.waves = column.times, left["stress"], pressure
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
        if self.waves is not None:
            times, stress, _ = self.waves
            normal += float(np.interp(t, times, stress))
        return normal, along_y, along_z

    def pore_pressure(self, t):
        """The pore pressure of the porous medium that the friction takes."""
        pressure = self.initial_pressure
        for value, (_, onset, rise) in zip(self.source_pressures, self.sources):
            pressure += smooth_step(t - onset, rise) * value
        if self.waves is not None:
            times, _, of_waves = self.waves
            pressure += float(np.interp(t, times, of_waves))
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
    """The derivative of _arsinh_exp, without overflow at either end."""
    if log_z < 0.0:
        z = math.exp(log_z)
        return z / math.sqrt(1.0 + z * z)
    return 1.0 / math.sqrt(1.0 + math.exp(-2.0 * min(log_z, 350.0)))


class NonlinearDamping:
    """The nonlinear radiation damping of Barall and Harris (2023).

    A slip rate V adds the traction

        tau_damp(V) = C_r ((1 + (V / V_0)^n)^(1 / n) - 1)

    to the strength of the fault, which vanishes far below V_0 and grows as
    C_r (V / V_0 - 1) far above it. It bounds the slip rate where the elastic
    waves alone would let it grow with the stress drop.
    """

    def __init__(self, inputs):
        self.stress = inputs.get("nrd_stress")
        self.scale = inputs.get("nrd_slipRate")
        self.exponent = inputs.get("nrd_exponent")

    def traction(self, rate):
        """tau_damp at the slip rate `rate` > 0, and its derivative by it."""
        n = self.exponent
        ratio = rate / self.scale
        if ratio <= 1.0:
            power = ratio**n
            value = math.expm1(math.log1p(power) / n)
            slope = ratio ** (n - 1.0) * (1.0 + power) ** (1.0 / n - 1.0)
        else:
            # the power of V / V_0 might overflow, that of its inverse does not
            power = ratio**-n
            value = ratio * (1.0 + power) ** (1.0 / n) - 1.0
            slope = (1.0 + power) ** (1.0 / n - 1.0)
        return self.stress * value, self.stress / self.scale * slope

    def slip_rate(self, excess, divisor):
        """Solve divisor V + tau_damp(V) = excess for V; 0 if excess <= 0. The
        left side grows with V, from 0, so that the root lies between 0 and
        excess / divisor; Newton, and a bisection where that leaves the
        bracket."""
        if excess <= 0.0:
            return 0.0
        lower, upper = 0.0, excess / divisor
        rate = 0.5 * upper
        for _ in range(200):
            damping, slope = self.traction(rate)
            residual = divisor * rate + damping - excess
            if residual > 0.0:
                upper = rate
            else:
                lower = rate
            candidate = rate - residual / (divisor + slope)
            if not lower < candidate < upper:
                candidate = 0.5 * (lower + upper)
            if abs(candidate - rate) <= 1e-15 * rate:
                return candidate
            rate = candidate
        return rate


class PrakashClifton:
    """The regularization after Prakash and Clifton (prakashClifton=1, which
    FL=6 implies): a quantity q of the fault follows the value q_0 that the
    friction law has for it,

        dq/dt = -(|V| + v*) / L (q - q_0),

    over the slip L, or at rest within the time L / v*. This is the form that
    Cochard and Rice (2000) use for faults between different media. With slip
    weakening, q is the strength, and with rate and state the normal stress
    that the friction coefficient acts on; that of the state and of the slip
    rate, whose direct effect makes the problem of rate and state well-posed,
    stays as it is.
    """

    def __init__(self, inputs):
        self.v_star = inputs.get("pc_vstar", "v_star")
        self.length = inputs.get("pc_prakashLength", "L")

    def change(self, rate, value, target):
        """dq/dt at the slip rate `rate`, for the value q and its target q_0."""
        return -(rate + self.v_star) / self.length * (value - target)


class RoughnessDrag:
    """The drag of the roughness that the mesh of a fault does not resolve
    (roughnessDrag=1), after Fang and Dunham (2013): a traction against the
    slip D of the magnitude min(k |D|, limit), which the fault carries in
    addition to its strength. It does not heat the shear zone.
    """

    def __init__(self, inputs):
        self.stiffness = inputs.get("drag_stiffness")
        self.limit = inputs.get("drag_limit", default=math.inf)

    def __call__(self, slip):
        size = math.hypot(*slip)
        if size == 0.0:
            return np.zeros(2)
        return min(self.stiffness * size, self.limit) / size * np.array(slip)


class FaultOpening:
    """The gap between the two sides of a fault that may open (faultOpening=1).

    Its width g grows by the opening rate W, the jump of the velocity along the
    normal of the fault. Where the two sides touch, g = W = 0, and the normal
    stress is at most the tension S that their bond takes. Where they do not, it
    is S + min(p g / w, p): the pore fluid that fills the gap, with the pressure
    it had at the start, loses the pressure p (gap_pressureLoss) on the way to a
    gap of the width w (gap_pressureLossWidth), and none if they are not given.

    The bond is S = T max(0, 1 - (D + G) / delta), with the tensile strength T
    (tensile_strength), the slip D, all the opening G there has been, and the
    distance delta (tensile_dc), by default the one over which the friction
    weakens. A forced rupture time breaks it as it weakens the friction.
    """

    def __init__(self, inputs, distance, forced):
        self.strength = inputs.get("tensile_strength", default=0.0)
        self.distance = inputs.get("tensile_dc", default=distance)
        self.loss = inputs.get("gap_pressureLoss", default=0.0)
        self.width = inputs.get("gap_pressureLossWidth", default=1.0)
        self.forced = forced

    def bond(self, t, moved):
        """The share of the bond that is left at the time t, after the slip and
        the opening `moved` together."""
        return max(0.0, min(1.0 - moved / self.distance, 1.0 - self.forced(t)))

    def tension(self, bond, gap):
        """The normal stress at a gap of the width `gap`."""
        return self.strength * bond + min(self.loss * gap / self.width, self.loss)


class ViscousFlow:
    """The flow of the shear zone (viscousFlow=1), after Shimamoto and Noda
    (2014) in its steady state: with the strength S_f of the friction, the
    fault has the strength

        S = S_v tanh(S_f / S_v),   S_v = S_r (V / V_r)^(1 / n),

    the smaller one of the two where they are far apart.
    """

    def __init__(self, inputs):
        self.stress = inputs.get("flow_stress")
        self.exponent = inputs.get("flow_exponent", default=1.0)
        self.reference = inputs.get("flow_referenceSlipRate")

    def flow_strength(self, rate):
        """S_v at the slip rate `rate` > 0."""
        return self.stress * (rate / self.reference) ** (1.0 / self.exponent)

    def limit(self, rate, strength, slope):
        """What the flow leaves of the strength `strength` of the friction at
        the slip rate `rate`, and of its derivative `slope` by ln V."""
        flowing = self.flow_strength(rate)
        if flowing == 0.0:
            return 0.0, 0.0
        ratio = strength / flowing
        share = math.tanh(ratio)
        rest = 1.0 - share * share
        growth = flowing / self.exponent
        return flowing * share, rest * slope + growth * (share - ratio * rest)

    def initial_strength(self, rate, traction, steady):
        """The strength of the friction that the fault starts with at the slip
        rate `rate` under `traction`, if it is `steady` in the steady state at
        this slip rate. Where the flow is weaker than that, the friction starts
        in the steady state. Else, the two carry the traction together, up to a
        friction as strong as the flow or as the traction."""
        flowing = self.flow_strength(rate)
        if steady >= flowing:
            return steady
        if math.isinf(flowing):
            return traction
        if traction >= flowing:
            return traction
        return min(flowing * math.atanh(traction / flowing), flowing)


class SlipWeakening:
    """Linear slip weakening (FL=16) and its TP proxy (FL=1058), optionally
    with a NonlinearDamping and with the regularization PrakashClifton, and,
    but for the proxy, with thermal pressurization.

    The strength is -C - min(0, sigma) mu, with mu a function of the
    accumulated slip S, and of the time where a forced rupture time is given,
    and sigma the normal stress sigma_n, or with thermal pressurization the
    effective one, sigma_n + p. The friction coefficient does not depend on the
    slip rate, so the slip rate is explicit: with the normal stress sigma - k V
    of a slip rate V, V = max(0, tau - strength(sigma)) / (eta + mu k), for the
    traction tau and the radiation damping eta along the slip; a nonlinear
    damping adds its traction to (eta + mu k) V. With the regularization, the
    strength is a state of the fault, which does not follow the slip rate at
    once: V = max(0, tau - strength) / eta.

    All of the strength heats the shear zone of thermal pressurization, the
    cohesion included, but not the nonlinear damping, which stands for the
    dissipation in the rock beside it.

    Where the fault `opens` (see FaultOpening), it weakens with the opening as
    with the slip. Under a tension that the bond takes, it holds its cohesion; at
    a gap, only the share of it that the bond has left.
    """

    def __init__(self, law, inputs, damping=None, regularization=None, opens=False):
        self.law = law
        self.opens = opens
        self.damping = damping
        self.regularization = regularization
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
        # the initial pore pressure as SeisSol states it, -p_0
        self.pore_pressure = 0.0
        if int(inputs.get("thermalPress", default=0)):
            self.pore_pressure = inputs.get("tp_iniPressure", "iniPressure")

    def initial_state(self, loading):
        """The slip along both directions and the accumulated slip, all zero, and the
        strength if it is regularized."""
        state = [0.0, 0.0, 0.0]
        if self.regularization is not None:
            normal = loading(0.0)[0] + loading.pore_pressure(0.0) - self.pore_pressure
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
        weakening = max(min(slip / self.d_c, 1.0), self.forced_share(t))
        return self.mu_s - (self.mu_s - self.mu_d) * weakening

    def forced_share(self, t):
        """How far the forced rupture has weakened the fault at the time t."""
        if self.forced is None:
            return 0.0
        time, rise = self.forced
        if rise > 0.0:
            return min(max((t - time) / rise, 0.0), 1.0)
        return 1.0 if t >= time else 0.0

    def evaluate(
        self, t, state, normal, shear, eta, pressure, coupling=0.0, warming=0.0
    ):
        """What the fault does at the time `t`: its outputs, and the rate of the state
        after the slip. `shear` is the shear traction of a locked fault, `eta` the
        impedance that the slip rate meets, `coupling` how strongly the slip changes the
        normal stress, and `warming` how much warmer the shear zone is than at the
        start (K)."""
        friction = self.friction(t, state)
        effective = normal + pressure
        if self.regularization is not None:
            strength, divisor = state[3], eta
        else:
            strength = self.strength(t, state, effective)
            # the strength grows by mu k V as the slip rate clamps the fault
            divisor = eta + (friction * coupling if effective < 0.0 else 0.0)
            if self.opens:
                # whether the slip leaves a compression at all, not only whether
                # there was one before it
                free = max(0.0, shear + self.cohesion) / eta
                if effective - coupling * free >= 0.0:
                    strength, divisor = -self.cohesion, eta
                else:
                    strength = -self.cohesion - effective * friction
                    divisor = eta + friction * coupling
            if divisor <= 0.0:
                raise Unsupported("the fault loses its strength faster than it slips")
        if self.damping is None:
            rate = max(0.0, shear - strength) / divisor
        else:
            rate = self.damping.slip_rate(shear - strength, divisor)
        slipping = effective - coupling * rate
        if not self.opens and (slipping < 0.0) != (effective < 0.0):
            raise Unsupported("the slip rate opens or closes the fault")
        result = {
            "slip-rate": rate,
            "friction": friction,
            "traction": shear - eta * rate,
            "normal-stress": normal - coupling * rate,
            "heating": (strength + (divisor - eta) * rate) * rate,
        }
        extra = []
        if self.regularization is not None:
            strength = self.strength(t, state, slipping)
            extra.append(self.regularization.change(rate, state[3], strength))
        return result, extra

    def held(self):
        """The shear traction that the bond of the two sides takes at first."""
        return -self.cohesion

    def across_gap(self, t, state, rate, opening_rate, warming):
        """The friction coefficient of a fault that slips at `rate` across a gap
        and opens at `opening_rate`, the rates of its own state, and what else
        there is to state."""
        return self.friction(t, state), [], {}

    def weakened(self, series):
        """When the fault weakened fully: the accumulated slip reaches d_c, or
        what it has slipped and opened together."""
        moved = series["accumulated-slip"] + series.get("accumulated-opening", 0.0)
        return _first_crossing(series["time"], moved, self.d_c)


class RateAndState:
    """The rate-and-state laws FL=3 (aging), FL=4 (slip), FL=7 (severe
    velocity weakening) and FL=103 (fast velocity weakening), optionally with
    thermal pressurization, and with the regularization PrakashClifton or the
    ViscousFlow of the shear zone.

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
    locked there. With the regularization, the friction coefficient acts on a
    state of the fault, which relaxes towards max(0, sigma_eff + k V), in the
    place of sigma_eff + k V. With the flow, the strength on the right hand side
    is what that leaves of it; it vanishes with the slip rate, so that the fault
    is never locked.

    FL=103 weakens above the slip rate V_w, as the contacts of the fault heat up
    in flashes, to the temperature T_w=rs_weakeningTemp that weakens them. If it
    is given, V_w falls while the shear zone of thermal pressurization warms up
    from T_0 to T (Rice, 2006; Noda et al., 2009, eq. 4):
    V_w(T) = V_w(T_0) ((T_w - T) / (T_w - T_0))^2, and zero from T_w on. The
    friction falls to mu_w as (V_w / V)^p, with p=rs_weakeningExponent: 1, or
    1/2 for contacts that melt.

    Where the fault `opens` (see FaultOpening), it slips without friction as long
    as it is under no compression, and the opening rate changes the state as the
    slip rate does.
    """

    def __init__(
        self, law, inputs, loading, regularization=None, flow=None, opens=False
    ):
        self.law = law
        self.opens = opens
        self.regularization = regularization
        self.flow = flow
        self.a = inputs.get("rs_a")
        self.b = inputs.get("rs_b", "RS_b")
        self.length = inputs.get("rs_sl0", "RS_sl0")
        self.v0 = inputs.get("rs_sr0")
        self.f0 = inputs.get("rs_f0", "RS_f0")
        if law == 103:
            self.mu_w = inputs.get("rs_muw", "RS_muw", "mu_w")
            self.v_w = inputs.get("rs_srW")
            self.exponent = inputs.get("rs_weakeningExponent", default=1.0)
            # T_w - T_0
            self.flash_range = math.inf
            if inputs.has("rs_weakeningTemp"):
                self.flash_range = inputs.get("rs_weakeningTemp") - inputs.get(
                    "tp_iniTemp", "iniTemp"
                )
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
        self.normal0 = -normal
        traction = math.hypot(along_y, along_z)
        if flow is not None:
            traction = flow.initial_strength(
                initial_rate, traction, -normal * self.steady_friction(initial_rate)
            )
        friction = traction / -normal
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

    def steady_friction(self, rate):
        """The friction coefficient of a fault that has been slipping at `rate`
        for long, far below V_w for FL=103."""
        if self.law == 7:
            return self.f0 + (self.a - self.b) * rate / (rate + self.v0)
        return max(0.0, self.f0 + (self.a - self.b) * math.log(rate / self.v0))

    def initial_state(self, loading):
        """The slip along both directions and the accumulated slip, all zero, the state
        variable, and the normal stress, positive in compression, if it is
        regularized."""
        state = [0.0, 0.0, 0.0, self.psi0]
        if self.regularization is not None:
            state.append(max(0.0, self.normal0))
        return state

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
        in log V, or with what the flow leaves of the right hand side; 0 where
        no slip rate solves it."""
        if shear <= 0.0:
            return 0.0
        if sigma + coupling * shear / eta <= 0.0:
            if self.opens:
                return shear / eta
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
            strength = normal * value
            growth = normal * slope + coupling * value * rate
            if self.flow is not None:
                strength, growth = self.flow.limit(rate, strength, growth)
            return strength + eta * rate - shear, growth + eta * rate

        # a slip rate below exp(-700) is none: the numbers end there
        upper = math.log(shear / eta)
        lower = upper - 1.0
        while lower > -700.0 and residual(lower)[0] > 0.0:
            lower -= 2.0 * (upper - lower)
        if lower <= -700.0:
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

    def weakening_rate(self, warming):
        """The slip rate V_w of FL=103 above which the fault weakens, with the
        shear zone warmer by `warming` (K) than at the start."""
        return self.v_w * max(0.0, 1.0 - warming / self.flash_range) ** 2

    def state_rate(self, rate, psi, warming=0.0):
        """The rate of the state variable."""
        if self.law == 3:
            return 1.0 - rate * psi / self.length
        if self.law == 7:
            return rate - self.v0 / self.length * psi
        if self.law == 4:
            product = rate * psi / self.length
            return -product * math.log(product) if product > 0.0 else 0.0
        # FL=103
        if rate == 0.0:
            return 0.0
        ratio = rate / self.v0
        f_lv = self.f0 - (self.b - self.a) * math.log(ratio)
        # (1 + (V / V_w)^(8 p))^(-1/8), which is zero where V_w is
        v_w = self.weakening_rate(warming)
        power = 8.0 * self.exponent
        share = v_w**self.exponent / (v_w**power + rate**power) ** 0.125
        mu_ss = self.mu_w + (f_lv - self.mu_w) * share
        psi_ss = self.a * (math.log(2.0) - math.log(ratio) + _log_sinh(mu_ss / self.a))
        return -rate / self.length * (psi - psi_ss)

    def evaluate(
        self, t, state, normal, shear, eta, pressure, coupling=0.0, warming=0.0
    ):
        """What the fault does at the time `t`, as SlipWeakening.evaluate."""
        sigma = -(normal + pressure)
        psi = state[3]
        if self.regularization is None:
            if sigma <= 0.0 and not self.opens:
                raise Unsupported("the effective normal stress is not compressive")
            rate = self.slip_rate(shear, sigma, psi, eta, coupling)
            pressing = sigma + coupling * rate
        else:
            pressing = state[4]
            rate = self.slip_rate(shear, pressing, psi, eta)
        traction = shear - eta * rate
        if self.opens and pressing <= 0.0:
            friction = self.own_friction(rate, psi)
        elif self.law == 7 and self.flow is None:
            # where the fault is locked, the friction exceeds the traction
            friction = self.severe_friction(rate, psi)
        else:
            friction = traction / pressing
        result = {
            "slip-rate": rate,
            "friction": friction,
            "traction": traction,
            "normal-stress": normal - coupling * rate,
            "heating": traction * rate,
            "state": psi,
        }
        extra = [self.state_rate(rate, psi, warming)]
        if self.regularization is not None:
            target = max(0.0, sigma + coupling * rate)
            extra.append(self.regularization.change(rate, pressing, target))
        return result, extra

    def held(self):
        """The shear traction that the bond of the two sides takes at first."""
        return 0.0

    def across_gap(self, t, state, rate, opening_rate, warming):
        """See SlipWeakening.across_gap."""
        psi = state[3]
        renewing = rate + max(opening_rate, 0.0)
        rates = [self.state_rate(renewing, psi, warming)]
        return self.own_friction(rate, psi), rates, {"state": psi}

    def own_friction(self, rate, psi):
        """The friction coefficient of the law at the slip rate `rate`, whatever
        the flow of the shear zone leaves of it."""
        if self.law == 7:
            return self.severe_friction(rate, psi)
        if rate == 0.0:
            return 0.0
        log_z = self.big_psi(psi) / self.a + math.log(rate / (2.0 * self.v0))
        return self.a * _arsinh_exp(log_z)

    def weakened(self, series):
        """When the friction coefficient falls to mu_w + 0.05 (f_0 - mu_w),
        not before the rupture time; only FL=103 defines it. With the flow of
        the shear zone, it is the one of the law alone."""
        if self.law != 103:
            return None
        start = series["rupture-time"]
        if start is None:
            return None
        threshold = self.mu_w + 0.05 * (self.f0 - self.mu_w)
        time = series["time"]
        after = time >= start
        friction = series["friction"][after]
        if self.flow is not None:
            rates = series["slip-rate"][after]
            states = series["state"][after]
            friction = np.array([self.own_friction(*at) for at in zip(rates, states)])
        crossing = _first_crossing(time[after], -friction, -threshold)
        return crossing


class ThermalPressurization:
    """Temperature and pore pressure at the centre of a Gaussian shear zone.

    The heat tau V, with the traction tau that the friction takes up, is
    released over a shear zone of the profile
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


class Dilatancy:
    """The pores that open in the shear zone while the fault slips (dilatancy=1),
    after Segall and Rice (1995).

    The porosity phi, counted from that of the steady state at the slip rate V_0,
    follows

        dphi/dt = -V / L (phi - eps ln(V / V_0)),

    and lowers the pressure of the pore fluid by the rate 1 / beta dphi/dt, with
    the storage beta of the shear zone. The flow of the fluid evens that out: of
    a fall of the pressure on the fault, the lag s leaves the share

        K(s) = exp(-s / t_f)

    where the fluid comes in from the rock in proportion to the fall ("membrane
    diffusion", Segall et al., 2010), and

        K(s) = w / sqrt(w^2 + 2 a_hy s)

    with thermal pressurization, which has the fluid diffuse across the shear
    zone: the pores open with the profile exp(-y^2 / (2 w^2)) there. The pressure
    is the convolution of the rate with K, integrated as that of the heating is
    (see ThermalPressurization).
    """

    def __init__(self, inputs, thermal=None):
        self.storage = inputs.get("dil_storage")
        self.v0 = inputs.get("dil_referenceSlipRate")
        self.coefficient = inputs.get("dil_coefficient")
        self.length = inputs.get("dil_slipScale")
        self.thermal = thermal
        self.drainage_time = None
        if thermal is None:
            self.drainage_time = inputs.get("dil_drainageTime")

    def opening(self, rate, porosity):
        """dphi/dt at the slip rate `rate`."""
        if rate <= 0.0:
            return 0.0
        steady = self.coefficient * math.log(rate / self.v0)
        return -rate / self.length * (porosity - steady)

    def _kernel(self, low, high):
        """The integral of K over the lags [low, high]."""
        if self.thermal is None:
            if math.isinf(self.drainage_time):
                return high - low
            return (
                -self.drainage_time
                * np.exp(-low / self.drainage_time)
                * np.expm1(-(high - low) / self.drainage_time)
            )
        width, diffusivity = self.thermal.width, self.thermal.a_hy
        return (
            2.0
            * width
            * (high - low)
            / (
                np.sqrt(width * width + 2.0 * diffusivity * high)
                + np.sqrt(width * width + 2.0 * diffusivity * low)
            )
        )

    def prepare(self, step, count):
        """Tabulate the kernel, as ThermalPressurization.prepare does."""
        distance = np.arange(1, count + 2, dtype=np.float64)
        self.history = {
            fraction: self._kernel(
                (distance - 1.0 + fraction) * step, (distance + fraction) * step
            )
            for fraction in (0.0, 0.5, 1.0)
        }
        self.local = {
            fraction: float(self._kernel(np.float64(0.0), np.float64(fraction * step)))
            for fraction in (0.0, 0.5, 1.0)
        }
        self.openings = np.zeros(count + 1)
        self.recorded = 0

    def suction(self, fraction=0.0, current=0.0):
        """How far the pressure has fallen at the fraction of the step that
        follows the recorded ones, with the opening `current` within it."""
        count = self.recorded
        past = self.openings[:count][::-1]
        fall = float(np.dot(past, self.history[fraction][:count]))
        return (fall + current * self.local[fraction]) / self.storage

    def record(self, opening):
        """Close a step with the average rate of the porosity."""
        self.openings[self.recorded] = opening
        self.recorded += 1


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
    and `left` and `right` are the media at x < 0 and at x > 0. `column` holds
    the P waves that run through them from the start on, a PorousColumn.

    A slip rate V = v(x > 0) - v(x < 0), which lies in the fault plane, leaves
    the traction t = -H V on the fault, H = (Y_left + Y_right)^-1, since the
    waves that leave the two sides carry t = -Z_right v(x > 0) and
    t = Z_left v(x < 0). Its tangential block H_tt is the radiation damping,
    which an anisotropic medium makes depend on the direction of the slip, and
    its normal row H_nt changes the normal stress by -H_nt V. Friction acts
    against the slip, so that the traction the slip leaves is the strength S
    along the direction n of the slip: tau_load - V H_tt n = S n. For an
    isotropic medium, H_tt = eta I, and n is the direction of tau_load.

    A fault that may open (see FaultOpening) opens at the rate W, the normal
    component of the same jump of the velocity, so that the waves leave the
    traction t = -H (W, V). It opens as soon as its two sides would have to hold
    together against more than their bond takes, if they slipped past each other
    without friction, and closes as soon as the gap is gone.
    """

    def __init__(
        self,
        dynamic_rupture,
        fault,
        left,
        right,
        front=None,
        rotation=None,
        column=None,
    ):
        self.inputs = Inputs(dynamic_rupture, fault)
        self.rotation = rotation
        if column is not None and rotation is not None:
            raise Unsupported("P waves take a mesh that is not turned")
        self.column = column
        law = int(self.inputs.get("FL"))
        # FL=6 stands for FL=16 with the regularization, and FL=2 for FL=16
        self.law = 16 if law in (2, 6) else law
        regularization = None
        if int(self.inputs.get("prakashClifton", default=int(law == 6))):
            regularization = PrakashClifton(self.inputs)
        self.left, self.right = left, right
        self.relaxation = None
        if left.dispersion is not None or right.dispersion is not None:
            if not (left.is_isotropic() and right.is_isotropic()):
                raise Unsupported(
                    "anelastic and porous media are supported if isotropic"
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
        self.loading = Loading(self.inputs, lambda: self.frame, column)
        if not self.loading.is_dry() and not all(
            isinstance(medium.dispersion, Porosity) for medium in (left, right)
        ):
            raise Unsupported("a pore pressure on the fault takes a porous medium")
        self.front = None
        if front is not None:
            self._run_along(*front)
        self.thermal = None
        if int(self.inputs.get("thermalPress", default=0)):
            if self.law not in (16, 3, 4, 7, 103):
                raise Unsupported(
                    "thermal pressurization takes slip weakening or rate and state"
                )
            self.thermal = ThermalPressurization(self.inputs)
        self.dilatancy = None
        if int(self.inputs.get("dilatancy", default=0)):
            if self.law not in (3, 4, 7, 103):
                raise Unsupported("the dilatancy takes rate and state")
            self.dilatancy = Dilatancy(self.inputs, self.thermal)
        flow = None
        if int(self.inputs.get("viscousFlow", default=0)):
            if self.law not in (3, 4, 7, 103) or regularization is not None:
                raise Unsupported(
                    "the flow of the shear zone takes rate and state without "
                    "regularization"
                )
            flow = ViscousFlow(self.inputs)
        opens = bool(int(self.inputs.get("faultOpening", default=0)))
        if opens and (self.law not in (16, 3, 4, 7, 103) or regularization is not None):
            raise Unsupported(
                "a fault that opens takes slip weakening or rate and state without "
                "regularization"
            )
        if opens and (self.relaxation is not None or self.front is not None):
            raise Unsupported("a fault opens uniformly between elastic media only")
        self.drag = None
        if int(self.inputs.get("roughnessDrag", default=0)):
            if self.law not in (16, 1058, 3, 4, 7, 103):
                raise Unsupported(
                    "the drag of the roughness takes a law with a strength"
                )
            self.drag = RoughnessDrag(self.inputs)
        damping = None
        if int(self.inputs.get("nonlinearRadiationDamping", default=0)):
            if self.law not in (16, 1058):
                raise Unsupported("nonlinear radiation damping takes slip weakening")
            damping = NonlinearDamping(self.inputs)
        if opens and (self.drag is not None or damping is not None):
            raise Unsupported(
                "a fault that opens takes neither the drag of the roughness nor the "
                "nonlinear damping"
            )
        if self.law in (16, 1058):
            self.friction = SlipWeakening(
                self.law, self.inputs, damping, regularization, opens
            )
        elif self.law in (3, 4, 7, 103):
            self.friction = RateAndState(
                self.law, self.inputs, self.loading, regularization, flow, opens
            )
        elif self.law in (33, 34):
            if regularization is not None:
                raise Unsupported("an imposed slip rate has no strength to regularize")
            self.friction = ImposedSlipRate(self.law, self.inputs, self.loading)
        else:
            raise Unsupported(f"friction law {self.law} has no exact solution here")
        self.opening = None
        self._is_open = False
        if opens:
            if self.law == 16:
                distance, forced = self.friction.d_c, self.friction.forced_share
            else:
                distance, forced = self.friction.length, lambda t: 0.0
            self.opening = FaultOpening(self.inputs, distance, forced)
            # where the state has the gap and all the opening so far
            self._gap = len(self.friction.initial_state(self.loading))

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

    def _slide(self, load, impedance, held):
        """The slip rate along y and z under the traction `load`, with the
        radiation damping `impedance`, of a fault that holds the traction `held`
        and no more, whatever its normal stress is."""
        size = float(np.linalg.norm(load))
        if size <= held:
            return np.zeros(2)
        direction = load / size
        for _ in range(200):
            rate = float(direction @ load - held) / float(
                direction @ impedance @ direction
            )
            update = np.linalg.solve(held * np.eye(2) + rate * impedance, load)
            update /= np.linalg.norm(update)
            change = float(np.max(np.abs(update - direction)))
            direction = update
            if change <= 1e-15:
                return rate * direction
        raise Unsupported("the direction of the slip across the gap does not settle")

    def _across_gap(self, t, state):
        """What the fault does at the time t with a gap between its two sides:
        its normal stress, its shear traction, and the opening and the slip rate.

        The normal stress sigma - H_nn W - H_nt V is the one that the gap takes,
        which gives W, and leaves the traction of the slip rate alone, with the
        radiation damping H_tt - H_tn H_nt / H_nn."""
        gap, opened = state[self._gap : self._gap + 2]
        bond = self.opening.bond(t, state[2] + opened)
        tension = self.opening.tension(bond, gap)
        normal, along_y, along_z = self.loading(t)
        eta = self.impedance[0, 0]
        excess = (self._under_fluid(normal) - tension) / eta
        load = np.array((along_y, along_z)) - self.eta_normal * excess
        damping = self.eta_shear - np.outer(self.eta_normal, self.eta_normal) / eta
        slip_rate = self._slide(load, damping, bond * self.friction.held())
        opening_rate = excess - float(self.eta_normal @ slip_rate) / eta
        normal -= eta * opening_rate + float(self.eta_normal @ slip_rate)
        return normal, load - damping @ slip_rate, opening_rate, slip_rate

    def _under_fluid(self, normal):
        """The normal stress less the pressure of the pore fluid that fills a gap."""
        return normal - (0.0 if self.thermal is None else self.thermal.pore_pressure)

    def _margin(self, t, state):
        """What there is left until the two sides of the fault meet or part: the
        width of the gap, or how much more tension their bond takes."""
        gap, opened = state[self._gap : self._gap + 2]
        if self._is_open:
            return gap
        bond = self.opening.bond(t, state[2] + opened)
        normal, along_y, along_z = self.loading(t)
        slip_rate = self._slide(
            np.array((along_y, along_z)), self.eta_shear, bond * self.friction.held()
        )
        return self.opening.tension(bond, 0.0) - (
            self._under_fluid(normal) - float(self.eta_normal @ slip_rate)
        )

    def _worn(self, state):
        """The state that the friction sees, which weakens with the opening as
        with the slip."""
        if self.opening is None:
            return state
        return state[:2] + [state[2] + state[self._gap + 1]] + state[3 : self._gap]

    def _rates_apart(self, t, state, warming):
        """_rates of a fault with a gap between its two sides."""
        normal, traction, opening_rate, slip_rate = self._across_gap(t, state)
        rate = float(np.linalg.norm(slip_rate))
        friction, extra, more = self.friction.across_gap(
            t, self._worn(state), rate, opening_rate, warming
        )
        result = {
            "slip-rate": rate,
            "friction": friction,
            "traction": float(np.linalg.norm(traction)),
            "normal-stress": normal,
            "heating": 0.0,
            "opening-rate": opening_rate,
            **more,
        }
        direction = slip_rate / rate if rate > 0.0 else np.array((1.0, 0.0))
        rates = [*slip_rate, rate] + extra + [opening_rate, max(opening_rate, 0.0)]
        if self.dilatancy is not None:
            rates.append(self.dilatancy.opening(rate, state[-1]))
        return rates, result, direction, None

    def _rates(self, t, state, shear_zone, memory=None):
        # how much warmer the shear zone is than at the start, and its pressure
        warming, pressure = shear_zone
        if self._is_open:
            return self._rates_apart(t, state, warming)
        normal, along_y, along_z = self.loading(t)
        # what the pore fluid takes off the normal stress: that of the medium,
        # and that of the shear zone
        pressure = pressure + self.loading.pore_pressure(t)
        load = np.array((along_y, along_z))
        if memory is not None:
            # what the relaxing media take off the traction so far
            load = load - self.relaxation.history(memory)
        drag = np.zeros(2)
        if self.drag is not None:
            # the friction has the rest to hold or to slip against
            drag = self.drag(state[:2])
            load = load - drag
        shear = math.hypot(load[0], load[1])
        direction = load / shear if shear > 0.0 else np.array((1.0, 0.0))
        if not self.isotropic and self._direction is not None:
            direction = self._direction
        for _ in range(200):
            eta = float(direction @ self.eta_shear @ direction)
            coupling = float(self.eta_normal @ direction)
            result, extra = self.friction.evaluate(
                t,
                self._worn(state),
                normal,
                float(direction @ load),
                eta,
                pressure,
                coupling,
                warming,
            )
            rate = result["slip-rate"]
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
        if self.drag is not None:
            # the fault carries the strength and the drag
            carried = result["traction"] * direction + drag
            result["traction"] = math.hypot(carried[0], carried[1])
        rates = [rate * direction[0], rate * direction[1], rate] + extra
        if self.opening is not None:
            rates += [0.0, 0.0]
            result["opening-rate"] = 0.0
        if self.dilatancy is not None:
            rates.append(self.dilatancy.opening(rate, state[-1]))
        change = None
        if memory is not None:
            change = self.relaxation.change(memory, rate * direction)
        return rates, result, direction, change

    def _integrate(self, count, step):
        state = self.friction.initial_state(self.loading)
        memory = None if self.relaxation is None else self.relaxation.start()
        thermal = self.thermal
        dilatancy = self.dilatancy
        if self.opening is not None:
            # the gap, and all the opening so far
            state = state + [0.0, 0.0]
            self._is_open = False
            self._is_open = self._margin(0.0, state) < 0.0
        if thermal is not None:
            thermal.prepare(step, count)
        if dilatancy is not None:
            dilatancy.prepare(step, count)
            # the porosity is the last entry of the state
            state = state + [0.0]
        rows = []

        def shear_zone(fraction=0.0, heating=0.0, opening=0.0):
            """The change of the temperature and the pore pressure at the
            fraction of the step, with what heats and opens it meanwhile."""
            if fraction not in (0.0, 0.5, 1.0):
                # between two of those that the kernels are tabulated for
                low = 0.0 if fraction < 0.5 else 0.5
                before, after = (
                    shear_zone(at, heating, opening) for at in (low, low + 0.5)
                )
                share = (fraction - low) / 0.5
                return tuple(a + share * (b - a) for a, b in zip(before, after))
            pressure = temperature = 0.0
            if thermal is not None:
                temperature, change = thermal.changes(fraction, heating)
                pressure = change - thermal.pore_pressure
            if dilatancy is not None:
                pressure -= dilatancy.suction(fraction, opening)
            return temperature, pressure

        def observe(t, state, memory):
            temperature, pressure = zone = shear_zone()
            rates, result, direction, _ = self._rates(t, state, zone, memory)
            row = dict(result)
            row["time"] = t
            # as SeisSol's Pn0 states it: less the pore pressure of the shear
            # zone, or of the fluid in the gap, but not that of a porous medium
            row["effective-normal-stress"] = result["normal-stress"] + pressure
            if self._is_open:
                row["effective-normal-stress"] = self._under_fluid(
                    result["normal-stress"]
                )
            row["slip-rate-y"] = result["slip-rate"] * direction[0]
            row["slip-rate-z"] = result["slip-rate"] * direction[1]
            row["slip"] = math.hypot(state[0], state[1])
            row["accumulated-slip"] = state[2]
            if self.opening is not None:
                row["gap"], row["accumulated-opening"] = state[
                    self._gap : self._gap + 2
                ]
            if thermal is not None or dilatancy is not None:
                # the pore pressure as SeisSol states it, -p
                row["pore-pressure"] = -pressure
            if thermal is not None:
                row["temperature"] = thermal.t0 + temperature
            if dilatancy is not None:
                row["porosity"] = state[-1]
                row["opening"] = rates[-1]
            return row

        def advance(t, start, share, state, memory, current, opening):
            """The state and the memory after the `share` of a step that begins
            at the time t and follows the fraction `start` of the step, by the
            method of Runge and Kutta, and the mean heating meanwhile; `current`
            and `opening` are what heats and opens the shear zone at first."""
            width = share * step
            heating = []
            slopes = []
            changes = []
            for fraction, previous in ((0.0, None), (0.5, 0), (0.5, 1), (1.0, 2)):
                probe_memory = memory
                if previous is None:
                    probe = state
                else:
                    scale = width * (1.0 if fraction == 1.0 else 0.5)
                    probe = [s + scale * k for s, k in zip(state, slopes[previous])]
                    if memory is not None:
                        probe_memory = memory + scale * changes[previous]
                rates, result, _, change = self._rates(
                    t + fraction * width,
                    probe,
                    shear_zone(start + fraction * share, current, opening),
                    probe_memory,
                )
                current = result["heating"]
                if dilatancy is not None:
                    opening = rates[-1]
                slopes.append(rates)
                changes.append(change)
                heating.append(current)
            state = [
                s + width / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                for s, k1, k2, k3, k4 in zip(state, *slopes)
            ]
            if memory is not None:
                k1, k2, k3, k4 = changes
                memory = memory + width / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            weights = (1.0, 2.0, 2.0, 1.0)
            average = sum(w * h for w, h in zip(weights, heating)) / 6.0
            return state, memory, average

        def advance_and_turn(t, state, current, opening):
            """The state after the step that begins at the time t, and the mean
            heating, of a fault that may open. Where its two sides meet or part
            within the step, the slip rate jumps: the step ends there, and a
            shorter one follows it."""
            start = average = 0.0
            turns = 0
            while start < 1.0:
                share = 1.0 - start
                at = t + start * step

                def probe(share, start=start, at=at, state=state, current=current):
                    return advance(at, start, share, state, None, current, opening)

                after, _, heating = probe(share)
                turned = self._margin(at + share * step, after) < 0.0
                if turned:
                    if self._margin(at, state) <= 0.0:
                        # it has just turned, and does not go through with it
                        share = 0.0
                    else:
                        low, high = 0.0, share
                        for _ in range(60):
                            middle = 0.5 * (low + high)
                            reached = probe(middle)[0]
                            if self._margin(at + middle * step, reached) < 0.0:
                                high = middle
                            else:
                                low = middle
                        share = low
                    after, _, heating = probe(share)
                    self._is_open = not self._is_open
                    after[self._gap] = 0.0
                    turns += 1
                    if turns > TURNS_PER_STEP:
                        raise Unsupported(
                            f"the fault opens and closes over and over at {at} s"
                        )
                average += share * heating
                state = after
                start = 1.0 if not turned else start + share
                current = self._rates(t + start * step, state, shear_zone(start))[1][
                    "heating"
                ]
            return state, average

        rows.append(observe(0.0, state, memory))
        for index in range(count):
            t = index * step
            current = rows[-1]["heating"]
            opening = rows[-1].get("opening", 0.0)
            before = state
            if self.opening is None:
                state, memory, average = advance(
                    t, 0.0, 1.0, state, memory, current, opening
                )
            else:
                state, average = advance_and_turn(t, state, current, opening)
            if dilatancy is not None:
                dilatancy.record((state[-1] - before[-1]) / step)
            if thermal is not None:
                thermal.record(average)
            rows.append(observe((index + 1) * step, state, memory))
        series = {key: np.array([row[key] for row in rows]) for key in rows[0]}
        return self._finish(series)

    def _finish(self, series):
        time = series["time"]
        series["peak-slip-rate"] = np.maximum.accumulate(series["slip-rate"])
        # a point that opens ruptures as one does that slips
        rate = np.hypot(series["slip-rate"], series.get("opening-rate", 0.0))
        series["rupture-time"] = _first_crossing(time, rate, RUPTURE_SLIP_RATE)
        if not self.imposed:
            series["dynamic-stress-time"] = self.friction.weakened(series)
        return series

    # what the receivers see --------------------------------------------

    def radiated(self, series, x):
        """The particle velocity (x, y, z) and the stress (ordered as VOIGT)
        of the waves at the distance x, as the receivers record them: without
        the initial stress, and zero before the waves arrive.

        On the fault, the slip rate V, with the opening rate as its normal
        component, leaves the velocity Y H V on the side x > 0 and -Y H V on the
        side x < 0, Y being the admittance of the side.
        Each of the three waves of a side carries its part q (q . v) away at
        its own speed c, with the strain du/dx = -/+ q (q . v) / c on the side
        x > 0 / x < 0, and the stress follows from the strain. The P waves of
        the column add to them.
        """
        medium = self.left if x < 0.0 else self.right
        side = -1.0 if x < 0.0 else 1.0
        time = series["time"]
        if self.front is not None:
            return self._radiated_inclined(series, x, medium, side)
        if self.relaxation is not None:
            velocity, stress = self._radiated_relaxing(series, x, medium, side)
            if self.column is not None:
                waves = self._along_x(series, x)
                velocity[:, 0] += waves["velocity"]
                stress[:, 0] += waves["stress"]
                stress[:, 1:3] += waves["stress-across"][:, None]
            return velocity, stress
        slip_rate = np.zeros((time.size, 3))
        slip_rate[:, 0] = series.get("opening-rate", 0.0)
        slip_rate[:, 1] = series["slip-rate-y"]
        slip_rate[:, 2] = series["slip-rate-z"]
        start = side * slip_rate @ (medium.admittance @ self.impedance).T
        velocity = np.zeros((time.size, 3))
        gradient = np.zeros((time.size, 3))
        for speed, polarization in zip(medium.speeds, medium.polarizations.T):
            delayed = np.interp(
                time - abs(x) / speed, time, start @ polarization, left=0.0
            )
            velocity += np.outer(delayed, polarization)
            gradient += np.outer(-side * delayed / speed, polarization)
        stress = gradient @ medium.stiffness[:, _ALONG_X].T
        return velocity, stress

    def normal_velocity(self, series):
        """The velocity of the side of the reference point along the normal of the
        fault, which points to the other side (see fault_frame), as u_n states
        it."""
        side = 1.0 if self.inputs.get("XRef", default=0.0) > 0.0 else -1.0
        medium = self.right if side > 0.0 else self.left
        jump = np.column_stack(
            [series[name] for name in ("opening-rate", "slip-rate-y", "slip-rate-z")]
        )
        # (the normal is -side e_x, and the velocity side Y H V)
        return -(jump @ (medium.admittance @ self.impedance).T)[:, 0]

    def _along_x(self, series, x):
        """The P waves of the column at the distance x, at the times of the
        series (see PorousColumn.fields)."""
        return {
            name: np.interp(series["time"], self.column.times, values)
            for name, values in self.column.fields(x).items()
        }

    def pore_fluid(self, series, x):
        """The velocity (x, y, z) of the pore fluid relative to the skeleton,
        and the pore pressure, of the waves at the distance x, as the receivers
        record them."""
        waves = self._along_x(series, x)
        across = self.relaxing_fields(series, x)["fluid"]
        filtration = np.column_stack((waves["filtration"], across))
        return filtration, waves["pressure"][:, None]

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

    # nonlinear radiation damping: with n = 1, it adds C_r / V_0 to the
    # radiation damping; with n = 2, the slip rate of the weakened fault solves
    # a quadratic equation
    fault = {"s_xx": -sigma, "s_xy": tau, "mu_s": mu_s, "mu_d": mu_d, "d_c": d_c}
    fault.update({"nrd_stress": 9.0e6, "nrd_slipRate": 1.5})
    parameters = {"FL": 16, "nonlinearRadiationDamping": 1}
    problem = Problem({**parameters, "nrd_exponent": 1.0}, fault, medium, medium)
    series = problem.solve(0.06, 1e-5)
    damped = eta + 9.0e6 / 1.5
    weakened = damped / weakening * math.log(1.0 + weakening * d_c / overload)
    exact = np.where(
        series["time"] < weakened,
        overload / weakening * np.expm1(weakening * series["time"] / damped),
        d_c + (tau - mu_d * sigma) / damped * (series["time"] - weakened),
    )
    check(
        "slip weakening with a damping linear in the slip rate",
        float(np.max(np.abs(series["slip"] - exact)) / np.max(exact)),
        1e-8,
    )
    problem = Problem({**parameters, "nrd_exponent": 2.0}, fault, medium, medium)
    series = problem.solve(0.12, 1e-5)
    # (e V - x)^2 = c^2 (1 + (V / v)^2), with e V <= x = tau - tau_d + c
    c, v, x = 9.0e6, 1.5, tau - mu_d * sigma + 9.0e6
    quadratic = eta**2 - (c / v) ** 2
    root = math.sqrt((eta * x) ** 2 - quadratic * (x**2 - c**2))
    exact_rate = (x**2 - c**2) / (eta * x + root)
    check(
        "the slip rate of the weakened fault with a quadratic damping",
        abs(series["slip-rate"][-1] - exact_rate) / exact_rate,
        1e-14,
    )

    # the drag of the roughness: under a constant overload x = tau - tau_d and a
    # constant friction, the slip rises to x / k as 1 - exp(-k t / eta), or once
    # the drag has reached its limit, at the rate (x - limit) / eta
    x, stiffness, limit = tau - mu_d * sigma, 5.0e7, 1.2e7
    fault = {"s_xx": -sigma, "s_xy": tau, "mu_s": mu_d, "mu_d": mu_d, "d_c": d_c}
    fault.update({"drag_stiffness": stiffness, "drag_limit": limit})
    problem = Problem({"FL": 16, "roughnessDrag": 1}, fault, medium, medium)
    series = problem.solve(0.2, 1e-5)
    limited = eta / stiffness * math.log(x / (x - limit))
    exact = np.where(
        series["time"] < limited,
        -x / stiffness * np.expm1(-stiffness * series["time"] / eta),
        limit / stiffness + (x - limit) / eta * (series["time"] - limited),
    )
    check(
        "the drag of the roughness up to its limit",
        float(np.max(np.abs(series["slip"] - exact)) / np.max(exact)),
        1e-7,
    )
    # and without friction, under a traction that the nucleation turns, the slip
    # vector D follows eta dD/dt = T(t) - k D
    fault = {"s_xx": -sigma, "s_xy": 3.0e6, "s_xz": -4.0e6, "nuc_xy": -9.0e6}
    fault.update({"mu_s": 0.0, "mu_d": 0.0, "d_c": d_c, "drag_stiffness": stiffness})
    end = 0.2
    problem = Problem({"FL": 16, "roughnessDrag": 1, "t_0": 0.1}, fault, medium, medium)
    series = problem.solve(end, 1e-4)
    nodes, weights = np.polynomial.legendre.leggauss(40)
    exact = np.zeros(2)
    for start in (0.0, 0.1):
        for node, weight in zip(start + 0.05 * (nodes + 1.0), 0.05 * weights):
            exact += (
                weight
                * math.exp(-stiffness * (end - node) / eta)
                / eta
                * np.array(problem.loading(node)[1:])
            )
    check(
        "the drag of the roughness on a slip that turns",
        abs(series["slip"][-1] - math.hypot(*exact)) / math.hypot(*exact),
        1e-7,
    )
    # the traction that the fault carries is the drag alone
    check(
        "the traction of a fault that only its roughness holds",
        float(np.max(np.abs(series["traction"] - stiffness * series["slip"])))
        / float(np.max(series["traction"])),
        1e-12,
    )

    # the flow of the shear zone, under a constant traction and far below the
    # friction: a Newtonian one adds S_r / V_r to the radiation damping, and
    # with n = 2, the root of the slip rate solves a quadratic equation; the
    # slip heats the shear zone with the strength that the flow leaves
    parameters = {
        "FL": 3,
        "viscousFlow": 1,
        "flow_referenceSlipRate": 0.5,
        "rs_f0": 0.6,
        "rs_b": 0.012,
        "rs_sr0": 1e-6,
        "rs_iniSlipRate1": 1e-16,
        "rs_iniSlipRate2": 0.0,
        "thermalPress": 1,
        "tp_iniTemp": 0.0,
        "tp_iniPressure": 0.0,
        "tp_thermalDiffusivity": 1e-30,
        "tp_heatCapacity": 2.7e6,
        "tp_undrainedTPResponse": 0.1e6,
    }
    fault = {"s_xx": -1e4 * sigma, "s_xy": tau, "rs_a": 0.008, "rs_sl0": 0.02}
    fault.update({"tp_halfWidthShearZone": 0.02, "tp_hydraulicDiffusivity": 1e-30})
    stress = 3.0e7
    for exponent, name in ((1.0, "Newtonian"), (2.0, "quadratic")):
        flowing = {"flow_stress": stress, "flow_exponent": exponent}
        problem = Problem(parameters, {**fault, **flowing}, medium, medium)
        series = problem.solve(0.1, 1e-3)
        if exponent == 1.0:
            exact_rate = tau / (eta + stress / 0.5)
        else:
            c = stress / math.sqrt(0.5)
            exact_rate = (2.0 * tau / (c + math.sqrt(c**2 + 4.0 * eta * tau))) ** 2
        check(
            f"the slip in a shear zone with a {name} flow",
            float(
                np.max(
                    np.abs(series["slip"] / (exact_rate * 0.1) - series["time"] / 0.1)
                )
            ),
            1e-12,
        )
        heating = (tau - eta * exact_rate) * exact_rate
        exact = heating * 0.1 / (math.sqrt(2.0 * math.pi) * 0.02 * 2.7e6)
        check(
            f"the heat of a {name} flow",
            abs(series["temperature"][-1] - exact) / exact,
            1e-9,
        )
    # a friction coefficient f_0 that neither the slip rate nor the slip changes,
    # under a flow stress S_r that the slip rate does not lift: the strength is
    # S_r tanh(f_0 sigma / S_r)
    parameters = {key: value for key, value in parameters.items() if "tp_" not in key}
    parameters.update({"thermalPress": 0, "rs_b": 1e-3})
    fault = {"s_xx": -sigma, "s_xy": tau, "rs_a": 1e-3, "rs_sl0": 1e-3}
    fault.update({"flow_stress": 9.0e7, "flow_exponent": math.inf})
    problem = Problem(parameters, fault, medium, medium)
    series = problem.solve(0.1, 5e-5)
    exact_rate = (tau - 9.0e7 * math.tanh(0.6 * sigma / 9.0e7)) / eta
    check(
        "the slip rate between friction and flow",
        abs(series["slip-rate"][-1] - exact_rate) / exact_rate,
        1e-9,
    )
    # the friction starts such that the two hold the traction at the start (up to
    # what the waves take, a share of 9e-6 of the slip rate with the law 7), or,
    # where the flow is the weaker one, in the steady state
    parameters["rs_b"] = 0.012
    for law in (3, 4, 7, 103):
        extra = {"rs_muw": 0.2} if law == 103 else {}
        problem = Problem(
            {**parameters, **extra, "FL": law, "rs_iniSlipRate1": 1e-9},
            {**fault, "rs_a": 0.008, "rs_srW": 0.1, "s_xy": 6.0e7},
            medium,
            medium,
        )
        rate = problem.solve(1e-6, 1e-6)["slip-rate"][0]
        check(f"the start of law {law} with a flow", abs(rate / 1e-9 - 1.0), 1e-5)
        problem = Problem(
            {**parameters, **extra, "FL": law, "rs_iniSlipRate1": 1e-9},
            {**fault, "rs_a": 0.008, "rs_srW": 0.1, "s_xy": 0.0, "flow_stress": 1e6},
            medium,
            medium,
        )
        change = problem.friction.state_rate(1e-9, problem.friction.psi0)
        scale = 1e-9 * (1.0 if law in (7, 103) else problem.friction.psi0) / 1e-6
        check(f"the steady state of law {law} at the start", abs(change) / scale, 1e-9)

    # thermal pressurization of a shear zone that neither the heat nor the fluid
    # leaves: the strength S falls by k S per slip, k = mu Lambda /
    # (sqrt(2 pi) w rho c), and hence as S_0 exp(-k D) for a constant friction
    # coefficient. The slip under a constant traction tau follows from
    # W dD/dt = tau - S, with the damping W of the waves and of the nonlinear
    # damping, which does not heat the shear zone, for n = 1.
    fault = {"s_xx": -sigma, "s_xy": tau, "mu_s": 0.6, "mu_d": 0.6, "d_c": 1.0}
    fault.update({"cohesion": -2.0e6, "nrd_stress": 9.0e6, "nrd_slipRate": 1.5})
    fault.update({"tp_hydraulicDiffusivity": 0.0, "tp_halfWidthShearZone": 0.02})
    parameters = {
        "thermalPress": 1,
        "tp_thermalDiffusivity": 0.0,
        "tp_heatCapacity": 2.7e6,
        "tp_undrainedTPResponse": 0.1e6,
        "tp_iniTemp": 483.15,
        "tp_iniPressure": -20.0e6,
    }
    start = 2.0e6 + 0.6 * (sigma - 20.0e6)
    k = 0.6 * 0.1e6 / (math.sqrt(2.0 * math.pi) * 0.02 * 2.7e6)
    for law, damped in (
        ({"FL": 16}, eta),
        ({"FL": 16, "nonlinearRadiationDamping": 1, "nrd_exponent": 1.0}, eta + 6.0e6),
    ):
        problem = Problem({**parameters, **law}, fault, medium, medium)
        series = problem.solve(0.2, 1e-4)
        ratio = start / tau
        growth = np.exp(k * tau * series["time"] / damped)
        exact = np.log(ratio + (1.0 - ratio) * growth) / k
        check(
            "slip weakening by thermal pressurization alone"
            + (", with a linear damping" if damped != eta else ""),
            float(np.max(np.abs(series["slip"] - exact)) / np.max(exact)),
            1e-8,
        )
    # with the regularization and v* = 0, the strength R that holds the fault and
    # the one it relaxes to, S, change with the slip by dR = -(R - S) / L,
    # dS = -k R
    length = 0.15
    regularized = {"prakashClifton": 1, "pc_vstar": 0.0, "pc_prakashLength": length}
    problem = Problem({**parameters, "FL": 16, **regularized}, fault, medium, medium)
    series = problem.solve(0.2, 1e-4)
    slow, fast = np.roots((1.0, 1.0 / length, k / length))[::-1]
    exact = (
        start
        * (fast * np.exp(slow * series["slip"]) - slow * np.exp(fast * series["slip"]))
    ) / (fast - slow)
    check(
        "the regularized strength under thermal pressurization",
        float(np.max(np.abs(series["traction"] - exact)) / start),
        1e-8,
    )

    # the normal stress that the friction coefficient of rate and state acts on
    # with the regularization is the mean of the normal stress over the past, with
    # the weight exp(-(S + v* t) / L), here in closed form over each step
    fault = {"s_xx": -120.0e6, "s_xy": 75.0e6, "nuc_xx": 20.0e6, "nuc_xy": 25.0e6}
    fault.update({"rs_a": 0.008, "rs_sl0": 0.02})
    parameters = {
        "FL": 3,
        "rs_f0": 0.6,
        "rs_sr0": 1e-6,
        "rs_b": 0.012,
        "rs_iniSlipRate1": 1e-16,
        "rs_iniSlipRate2": 0.0,
        "t_0": 0.0625,
        "XRef": -1.0e5,
    }
    vstar = 1.0
    regularized = {"prakashClifton": 1, "pc_vstar": vstar, "pc_prakashLength": length}
    problem = Problem({**parameters, **regularized}, fault, medium, medium)
    series = problem.solve(0.12, 2e-5)
    normal = -series["normal-stress"]
    past = (series["accumulated-slip"] + vstar * series["time"]) / length
    exact = normal.copy()
    for index in range(1, len(past)):
        elapsed = past[index] - past[index - 1]
        exact[index] += (exact[index - 1] - normal[index - 1]) * math.exp(-elapsed)
        exact[index] += (
            (normal[index] - normal[index - 1]) * math.expm1(-elapsed) / elapsed
        )
    check(
        "the regularized normal stress of rate and state",
        float(np.max(np.abs(series["traction"] / series["friction"] - exact)))
        / 120.0e6,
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

    # the pressure that opening pores take away: at a constant slip rate, the
    # porosity approaches its steady state exponentially while the fluid comes in
    # from the rock; and at a constant rate of the porosity, while the fluid
    # diffuses across the shear zone, the integral of w / sqrt(w^2 + 2 a_hy s)
    parameters = {"dil_storage": 1e-10, "dil_referenceSlipRate": 1e-6}
    fault = {"dil_coefficient": 1e-4, "dil_slipScale": 0.05}
    rate, end = 0.5, count * step
    for drainage_time in (0.01, 0.03, math.inf):
        pores = Dilatancy(
            Inputs(parameters, fault | {"dil_drainageTime": drainage_time})
        )
        pores.prepare(step, count)
        steady = pores.coefficient * math.log(rate / pores.v0)
        pace = rate / pores.length
        porosity = -steady * np.expm1(-pace * step * np.arange(count + 1))
        for index in range(count):
            pores.record((porosity[index + 1] - porosity[index]) / step)
        lost = 1.0 / drainage_time
        exact = (
            steady
            / pores.storage
            * pace
            / (pace - lost)
            * (math.exp(-lost * end) - math.exp(-pace * end))
        )
        check(
            f"suction of the pores with a drainage time of {drainage_time:g} s",
            abs(pores.suction() - exact) / exact,
            1e-6,
        )
        probe = 1e-6 * rate
        check(
            "rate of the porosity at a slip rate of its own",
            abs(pores.opening(rate, 0.0) - steady * pace) / (steady * pace)
            + abs(pores.opening(probe, pores.coefficient * math.log(probe / pores.v0)))
            + abs(pores.opening(0.0, 1e-3)),
            1e-12,
        )
    thermal = ThermalPressurization(
        Inputs(
            {
                "tp_thermalDiffusivity": 1.0e-6,
                "tp_heatCapacity": 2.7e6,
                "tp_undrainedTPResponse": 0.1e6,
                "tp_iniTemp": 483.15,
                "tp_iniPressure": 0.0,
            },
            {"tp_hydraulicDiffusivity": 4.0e-4, "tp_halfWidthShearZone": 0.005},
        )
    )
    pores = Dilatancy(Inputs(parameters, fault), thermal)
    pores.prepare(step, count)
    for _ in range(count):
        pores.record(2e-3)
    spread = thermal.width**2 / thermal.a_hy
    exact = 2e-3 / pores.storage * spread * (math.sqrt(1.0 + 2.0 * end / spread) - 1.0)
    check(
        "suction of the pores while the fluid diffuses",
        abs(pores.suction() - exact) / exact,
        1e-12,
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

    # FL=103 weakens above a slip rate that falls while the shear zone warms up:
    # the state variable rests where the friction coefficient is that of the
    # steady state, and that is mu_w from the weakening temperature on, however
    # slowly the fault slips; the warmer the fault, the faster it slips, and a
    # temperature out of reach changes nothing
    hot_fault = {
        "s_xx": -120.0e6,
        "s_xy": 40.0e6,
        "nuc_xy": 45.0e6,
        "rs_a": 0.01,
        "rs_sl0": 0.2,
        "rs_srW": 3.0,
        "tp_halfWidthShearZone": 0.005,
        "tp_hydraulicDiffusivity": 4.0e-4,
    }
    heated = parameters | {
        "FL": 103,
        "rs_b": 0.014,
        "rs_muW": 0.2,
        "thermalPress": 1,
        "tp_iniTemp": 483.15,
        "tp_iniPressure": 0.0,
        "tp_thermalDiffusivity": 1.0e-6,
        "tp_heatCapacity": 2.7e6,
        "tp_undrainedTPResponse": 0.1e6,
    }

    def flashes(weakening_temperature, width=5e-5, exponent=1.0):
        given = heated | {
            "rs_weakeningTemp": weakening_temperature,
            "rs_weakeningExponent": exponent,
        }
        problem = Problem(given, hot_fault, medium, medium)
        return problem.friction, problem.solve(0.125, width)

    law, warming = flashes(1173.15)
    melt, melting = flashes(1173.15, exponent=0.5)
    for contacts, flash, exponent in (
        ("a warm shear zone", law, 1.0),
        ("a warm shear zone whose contacts melt", melt, 0.5),
    ):
        drift = 0.0
        for temperature, rate, slowest in (
            (483.15, 1.0, 3.0),
            (483.15 + 0.5 * 690.0, 1.0, 0.75),
            (483.15 + 0.9 * 690.0, 0.02, 0.03),
            (1173.15, 1e-9, 0.0),
            (1500.0, 1.0, 0.0),
        ):
            low = 0.6 - 0.004 * math.log(rate / 1e-6)
            friction = 0.2
            if slowest > 0.0:
                power = (rate / slowest) ** (8 * exponent)
                friction += (low - 0.2) / (1.0 + power) ** 0.125
            rest = 0.01 * math.log(2e-6 / rate * math.sinh(friction / 0.01))
            pace = flash.state_rate(rate, rest, temperature - 483.15)
            drift = max(drift, abs(pace) * 0.2 / rate)
        check(f"the steady state of FL=103 in {contacts}", drift, 1e-13)
    for contacts, coarse_flash, exponent in (
        ("a weakening temperature", warming, 1.0),
        ("contacts that melt", melting, 0.5),
    ):
        halved = flashes(1173.15, 2.5e-5, exponent)[1]
        for name in ("slip-rate", "temperature"):
            check(
                f"{name} of FL=103 with {contacts} with half the step",
                float(
                    np.max(np.abs(coarse_flash[name] - halved[name][::2]))
                    / np.max(np.abs(halved[name]))
                ),
                1e-6,
            )
    plain = Problem(heated, hot_fault, medium, medium).solve(0.125, 5e-5)
    check(
        "a warm shear zone weakens the fault, the sooner the lower the temperature",
        float(
            not 1.2 * plain["slip"][-1]
            < 1.1 * warming["slip"][-1]
            < 0.9 * flashes(700.0)[1]["slip"][-1]
        ),
        0.5,
    )
    check(
        "contacts that melt weaken the fault less",
        float(not 1.05 * melting["slip"][-1] < warming["slip"][-1]),
        0.5,
    )
    check(
        "no weakening by a temperature out of reach",
        float(np.max(np.abs(flashes(1e30)[1]["slip-rate"] - plain["slip-rate"]))),
        1e-12,
    )

    # the aging law while the pores open: without a flow, the pressure falls by the
    # porosity over the storage, which strengthens the fault; and pores that do not
    # open change nothing
    pores = {"dilatancy": 1, "dil_storage": 1e-10, "dil_referenceSlipRate": 1e-6}
    zone = {"dil_coefficient": 1e-4, "dil_slipScale": 0.02}
    dilatant = [
        Problem(
            parameters | pores,
            fault | zone | {"dil_drainageTime": 0.03},
            medium,
            medium,
        ).solve(0.1, width)
        for width in (2e-5, 1e-5)
    ]
    for name in ("slip-rate", "pore-pressure", "porosity"):
        check(
            f"{name} of rate and state with dilatancy with half the step",
            float(
                np.max(np.abs(dilatant[0][name] - dilatant[1][name][::2]))
                / np.max(np.abs(dilatant[1][name]))
            ),
            1e-6,
        )
    undrained = Problem(
        parameters | pores,
        fault | zone | {"dil_drainageTime": math.inf},
        medium,
        medium,
    ).solve(0.1, 2e-5)
    check(
        "undrained pores share the fluid that they have",
        float(
            np.max(np.abs(undrained["pore-pressure"] * 1e-10 - undrained["porosity"]))
            / np.max(np.abs(undrained["porosity"]))
        ),
        1e-12,
    )
    check(
        "dilatancy slows the fault down, the less the more fluid comes in",
        float(not undrained["slip"][-1] < dilatant[0]["slip"][-1] < coarse["slip"][-1]),
        0.5,
    )
    rigid = Problem(
        parameters | pores,
        fault | zone | {"dil_coefficient": 0.0, "dil_drainageTime": 0.03},
        medium,
        medium,
    ).solve(0.1, 2e-5)
    check(
        "no dilatancy without a coefficient of it",
        float(np.max(np.abs(rigid["slip-rate"] - coarse["slip-rate"]))),
        0.0,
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
        crossed = left if x < 0.0 else right
        velocity, stress = problem.radiated(series, x)
        _, ahead = problem.radiated(series, x + offset)
        velocity_ahead, _ = problem.radiated(series, x + offset)
        velocity_behind, behind = problem.radiated(series, x - offset)
        velocity_gradient = (velocity_ahead - velocity_behind) / (2.0 * offset)
        traction_gradient = (ahead - behind)[:, _ALONG_X] / (2.0 * offset)
        rate = np.gradient(stress, step, axis=0)[inner]
        momentum = crossed.rho * np.gradient(velocity, step, axis=0)[inner]
        momentum -= traction_gradient[inner]
        hooke = rate - velocity_gradient[inner] @ crossed.stiffness[:, _ALONG_X].T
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
    _check_porous_column(check)
    _check_opening(check, medium)
    # a medium without pores has none, and SeisSol does not read it there
    Problem({"FL": 16}, dry | friction, solid, solid)
    try:
        Problem({"FL": 16}, dry | wet | friction, solid, solid)
        refused = False
    except Unsupported:
        refused = True
    check("a medium without pores takes no pore pressure", float(not refused), 0.0)
    return failures


def _check_opening(check, medium):
    """Hold a fault that opens (see FaultOpening) against closed forms, between
    two sides of the isotropic `medium`."""
    eta, eta_shear = (medium.impedance[i, i] / 2.0 for i in (0, 1))

    def largest_change(found, exact):
        return float(np.max(np.abs(found - exact)) / np.max(np.abs(exact)))

    # two free surfaces: both sides leave at the rate that takes all of the
    # traction off them, along the normal and along the fault
    pull, tau, mu = 1.0e7, 2.0e7, 0.5
    opening = {"FL": 16, "faultOpening": 1}
    fault = {"s_xx": pull, "s_xy": tau, "mu_s": mu, "mu_d": mu, "d_c": 1.0}
    problem = Problem(opening, fault, medium, medium)
    series = problem.solve(0.1, 1e-3)
    time = series["time"]
    check(
        "the gap of a fault under a constant tension",
        largest_change(series["gap"], pull / eta * time),
        1e-12,
    )
    check(
        "the slip of a fault without contact",
        largest_change(series["slip"], tau / eta_shear * time),
        1e-12,
    )
    velocity, stress = problem.radiated(series, 300.0)
    arrived = time > 300.0 / medium.speeds.max() + 2e-3
    check(
        "the P wave of a fault that opens",
        abs(velocity[-1, 0] - 0.5 * pull / eta) * eta / pull
        + abs(stress[-1, 0] + pull) / pull
        + float(np.max(np.abs(velocity[~arrived][:-3, 0]))) * eta / pull,
        1e-12,
    )

    # while the pore fluid loses the pressure p on the way to the width w, the gap
    # follows eta dg/dt = sigma - p g / w, and opens at (sigma - p) / eta after that
    loss, width = 0.8 * pull, 0.02
    fault.update({"gap_pressureLoss": loss, "gap_pressureLossWidth": width})
    series = Problem(opening, fault, medium, medium).solve(0.1, 1e-4)
    time = series["time"]
    lost = width * eta / loss * math.log(pull / (pull - loss))
    exact = np.where(
        time < lost,
        -pull * width / loss * np.expm1(-loss * time / (width * eta)),
        width + (pull - loss) / eta * (time - lost),
    )
    check(
        "a gap whose fluid loses its pressure",
        largest_change(series["gap"], exact),
        1e-7,
    )

    # the bond: eta dg/dt = sigma - T (1 - g / delta) until it is broken, and a
    # fault that does not reach its tensile strength stays closed
    strength, distance = 0.9 * pull, 0.03
    fault = {"s_xx": pull, "s_xy": 0.0, "mu_s": mu, "mu_d": mu, "d_c": 1.0}
    fault.update({"tensile_strength": strength, "tensile_dc": distance})
    series = Problem(opening, fault, medium, medium).solve(0.1, 1e-4)
    time = series["time"]
    growth = strength / (distance * eta)
    broken = math.log(pull / (pull - strength)) / growth
    exact = np.where(
        time < broken,
        (pull - strength) / strength * distance * np.expm1(growth * time),
        distance + pull / eta * (time - broken),
    )
    check("a gap that breaks its bond", largest_change(series["gap"], exact), 1e-7)
    fault["tensile_strength"] = 1.01 * pull
    series = Problem(opening, fault, medium, medium).solve(0.1, 1e-3)
    check("a tension that the bond takes", float(np.max(series["gap"])), 0.0)
    # the bond holds the share of the cohesion that is left of it, and the slip
    # breaks it: eta dD/dt = tau - C (1 - D / delta), here without any opening
    # of note, as the tension is hardly above the tensile strength
    cohesion = 0.5 * tau
    fault.update({"tensile_strength": 0.0, "s_xx": 1e-3, "s_xy": tau})
    fault["cohesion"] = -cohesion
    series = Problem(opening, fault, medium, medium).solve(0.02, 4e-5)
    time = series["time"]
    growth = cohesion / (distance * eta_shear)
    broken = math.log(tau / (tau - cohesion)) / growth
    exact = np.where(
        time < broken,
        (tau - cohesion) / cohesion * distance * np.expm1(growth * time),
        distance + tau / eta_shear * (time - broken),
    )
    check("the cohesion across a gap", largest_change(series["slip"], exact), 1e-7)

    # opening and closing: the gap is the integral of the load over the time that it
    # is there, and the slip that of all of the shear traction, or of what the
    # friction leaves of it, before and after that
    end = 0.2
    parameters = {**opening, "nucleationcount": 2, "t_0": 0.06, "s2_0": 0.05}
    parameters["t2_0"] = 0.07
    fault = {"s_xx": -pull, "s_xy": tau, "mu_s": mu, "mu_d": mu, "d_c": 1.0}
    fault.update({"nuc_xx": 2.0 * pull, "nuc2_xx": -2.5 * pull})
    problem = Problem(parameters, fault, medium, medium)
    series = problem.solve(end, 2e-4)
    nodes, weights = np.polynomial.legendre.leggauss(60)

    def load(t):
        return problem.loading(t)[0]

    def integral(function, start, stop):
        """By Gauss and Legendre between the ends of the ramps of the load."""
        edges = [start, *(t for t in (0.05, 0.06, 0.12) if start < t < stop), stop]
        total = 0.0
        for low, high in zip(edges, edges[1:]):
            middle, half = 0.5 * (low + high), 0.5 * (high - low)
            total += half * sum(
                w * function(middle + half * x) for x, w in zip(nodes, weights)
            )
        return total

    def root(function, low, high):
        for _ in range(80):
            middle = 0.5 * (low + high)
            low, high = (middle, high) if function(middle) < 0.0 else (low, middle)
        return low

    opens = root(load, 0.0, 0.055)
    closes = root(lambda t: -integral(load, opens, t), 0.06, 0.15)
    time, gap = series["time"], series["gap"]
    exact = np.array(
        [integral(load, opens, t) / eta if opens < t < closes else 0.0 for t in time]
    )
    check("a gap that opens and closes", largest_change(gap, exact), 1e-6)
    normal = np.array([0.0 if opens < t < closes else load(t) for t in time])
    check(
        "the normal stress of a fault that opens and closes",
        largest_change(series["normal-stress"], normal),
        1e-12,
    )

    def slip_rate(t):
        return max(0.0, tau + mu * load(t)) / eta_shear

    exact = tau / eta_shear * (closes - opens)
    exact += integral(slip_rate, 0.0, opens) + integral(slip_rate, closes, end)
    check(
        "the slip of a fault that opens and closes",
        abs(series["slip"][-1] - exact) / exact,
        1e-6,
    )
    check(
        "all the opening so far",
        abs(series["accumulated-opening"][-1] - np.max(gap)) / np.max(gap),
        1e-6,
    )

    # with thermal pressurization, the fluid with its initial pressure p_0 fills
    # the gap, so that the fault opens under what exceeds a compression of p_0,
    # and nothing heats the shear zone meanwhile
    thermal = {
        **opening,
        "thermalPress": 1,
        "tp_iniTemp": 0.0,
        "tp_iniPressure": -3.0e7,
        "tp_thermalDiffusivity": 1e-6,
        "tp_heatCapacity": 2.7e6,
        "tp_undrainedTPResponse": 0.1e6,
    }
    fault = {"s_xx": pull - 3.0e7, "s_xy": tau, "mu_s": mu, "mu_d": mu, "d_c": 1.0}
    fault.update({"tp_halfWidthShearZone": 0.02, "tp_hydraulicDiffusivity": 1e-4})
    series = Problem(thermal, fault, medium, medium).solve(0.1, 1e-3)
    time = series["time"]
    check(
        "a gap that a pore fluid fills",
        largest_change(series["gap"], pull / eta * time)
        + float(np.max(np.abs(series["temperature"])))
        + float(np.max(np.abs(series["effective-normal-stress"]))) / pull,
        1e-12,
    )

    # rate and state: with the slip rate V and the opening rate W, both constant,
    # the aging law lets the state decay to L / (V + W), and the friction
    # coefficient stays that of the slip rate
    parameters = {
        **opening,
        "FL": 3,
        "rs_f0": 0.6,
        "rs_b": 0.012,
        "rs_sr0": 1e-6,
        "rs_iniSlipRate1": 1e-9,
        "rs_iniSlipRate2": 0.0,
        "t_0": 0.02,
    }
    fault = {"s_xx": -4.0 * pull, "nuc_xx": 5.0 * pull, "s_xy": tau}
    fault.update({"rs_a": 0.008, "rs_sl0": 0.2})
    problem = Problem(parameters, fault, medium, medium)
    series = problem.solve(0.12, 2e-5)
    time, state = series["time"], series["state"]
    rate = tau / eta_shear + pull / eta
    since = np.nonzero(time >= 0.0201)[0]
    ratio = (state[since] - 0.2 / rate) / (state[since[0]] - 0.2 / rate)
    exact = np.exp(-rate / 0.2 * (time[since] - time[since[0]]))
    check(
        "the state of a fault that slips and opens",
        float(np.max(np.abs(ratio - exact))),
        1e-9,
    )
    friction = 0.008 * math.asinh(
        tau
        / eta_shear
        / 2e-6
        * math.exp((0.6 + 0.012 * math.log(1e-6 * state[-1] / 0.2)) / 0.008)
    )
    check(
        "the friction coefficient of a fault without contact",
        abs(series["friction"][-1] - friction) / friction,
        1e-10,
    )

    # an anisotropic medium: both sides of a gap without a bond are free surfaces,
    # which leave at the rate (Y_left + Y_right) t under the traction t; and one
    # whose bond holds the shear traction C takes the normal stress T and the
    # traction C along the slip
    maps = read_constant_maps(
        Path(__file__).parent / "cases" / "material-fault1d-anisotropic.yaml"
    )
    left, right = medium_of(maps, 1), medium_of(maps, 2)
    pulling = np.array((pull, 0.6 * tau, -0.8 * tau))
    fault = {"s_xx": pulling[0], "s_xy": pulling[1], "s_xz": pulling[2]}
    fault.update({"mu_s": mu, "mu_d": mu, "d_c": 1.0})
    problem = Problem(opening, fault, left, right)
    series = problem.solve(0.05, 1e-3)

    def rates(series, index):
        names = ("opening-rate", "slip-rate-y", "slip-rate-z")
        return np.array([series[name][index] for name in names])

    exact = (left.admittance + right.admittance) @ pulling
    check(
        "a gap in an anisotropic medium",
        float(np.linalg.norm(rates(series, -1) - exact) / np.linalg.norm(exact)),
        1e-12,
    )
    fault.update({"tensile_strength": 0.4 * pull, "cohesion": -0.3 * tau})
    fault["tensile_dc"] = 1e9
    problem = Problem(opening, fault, left, right)
    series = problem.solve(0.05, 1e-3)
    jump = rates(series, -1)
    held = pulling - np.linalg.solve(left.admittance + right.admittance, jump)
    slip = jump[1:] / np.linalg.norm(jump[1:])
    exact = np.array((0.4 * pull, *(0.3 * tau * slip)))
    check(
        "a gap with a bond in an anisotropic medium",
        float(np.linalg.norm(held - exact)) / pull,
        1e-7,
    )


def _check_porous_column(check):
    """Hold the P waves of PorousColumn against what is known in closed form,
    by the function `check` of the self-test."""
    first, second = (
        {"mu": modulus, "lambda": modulus, "rho": 2600.0, "rho_fluid": 1000.0}
        | {"porosity": 0.3, "tortuosity": 1.5, "permeability": 1.0e-9}
        | {"bulk_solid": 80.0e9, "bulk_fluid": 2.5e9, "viscosity": 0.001}
        for modulus in (3.24e10, 1.62e10)
    )
    peak, width, end = 40.0e6, 100.0 / 3.0, 0.125
    xi = np.polynomial.Polynomial([-1.0, 1.0 / width])
    pulse = peak * (1.0 - xi**2) ** 2
    nothing = np.polynomial.Polynomial([0.0])
    layers = [
        (-200.0, 0.0, nothing),
        (0.0, 2.0 * width, pulse),
        (2.0 * width, 200.0, nothing),
    ]
    skins = (math.inf, 1.0e-7, 0.0)

    # Without Darcy's friction, the waves do not disperse, and the outflow planes
    # absorb them. Half of the pulse runs towards the fault, each of the two
    # waves i with its part P_i of the velocity Z^-1 T0 / 2, at the speed 1 / k_i,
    # and with twice its traction, the fault moves by
    # (Z_left + Z_right + diag(0, 1 / k)) U = 2 Z_right V_arriving.
    left, right = (
        medium_of({None: values | {"viscosity": 0.0}}, 1) for values in (first, second)
    )
    for conductance in skins:
        column = PorousColumn(left, right, layers, conductance, end)
        before, _, after = (layer[3] for layer in column.layers)
        # K = C^-1 Z, whose eigenvectors are those of the waves
        slownesses, vectors = np.linalg.eig(
            np.linalg.solve(after["stiffness"], after["impedance-at-once"])
        )
        slownesses, vectors = np.real(slownesses), np.real(vectors)
        parts = np.linalg.solve(
            vectors, np.linalg.solve(after["impedance-at-once"], (0.0, -0.5))
        )
        distances = column.times[:, None] / slownesses
        pressures = np.where(distances < 2.0 * width, pulse(distances), 0.0)
        arriving = 2.0 * pressures * parts @ vectors.T @ after["impedance-at-once"]
        total = before["impedance-at-once"] + after["impedance-at-once"]
        if conductance > 0.0:
            total = total + np.diag([0.0, 1.0 / conductance])
            moved = np.linalg.solve(total, arriving.T).T
        else:
            moved = np.outer(arriving[:, 0] / total[0, 0], (1.0, 0.0))
        tractions = (
            moved @ before["impedance-at-once"],
            arriving - moved @ after["impedance-at-once"],
        )
        deviation = 0.0
        for side, traction in zip((-1, 1), tractions):
            found = column.fields(0.0, side)
            deviation = largest(
                deviation,
                np.max(np.abs(found["stress"] - traction[:, 0])) / peak,
                np.max(np.abs(found["pressure"] + traction[:, 1])) / peak,
            )
        check(
            f"P waves at a fault of the conductance {conductance:g} between media "
            "without friction in their pores",
            deviation,
            1e-6,
        )

    # What the column holds at the start is what it holds later, what Darcy's
    # friction and the core of the fault dissipate, and what leaves it at the
    # outflow planes.
    left, right = (medium_of({None: values}, 1) for values in (first, second))
    column = PorousColumn(left, right, layers, 1.0e-7, end)
    held, lost = 0.0, 0.0
    for start, stop, _, _ in column.layers:
        half = 0.5 * (stop - start)
        for node, weight in zip(*np.polynomial.legendre.leggauss(48)):
            found = column.energies(0.5 * (start + stop) + half * node)
            held = held + half * weight * (found["kinetic"] + found["strain"])
            lost = lost + half * weight * found["dissipation-rate"]
    before, after = (column.fields(0.0, side) for side in (-1, 1))
    lost = lost + before["filtration"] * (before["pressure"] - after["pressure"])
    for x, sign in ((-200.0, 1.0), (200.0, -1.0)):
        found = column.fields(x)
        power = found["stress"] * found["velocity"]
        lost = lost + sign * (power - found["pressure"] * found["filtration"])
    steps = 0.5 * (lost[1:] + lost[:-1]) * np.diff(column.times)
    balance = held + np.concatenate(([0.0], np.cumsum(steps)))
    check(
        "the energy of the P waves at a fault that holds the pore fluid back",
        float(np.max(np.abs(balance / balance[0] - 1.0))),
        1e-5,
    )

    # Between equal media, the fault is a plane of symmetry: what it holds back
    # changes neither the normal stress nor the mean of the pore pressures of
    # both sides.
    found = [
        [column.fields(0.0, side) for side in (-1, 1)]
        for column in (
            PorousColumn(left, left, layers, conductance, end) for conductance in skins
        )
    ]
    means = [0.5 * (before["pressure"] + after["pressure"]) for before, after in found]
    check(
        "the mean pore pressure at a fault between equal media",
        float(
            largest(
                *(np.max(np.abs(mean - means[0])) / peak for mean in means[1:]),
                *(
                    np.max(np.abs(sides[0]["stress"] - found[0][0]["stress"])) / peak
                    for sides in found[1:]
                ),
            )
        ),
        1e-9,
    )

    # the friction takes the mean of both pressures or the larger one, less what
    # it adds to the normal stress
    fault = {"s_xx": -140.0e6, "s_xy": 70.0e6, "p": 20.0e6}
    fault |= {"mu_s": 0.677, "mu_d": 0.525, "d_c": 0.08}
    column = PorousColumn(left, right, layers, 0.0, end)
    before, after = (column.fields(0.0, side) for side in (-1, 1))
    deviation = 0.0
    for rule, pressure in (
        ("mean", 0.5 * (before["pressure"] + after["pressure"])),
        ("maximum", np.maximum(before["pressure"], after["pressure"])),
    ):
        loading = Problem(
            {"FL": 16, "strengthPorePressure": rule}, fault, left, right, column=column
        ).loading
        for index in (0, 700, 2000):
            t = column.times[index]
            deviation = largest(
                deviation,
                abs(loading.pore_pressure(t) - 20.0e6 - pressure[index]) / peak,
                abs(loading(t)[0] + 140.0e6 - before["stress"][index]) / peak,
            )
    check("the pore pressure that the friction takes", deviation, 1e-12)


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

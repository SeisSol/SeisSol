# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Plane waves of small amplitude through a damaged solid that a uniform strain
pre-stresses: the stress- and damage-induced anisotropy of Niu, Gabriel, Wolf,
Ulrich, Lyakhovsky and Igel (2025, JGR 130, e2025JB031378, Section 3.3).

The solid branch of the continuum damage model (codegen equations/damage.py,
without breakage) has the stress

    sigma = (lambda0 I1 - gammaR alpha sqrt(I2)) delta
            + (2 mu0 - 2 gammaR xi0 alpha - gammaR alpha xi) eps,

of the total strain eps, I1 its trace, I2 = eps : eps and xi = I1 / sqrt(I2),
with xi0 in the sign of SeisSol (the paper writes -xi0). At a damage alpha that
does not grow (Cd = 0), a perturbation small against the pre-strain sees the
tangent C of that stress at the pre-strain, which is anisotropic, and a
perturbation along x is the one-dimensional system of the components it moves,

    d eps_xx/dt = dv1/dx,  d eps_xy/dt = dv2/dx / 2,  d eps_xz/dt = dv3/dx / 2,
    rho dv_i/dt = d sigma_ix/dx = C_ix,kl d eps_kl/dx,

whose six waves travel with plus and minus the speeds of the acoustic tensor
C_ixkx / rho, the qP, qS and S waves, each with the polarization of its
eigenvector. A perturbation a cos(k x) of these components travels as the sum
of the six. The other components of the strain stay as they are.

Where the material varies along x, the system keeps its form with the tangent
of every point (VaryingColumn), and a perturbation sees the pre-stress only
where that is in equilibrium: sigma_ix of the pre-strain the same at every x.
"""

import numpy as np

#: the pairs of indices of a symmetric tensor in Voigt order, as SeisSol names
#: its components (xx, yy, zz, xy, yz, xz)
VOIGT = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))
VOIGT_NAMES = ("xx", "yy", "zz", "xy", "yz", "xz")

#: the quantities of the system along x, in the order of its matrix
ACTIVE = ("eps_xx", "eps_xy", "eps_xz", "v1", "v2", "v3")
#: the components of the strain that a wave along x leaves alone
PASSIVE = ("eps_yy", "eps_zz", "eps_yz")


def tensor(voigt):
    """The symmetric tensor of the six components `voigt` in Voigt order."""
    result = np.zeros((3, 3), dtype=np.asarray(voigt).dtype)
    for value, (i, j) in zip(voigt, VOIGT):
        result[i, j] = result[j, i] = value
    return result


class DamagedSolid:
    """The solid branch of the damage model of the material `parameters` (the
    names of the material file: lambda0, mu0, gammaR, xi0, rho and eps_xx0 to
    eps_xz0) at the damage `alpha`."""

    def __init__(self, parameters, alpha):
        self.lambda0 = float(parameters["lambda0"])
        self.mu0 = float(parameters["mu0"])
        self.gammaR = float(parameters["gammaR"])
        self.xi0 = float(parameters["xi0"])
        self.rho = float(parameters["rho"])
        self.alpha = float(alpha)
        self.prestrain = tensor(
            [float(parameters.get(f"eps_{name}0", 0.0)) for name in VOIGT_NAMES]
        )

    def stress(self, strain):
        """The stress of the total strain `strain`, a 3x3 array, real or
        complex."""
        i1 = np.trace(strain)
        root = np.sqrt(np.sum(strain * strain))
        xi = i1 / root
        twoMu = (
            2 * self.mu0
            - 2 * self.gammaR * self.xi0 * self.alpha
            - self.gammaR * self.alpha * xi
        )
        return (self.lambda0 * i1 - self.gammaR * self.alpha * root) * np.eye(
            3
        ) + twoMu * strain

    def tangent(self):
        """The tangent C_ijkl of the stress at the pre-strain, by complex
        steps, which are exact to rounding: the stress is analytic away from a
        vanishing strain."""
        step = 1e-30 * max(1.0, float(np.abs(self.prestrain).max()))
        result = np.zeros((3, 3, 3, 3))
        base = self.prestrain.astype(complex)
        for k in range(3):
            for l in range(3):
                bump = np.zeros((3, 3), dtype=complex)
                bump[k, l] += 0.5j * step
                bump[l, k] += 0.5j * step
                result[:, :, k, l] = self.stress(base + bump).imag / step
        return result

    def system(self):
        """The matrix A of the system along x, dq/dt + A dq/dx = 0, of the
        quantities ACTIVE."""
        c = self.tangent()
        matrix = np.zeros((6, 6))
        # the strain rate from the velocity
        matrix[0, 3] = -1.0
        matrix[1, 4] = -0.5
        matrix[2, 5] = -0.5
        # the momentum from the stress: eps_xy stands for eps_xy and eps_yx
        for i in range(3):
            matrix[3 + i, 0] = -c[i, 0, 0, 0] / self.rho
            matrix[3 + i, 1] = -(c[i, 0, 0, 1] + c[i, 0, 1, 0]) / self.rho
            matrix[3 + i, 2] = -(c[i, 0, 0, 2] + c[i, 0, 2, 0]) / self.rho
        return matrix

    def speeds(self):
        """The speeds of the waves along x, ascending, and their eigenvectors
        (columns) in the quantities ACTIVE."""
        values, vectors = np.linalg.eig(self.system())
        if np.abs(values.imag).max() > 1e-9 * np.abs(values).max():
            raise ValueError("the tangent at the pre-strain is not hyperbolic along x")
        order = np.argsort(values.real)
        return values.real[order], vectors.real[:, order]


class PlaneWave:
    """The perturbation q(x, 0) = a cos(k x + phase) of the quantities ACTIVE
    (amplitudes `amplitudes`, a mapping of their names), through the solid
    `solid`, at every point and time."""

    def __init__(self, solid, amplitudes, wavenumber, phase=0.0):
        self.solid = solid
        self.wavenumber = float(wavenumber)
        self.phase = float(phase)
        self.speeds, vectors = solid.speeds()
        start = np.array([float(amplitudes.get(name, 0.0)) for name in ACTIVE])
        # the share of each wave
        self.waves = vectors * np.linalg.solve(vectors, start)

    def at(self, x, t):
        """The quantities ACTIVE at the points `x` and the times `t` (arrays
        of one shape), along a last axis."""
        x = np.asarray(x, dtype=float)
        t = np.asarray(t, dtype=float)
        phases = (
            self.wavenumber * (x[..., None] - self.speeds * t[..., None]) + self.phase
        )
        return np.cos(phases) @ self.waves.T


class VaryingColumn:
    """A perturbation small against the pre-strain of a damaged solid whose
    material varies along x alone, periodically over `length`: the system of
    the module with the tangent K of every point,

        d eps_xx/dt = dv1/dx,  d eps_xy/dt = dv2/dx / 2,  d eps_xz/dt = dv3/dx / 2,
        rho dv_i/dt = d sigma_ix/dx,  sigma_ix = K_ij(x) e_j,

    of e = (eps_xx, eps_xy, eps_xz), K the rows of the tangent at the pre-strain
    of the point (eps_xy standing for eps_xy and eps_yx), in the conservative
    form, as the momentum takes the divergence of the stress. `solids` are the
    solids at the points grid(len(solids), length), `start` the quantities
    ACTIVE there (an array of six rows). Solved by Fourier collocation and the
    classical Runge-Kutta method, with steps of `courant` times the time the
    fastest wave takes between two points: for a material and a perturbation of
    a few harmonics, which the solution keeps, it is exact to rounding."""

    def __init__(self, solids, start, length, courant=0.25):
        self.length = float(length)
        self.points = len(solids)
        self.rho = np.array([solid.rho for solid in solids])
        # sigma_ix = coupling[point, i, j] e_j
        self.coupling = np.zeros((self.points, 3, 3))
        prestress = np.zeros((self.points, 3))
        fastest = 0.0
        for point, solid in enumerate(solids):
            c = solid.tangent()
            for i in range(3):
                self.coupling[point, i, 0] = c[i, 0, 0, 0]
                self.coupling[point, i, 1] = c[i, 0, 0, 1] + c[i, 0, 1, 0]
                self.coupling[point, i, 2] = c[i, 0, 0, 2] + c[i, 0, 2, 0]
            prestress[point] = solid.stress(solid.prestrain)[:, 0]
            fastest = max(fastest, float(np.abs(solid.speeds()[0]).max()))
        spread = np.abs(prestress - prestress.mean(axis=0)).max()
        if spread > 1e-12 * np.abs(prestress).max():
            raise ValueError(
                "the pre-stress is not in equilibrium along x: sigma_ix varies by "
                f"{spread:.3g}"
            )
        # the derivative of a mode, without the one of the highest frequency,
        # which a real function takes as a cosine
        self.wavenumbers = (
            2.0 * np.pi * np.fft.fftfreq(self.points, d=self.length / self.points)
        )
        self.derivative = 1j * self.wavenumbers
        if self.points % 2 == 0:
            self.derivative[self.points // 2] = 0.0
        self.step = courant * self.length / self.points / fastest
        self.time = 0.0
        self.state = np.array(start, dtype=float)
        if self.state.shape != (len(ACTIVE), self.points):
            raise ValueError(
                "the start has to give the quantities ACTIVE at the points"
            )

    @staticmethod
    def grid(points, length):
        """The points of a column of `points` points over `length`."""
        return np.arange(points) * (float(length) / points)

    def _differentiate(self, values):
        return np.fft.ifft(self.derivative * np.fft.fft(values, axis=-1), axis=-1).real

    def _rate(self, state):
        rate = np.empty_like(state)
        velocity = self._differentiate(state[3:])
        rate[0] = velocity[0]
        rate[1] = 0.5 * velocity[1]
        rate[2] = 0.5 * velocity[2]
        stress = np.einsum("pij,jp->ip", self.coupling, state[:3])
        rate[3:] = self._differentiate(stress) / self.rho
        return rate

    def advance(self, until):
        """Runs the column on to the time `until`."""
        span = float(until) - self.time
        if span < 0.0:
            raise ValueError("the column runs forward only")
        steps = int(np.ceil(span / self.step)) if span > 0.0 else 0
        for _ in range(steps):
            dt = span / steps
            k1 = self._rate(self.state)
            k2 = self._rate(self.state + 0.5 * dt * k1)
            k3 = self._rate(self.state + 0.5 * dt * k2)
            k4 = self._rate(self.state + dt * k3)
            self.state = self.state + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        self.time = float(until)

    def at(self, x):
        """The quantities ACTIVE at the points `x` at the time the column has
        run to, along a last axis: the trigonometric interpolant of the
        points."""
        coefficients = np.fft.fft(self.state, axis=-1) / self.points
        phases = np.exp(
            1j * np.multiply.outer(np.asarray(x, dtype=float), self.wavenumbers)
        )
        return (phases @ coefficients.T).real

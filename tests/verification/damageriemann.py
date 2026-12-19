# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Riemann problems of the damaged solid along x, solved by finite volumes.

The solid branch of the continuum damage model (see damagewave.py) at a damage
alpha that does not grow, along x, is the system

    d eps_xx/dt = dv1/dx,  d eps_xy/dt = dv2/dx / 2,  d eps_xz/dt = dv3/dx / 2,
    rho dv_i/dt = d sigma_ix(eps0 + eps)/dx,

of the quantities ACTIVE (a perturbation eps of the pre-strain eps0), whose
flux is nonlinear: the speeds of its waves follow the direction of the strain.
It has no closed form for a Riemann problem, so the reference is a solution of
finite volumes on a fine grid, of second order (MUSCL with the minmod limiter,
SSP Runge-Kutta of second order), with a flux that dissipates enough to pick
the entropy solution; refining it shows how far it is from the limit.

The flux of a face is one of
- local: the largest speed of the waves along x of both sides times the jump,
  which the reference takes;
- rusanov: as the nonlinear solver of SeisSol, with its bound of the
  compressional waves of every direction (codegen equations/damage.py,
  waveSpeedStatements), the larger of both sides;
- upwind: the Godunov flux of the nonlinear solver of SeisSol
  (SolverSetup::writeUpwindDissipation): the families of the isotropic medium
  of the reference moduli (the undamaged ones), the pressure family scaled
  with the bound of the compressional waves, the shear one with the isotropic
  shear speed, each the larger of both sides;
- pvm2: a polynomial viscosity matrix of the second degree in the Jacobian,
  (lambda^2 + A^2) / (2 lambda), with lambda the bound of rusanov and A the
  Jacobian of the mean state: no eigenvectors, and never less than |A|;
- roe: |A| of the Jacobian of the mean state, by its eigenvectors.
"""

import numpy as np

#: the components of the stress of a face of normal x, in the order of ACTIVE
TRACTION = ((0, 0), (0, 1), (0, 2))


class Column:
    """The system along x of the damaged solid `solid` (damagewave.DamagedSolid)."""

    def __init__(self, solid):
        self.solid = solid

    def strain(self, q):
        """The total strains of the states `q` (..., 6) as (..., 3, 3) arrays."""
        eps = np.broadcast_to(self.solid.prestrain, q.shape[:-1] + (3, 3)).copy()
        eps[..., 0, 0] += q[..., 0]
        eps[..., 0, 1] += q[..., 1]
        eps[..., 1, 0] += q[..., 1]
        eps[..., 0, 2] += q[..., 2]
        eps[..., 2, 0] += q[..., 2]
        return eps

    def stress(self, q):
        """The stresses of the states `q`, vectorised."""
        s = self.solid
        eps = self.strain(q)
        i1 = np.trace(eps, axis1=-2, axis2=-1)
        root = np.sqrt(np.sum(eps * eps, axis=(-2, -1)))
        xi = i1 / root
        twoMu = 2 * s.mu0 - 2 * s.gammaR * s.xi0 * s.alpha - s.gammaR * s.alpha * xi
        sigma = twoMu[..., None, None] * eps
        diagonal = s.lambda0 * i1 - s.gammaR * s.alpha * root
        for i in range(3):
            sigma[..., i, i] += diagonal
        return sigma

    def flux(self, q):
        """The flux of the states `q`: dq/dt + d flux(q)/dx = 0."""
        sigma = self.stress(q)
        result = np.empty_like(q)
        result[..., 0] = -q[..., 3]
        result[..., 1] = -0.5 * q[..., 4]
        result[..., 2] = -0.5 * q[..., 5]
        for k, (i, j) in enumerate(TRACTION):
            result[..., 3 + k] = -sigma[..., i, j] / self.solid.rho
        return result

    def acoustic(self, q):
        """The acoustic tensor of the normal x over the density at the states `q`,
        from the tangent C = lambda0 d d + 2 mu I + X (d m + m d - xi m m), with
        m the direction of the strain and X = -gammaR alpha."""
        s = self.solid
        eps = self.strain(q)
        i1 = np.trace(eps, axis1=-2, axis2=-1)
        root = np.sqrt(np.sum(eps * eps, axis=(-2, -1)))
        xi = i1 / root
        mu = s.mu0 - s.gammaR * s.xi0 * s.alpha - 0.5 * s.gammaR * s.alpha * xi
        big = -s.gammaR * s.alpha
        w = eps[..., :, 0] / root[..., None]
        n = np.zeros(q.shape[:-1] + (3,))
        n[..., 0] = 1.0
        gamma = (s.lambda0 + mu)[..., None, None] * n[..., :, None] * n[..., None, :]
        gamma += mu[..., None, None] * np.eye(3)
        gamma += big * (
            n[..., :, None] * w[..., None, :]
            + w[..., :, None] * n[..., None, :]
            - xi[..., None, None] * w[..., :, None] * w[..., None, :]
        )
        return gamma / s.rho

    def speed(self, q):
        """The largest speed of the waves along x at the states `q`."""
        return np.sqrt(np.linalg.eigvalsh(self.acoustic(q))[..., -1])

    def bounds(self, q):
        """The squares of the speeds that bound the compressional waves of every
        direction and of the isotropic shear waves at the states `q`, as the
        nonlinear solver of SeisSol forms them (codegen equations/damage.py,
        waveSpeedStatements), without breakage."""
        s = self.solid
        eps = self.strain(q)
        i1 = np.trace(eps, axis1=-2, axis2=-1)
        root = np.sqrt(np.sum(eps * eps, axis=(-2, -1)))
        xi = i1 / root
        twoMu = 2 * s.mu0 - 2 * s.gammaR * s.xi0 * s.alpha - s.gammaR * s.alpha * xi
        mixed = -s.gammaR * s.alpha
        r = np.sqrt(np.maximum(2.0 * (3.0 - xi * xi), 0.0))
        lower, upper = (xi - r) / 3.0, (xi + r) / 3.0
        vertex = np.clip(xi / np.maximum(xi * xi, 1e-30), lower, upper)

        def directional(a):
            return mixed * (2.0 * a - xi * a * a)

        excess = np.maximum(
            np.maximum(directional(lower), directional(upper)), directional(vertex)
        )
        pSquared = np.maximum(
            np.maximum((s.lambda0 + twoMu + excess) / s.rho, 0.5 * twoMu / s.rho), 0.0
        )
        sSquared = np.maximum(0.5 * twoMu / s.rho, 0.0)
        return pSquared, sSquared

    def jacobian(self, q):
        """The Jacobian A of the flux at the states `q`, (..., 6, 6)."""
        gamma = self.acoustic(q)
        # the traction over the density of a strain of the quantities: eps_xy and
        # eps_xz stand for both of their entries, whence the factor two, and
        # dsigma_ix/deps_kx is the acoustic tensor
        result = np.zeros(q.shape[:-1] + (6, 6))
        result[..., 0, 3] = -1.0
        result[..., 1, 4] = -0.5
        result[..., 2, 5] = -0.5
        result[..., 3:, 0] = -gamma[..., :, 0]
        result[..., 3:, 1] = -2.0 * gamma[..., :, 1]
        result[..., 3:, 2] = -2.0 * gamma[..., :, 2]
        return result


def _minmod(a, b):
    return np.where(a * b > 0, np.sign(a) * np.minimum(np.abs(a), np.abs(b)), 0.0)


def solve(
    column,
    left,
    right,
    length,
    cells,
    end,
    flux="rusanov",
    order=2,
    cfl=0.4,
    sample=None,
):
    """The Riemann problems of the states `left` (x < 0) and `right` (x > 0) on
    the periodic interval [-length/2, length/2), which repeats them at the ends,
    by `cells` finite volumes of the flux `flux`, up to the time `end`. With
    `sample`, a callable of the time and the cell averages that is called at
    every step, its results are returned; else the cell averages at `end`."""
    dx = length / cells
    centers = -0.5 * length + (np.arange(cells) + 0.5) * dx
    q = np.where(
        centers[:, None] < 0, np.asarray(left)[None, :], np.asarray(right)[None, :]
    )
    q = q.astype(float)

    def rate(q):
        if order == 2:
            slope = _minmod(q - np.roll(q, 1, axis=0), np.roll(q, -1, axis=0) - q)
        else:
            slope = np.zeros_like(q)
        ql = q + 0.5 * slope  # the left state of the face to the right of each cell
        qr = np.roll(q - 0.5 * slope, -1, axis=0)
        fl, fr = column.flux(ql), column.flux(qr)
        jump = qr - ql
        if flux == "local":
            a = np.maximum(column.speed(ql), column.speed(qr))
            numerical = 0.5 * (fl + fr) - 0.5 * a[:, None] * jump
        elif flux == "rusanov":
            a = np.sqrt(np.maximum(column.bounds(ql)[0], column.bounds(qr)[0]))
            numerical = 0.5 * (fl + fr) - 0.5 * a[:, None] * jump
        elif flux == "upwind":
            numerical = 0.5 * (fl + fr) - 0.5 * _upwind_dissipation(
                column, ql, qr, jump
            )
        elif flux == "pvm2":
            a = np.sqrt(np.maximum(column.bounds(ql)[0], column.bounds(qr)[0]))
            mean = column.jacobian(0.5 * (ql + qr))
            squared = np.einsum("...ij,...jk,...k->...i", mean, mean, jump)
            numerical = 0.5 * (fl + fr) - 0.5 * (a[:, None] ** 2 * jump + squared) / (
                2 * a[:, None]
            )
        elif flux == "roe":
            mean = column.jacobian(0.5 * (ql + qr))
            values, vectors = np.linalg.eig(mean)
            values, vectors = values.real, vectors.real
            inverse = np.linalg.inv(vectors)
            absolute = np.einsum(
                "...ij,...j,...jk->...ik", vectors, np.abs(values), inverse
            )
            numerical = 0.5 * (fl + fr) - 0.5 * np.einsum(
                "...ij,...j->...i", absolute, jump
            )
        else:
            raise ValueError(flux)
        return -(numerical - np.roll(numerical, 1, axis=0)) / dx

    t = 0.0
    samples = []
    if sample is not None:
        samples.append(sample(t, q))
    while t < end - 1e-15 * end:
        speed = column.speed(q).max()
        dt = min(cfl * dx / speed, end - t)
        stage = q + dt * rate(q)
        q = 0.5 * (q + stage + dt * rate(stage))
        t += dt
        if sample is not None:
            samples.append(sample(t, q))
    return samples if sample is not None else q


def _upwind_dissipation(column, ql, qr, jump):
    """The dissipation of the Godunov flux of the nonlinear solver of SeisSol
    (SolverSetup::writeUpwindDissipation), for the normal x: each family of the
    isotropic medium of the reference moduli scaled with the larger of the
    bounds of its waves on both sides. The strain rows read the jump of the
    transported stress, over the reference modulus of their family."""
    s = column.solid
    lam, mu = s.lambda0, s.mu0  # the reference moduli: those of the undamaged solid
    (pl, sl), (pr, sr) = column.bounds(ql), column.bounds(qr)
    p = np.sqrt(np.maximum(pl, pr))
    shear = np.sqrt(np.maximum(sl, sr))
    dsigma = (
        -(column.flux(qr) - column.flux(ql))[..., 3:] * s.rho
    )  # the jump of the traction
    result = np.zeros_like(jump)
    result[..., 0] = p * dsigma[..., 0] / (lam + 2 * mu)
    result[..., 1] = shear * 0.5 * dsigma[..., 1] / mu
    result[..., 2] = shear * 0.5 * dsigma[..., 2] / mu
    result[..., 3] = p * jump[..., 3]
    result[..., 4] = shear * jump[..., 4]
    result[..., 5] = shear * jump[..., 5]
    return result

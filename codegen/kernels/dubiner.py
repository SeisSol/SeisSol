# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The basis functions of the reference cell (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1) and of the
reference face (0, 0), (1, 0), (0, 1), as src/Core/Numerical/BasisFunction.h defines and orders them,
and rules that integrate over the two.

The matrices of the kernels are read from files; this is for those that are computed here.
"""

import numpy as np


def count(degree, dim=3):
    """Return the number of polynomials of up to the given degree in `dim` variables."""
    result = 1
    for d in range(dim):
        result = result * (degree + 1 + d) // (1 + d)
    return result


def _jacobi(n, a, x, y):
    """Return y^n P_n^(a, 0)(x / y) and its derivatives by x and y (see Functions.cpp)."""
    before = (np.zeros_like(x), np.zeros_like(x), np.zeros_like(x))
    now = (np.ones_like(x), np.zeros_like(x), np.zeros_like(x))
    for m in range(1, n + 1):
        if m == 1:
            first, second, third = 0.5 * a, 1.0 + 0.5 * a, 0.0
        else:
            c = 2.0 * m + a
            scale = 2.0 * m * (m + a) * (c - 2.0)
            first = (c - 1.0) * a * a / scale
            second = (c - 1.0) * c * (c - 2.0) / scale
            third = 2.0 * (m + a - 1.0) * (m - 1.0) * c / scale
        line = first * y + second * x
        after = (
            line * now[0] - third * y * y * before[0],
            second * now[0] + line * now[1] - third * y * y * before[1],
            first * now[0]
            + line * now[2]
            - third * (2.0 * y * before[0] + y * y * before[2]),
        )
        before, now = now, after
    return now


def sample(degree, points):
    """Return the functions of up to the given degree (points x functions) at the points (rows),
    and their gradients (points x functions x 3)."""
    xi, eta, zeta = np.asarray(points, dtype=float).T
    r, s, t = 2 * xi - 1 + eta + zeta, 2 * eta - 1 + zeta, 2 * zeta - 1
    sigma, theta, one = 1 - eta - zeta, 1 - zeta, np.ones_like(xi)
    values, gradients = [], []
    for total in range(degree + 1):
        for k in range(total + 1):
            for j in range(total - k + 1):
                i = total - j - k
                f, fr, fsigma = _jacobi(i, 0, r, sigma)
                g, gs, gtheta = _jacobi(j, 2 * i + 1, s, theta)
                h, ht, _ = _jacobi(k, 2 * i + 2 * j + 2, t, one)
                values.append(f * g * h)
                gradients.append(
                    np.stack(
                        [
                            2 * fr * g * h,
                            ((fr - fsigma) * g + 2 * f * gs) * h,
                            ((fr - fsigma) * g + f * (gs - gtheta)) * h
                            + 2 * f * g * ht,
                        ],
                        axis=-1,
                    )
                )
    return np.stack(values, axis=1), np.stack(gradients, axis=1)


def sampleFace(degree, points):
    """Return the functions of the reference triangle (0, 0), (1, 0), (0, 1) of up to the given
    degree at the points (rows): points x functions."""
    xi, eta = np.asarray(points, dtype=float).T
    one = np.ones_like(xi)
    return np.stack(
        [
            _jacobi(total - j, 0, 2 * xi - 1 + eta, 1 - eta)[0]
            * _jacobi(j, 2 * (total - j) + 1, 2 * eta - 1, one)[0]
            for total in range(degree + 1)
            for j in range(total + 1)
        ],
        axis=1,
    )


def rule(degree, dim=3):
    """Return points (rows) and weights that integrate polynomials of the given degree exactly over
    the reference triangle (dim = 2) or the reference cell (dim = 3)."""
    # the degree that the collapse of the cube adds goes to the rules of the lines
    x, w = np.polynomial.legendre.leggauss((degree + dim - 1) // 2 + 1)
    x, w = (x + 1) / 2, w / 2
    if dim == 2:
        a, b = (c.ravel() for c in np.meshgrid(x, x, indexing="ij"))
        weights = np.outer(w, w).ravel() * (1 - b)
        return np.stack([a * (1 - b), b], axis=1), weights
    a, b, c = (d.ravel() for d in np.meshgrid(x, x, x, indexing="ij"))
    weights = np.einsum("i,j,k->ijk", w, w, w).ravel() * (1 - b) * (1 - c) ** 2
    return (
        np.stack([a * (1 - b) * (1 - c), b * (1 - c), c], axis=1),
        weights,
    )

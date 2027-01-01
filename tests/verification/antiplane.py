# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Antiplane and in-plane ruptures, and faults that open, by a spectral
boundary integral method.

This is the exact solution of the ruptures on fault2d-periodic. The fault is
the plane x = 0 between two halves of the same isotropic solid, of the shear
modulus mu and the shear wave speed c, and slips along z only, uniformly
along z. The solid is periodic along y over the length L, so that the slip
delta(y, t) is a Fourier series in y, and each of its modes, of the wave
number k, sends out the antiplane wave of that mode on both sides. In the
Laplace domain, the traction it leaves on the fault is

    tau_k = -(mu / 2) gamma delta_k,    gamma = sqrt(s^2 / c^2 + k^2),

which splits into the radiation damping -eta V, eta = mu / (2 c), and the
stress that the slip of the past transfers along the fault,

    f_k(t) = -(mu |k| / 2) [delta_k(t) - int_0^t C(|k| c t') V_k(t - t') dt'],

C(T) = int_T^inf J1(u) / u du (Perrin, Rice and Zheng, 1995; Lapusta et al.,
2000). Where the solid is periodic along x as well, over the width W, the
fault repeats at x = n W, and gamma becomes gamma coth(gamma W / 2): every
image adds, from the time tau_n = n W / c on,

    -(mu / c) [V_k(t - tau_n) + int_tau_n^t G_n'(t') V_k(t - t') dt'
               + a^2 int_tau_n^t G_n(t') delta_k(t - t') dt'],

with a = c |k| and G_n(t') = J0(a sqrt(t'^2 - tau_n^2)), whose Laplace
transform is exp(-tau_n c gamma) / (c gamma): the image is the time domain
form of -(mu / c) (s^2 + a^2) times it, applied to delta_k.

Every point of the fault then solves the problem of fault1d, with the
traction tau_load + f and the images in place of tau_load, here with linear
slip weakening (FL=16, or FL=2), its proxy of thermal pressurization
(FL=1058) and its Prakash-Clifton regularization (FL=6, or FL=16 with
prakashClifton=1), each with the instantaneous healing of SeisSol, one of the
rate-and-state laws FL=3, 4, 7 and 103, or an imposed slip rate, FL=33 and 34;
slip weakening, but for the proxy, and rate and state with thermal
pressurization or without. The slip rate is linear between the steps of the
integration, and the slip its integral; the images take the slip as linear
between the steps as well, which differs from that integral by the square of
the step. A step advances the state of the law, the accumulated slip of slip
weakening, with the regularization also the regularized strength, or psi of
rate and state, in closed form at the mean slip rate of the step, as SeisSol
does, and solves the friction law together with the transfer, which depends on
the slip rate of the step through delta_k(t) and the first weight of the
convolution, by fixed-point iteration; with thermal pressurization, together
with the pore pressure, from the frictional heating of
fault1d.ThermalPressurization, mean over the step.
Besides the slip rate, the slip and the traction, the solution
holds what the fault receivers take from their Gauss point: the friction
coefficient, the accumulated slip, the largest slip rate so far, the state,
the pore pressure and the temperature, and the times of the rupture and of
the dynamic stress.

Off the fault, at 0 < x < W, the displacement of a mode is

    u_k = (delta_k / 2) sinh(gamma (W / 2 - x)) / sinh(gamma W / 2)
        = (delta_k / 2) sum_n [exp(-gamma (x + n W)) - exp(-gamma ((n + 1) W - x))],

what the fault and its images send out over the distances d = x + n W and
(n + 1) W - x, n >= 0; where the solid extends to infinity along x, it is
sign(x) (delta_k / 2) exp(-gamma |x|). exp(-gamma d) is the propagator
P_d f = f(t - tau) - int_tau^t a tau J1(a R) / R f(t - t') dt' of the delay
tau = d / c, R = sqrt(t'^2 - tau^2), and gamma exp(-gamma d) is 1 / c times
the kernel of an image of that delay: the velocity is the sum of the
+-P_d V_k / 2, the stress mu du/dy is i k mu u_k, and mu du/dx is
-(mu / 2 c) times the sum of the images of all distances.

An in-plane rupture (Inplane) slips along y, and sends out P waves, of the
speed c_p = r c, as well as S waves. With the potentials of the two, a slip
of the mode leaves at the distance d of the fault (Geubelle and Rice, 1995)

    sigma_xy = -(mu / 2) (c^2 / s^2) [(k^2 + beta^2)^2 / beta e^(-beta d)
                                      - 4 k^2 alpha e^(-alpha d)] delta_k,

beta = sqrt(s^2 / c^2 + k^2) and alpha = sqrt(s^2 / c_p^2 + k^2), whereas in
a solid of one medium, the slip leaves the normal stress on the fault as it
is. On the fault, d = 0, this is the radiation damping and

    f_k(t) = -mu |k| kappa [delta_k(t) - int_0^t C_II(|k| c t') V_k(t - t') dt'],

kappa = 1 - 1 / r^2, with the kernel C_II of _inplane_transfer_kernel, whose
static part is the stiffness mu |k| / (2 (1 - nu)) of mode II. Taken apart
into the waves of each speed, the factor c^2 / s^2 leaves parts that grow
with t^2 and cancel only together; as a sum over the speeds c' between c and
c_p instead, the difference of the two waves is a near field, which acts
between their arrivals only and is bounded:

    sigma_xy = -(mu / 2) [(s / c^2) e^(-beta d) / beta V_k
                          + 4 k^2 c^2 L(Q_d) delta_k],

L(Q_d) = (beta e^(-beta d) - alpha e^(-alpha d)) / s^2, the Laplace transform
of Q_d(t) = t [F(w_P) - F(w_S)] - t / d while only the P wave has arrived,
with F' = [w J0(|k| w) + |k| d^2 J1(|k| w)] / (w^2 + d^2)^(3/2), w_P =
sqrt(c_p^2 t^2 - d^2), and w_S = sqrt(c^2 t^2 - d^2) once the S wave has
arrived, 0 before. An image adds the first term as an antiplane image does,
of the S waves, and 4 k^2 c^3 Q_d in place of a^2 G_n, from the arrival of
its P wave on. Off the fault, the velocity along y is the sum of the
+-P_d V_k / 2 of the S waves and of k^2 c^2 E_d V_k, with E_d the near field
of (e^(-beta d) - e^(-alpha d)) / s^2, -d t [F(w_P) - F(w_S)] with
F' = w J0(|k| w) / (w^2 + d^2)^(3/2), and the displacement accordingly; the
velocity along x is i k [c^2 Q_d V_k - (c / 2) G_d V_k], with G_d the G_n of
the distance d, the same from both sides; the divergence is
i k (c^2 / c_p^2) P'_d delta_k, with the propagator P' of the P waves;
sigma_xy is the sum of the images of all distances, without their factor 2;
and sigma_zz = lambda div u, sigma_yy = sigma_zz + 2 mu i k u_y and
sigma_xx = 2 (lambda + mu) div u - sigma_yy. What is odd in x, u_y and the
normal stresses, takes the sign of the side.

A fault that opens (Opening), whose two sides move apart along x by the gap
delta, sends out both waves as well. It leaves no shear traction on the fault,
and at the distance d

    sigma_xx = -(mu / 2) (c^2 / s^2) [(k^2 + beta^2)^2 / alpha e^(-alpha d)
                                      - 4 k^2 beta e^(-beta d)] delta_k
             = -(mu / 2) [(s / c^2) e^(-alpha d) / alpha V_k
                          + 4 kappa k^2 e^(-alpha d) / alpha delta_k
                          - 4 k^2 c^2 L(Q_d) delta_k].

On the fault, this is the radiation damping of the P waves, eta = rho c_p / 2,
and the f_k of the in-plane slip, whose stiffness it shares, with the kernel C_I
of _opening_transfer_kernel in place of C_II. An image adds the first term as an
antiplane image does, of the P waves, for the factor -2 eta, and
4 k^2 c^2 [kappa G_d - (c^2 / c_p) Q_d] in place of a^2 G_n, with the G_d of the
P waves. Off the fault, the velocity along x is the sum of the +-P'_d V_k / 2 and
-+k^2 c^2 E_d V_k, which is odd in x; the one along y is
i k [c^2 Q_d - (1 / 2 - c^2 / c_p^2) c_p G_d] V_k; c_p div u is
-1 / 2 times the first term of the images of all distances, without their factor
2 eta, less k^2 c^2 G_d delta_k; and sigma_xy is
+-i k mu [P'_d - P_d - 2 k^2 c^2 E_d] delta_k, with the normal stresses as above.
The gap takes the place of the slip, and in place of a friction law, the normal
stress of an open fault is what its bond leaves (fault1d.FaultOpening), after all
the opening there has been. Where the two sides meet again, they do so at a
speed: the opening rate and the normal stress jump, which the method takes as
linear over a step.

Where a rupture front arrives, the slip rate rises as the square root of the
time since, and its largest deviation converges as the square root of the
spacing of the points. For fault2d-antiplane, with the two steps per time step
of the case that the comparison takes, the slip rate with 1024 points along y
deviates from the one with 2048 by up to 2.5e-2 of its largest value and the
slip by up to 7e-5, while half the step changes them by 5e-4 and 2e-6; with
the other laws, 2048 points change the slip rate by 4.5e-3 to 2.2e-2 and the
slip by up to 2.8e-5, and half the step, with the aging law, by 1.6e-4 and
7e-7. The self-test holds the method against a uniform slip across periodic
faults, with healing and without, the finite differences of a mode of a given
slip, on the fault and off it, antiplane and in plane, and of a given opening,
cracks that grow from a point at a constant speed, sliding (Kostrov, 1964;
Burridge, 1973) and opening (Broberg, 1960), a row of cracks at rest
(Westergaard, 1939), the quadrature of the images of a constant slip rate, the
images of a mode that decays within a fraction of the period, the forced
rupture front of fault1d.Front, and the uniform slip of every other law, and a
uniform opening, against fault1d.Problem, with what the Gauss points report.

The integration needs scipy, for the Bessel functions.
"""

import itertools
import math
import re
from pathlib import Path

import fault1d
import numpy as np

# Gauss-Legendre nodes and weights on [0, 1], for the weights of the kernels:
# over a radian of a Bessel function, they are exact to 6e-10
_NODES, _WEIGHTS = np.polynomial.legendre.leggauss(4)
_NODES = 0.5 * (_NODES + 1.0)
_WEIGHTS = 0.5 * _WEIGHTS


def scipy_loads():
    """Whether the modules of scipy that the method takes are there and load.
    Beside a numpy that it was not built for, scipy is installed and can be
    imported, but its modules cannot."""
    try:
        from scipy import fft, integrate, sparse, special  # noqa: F401
    except (ImportError, AttributeError, ValueError):
        return False
    return True


def _transfer_kernel(argument):
    """C(T) = int_T^inf J1(u) / u du = 1 - int_0^T J0(u) du + J1(T)."""
    from scipy import special

    integral, _ = special.itj0y0(argument)
    return 1.0 - integral + special.j1(argument)


def _delayed_kernels(a, delay):
    """The kernels a wave of the speed c leaves at the distance d from its
    arrival on, at the delay tau = d / c, for the wave numbers of a = c |k|
    (see the description of the module), by name:

        image       G_d = J0(a R), R = sqrt(t'^2 - tau^2),
        slope       G_d' = -a J1(a R) t' / R,
        propagator  a tau J1(a R) / R, of P_d,
        Q           c t' [F(c R) - 1 / d], c times the part of the wave in Q_d,
        E           -d t' F(c R), its part in E_d, with the F of E_d.

    Each is a pair (terms, start). In R, in which the kernels oscillate
    evenly, a term (n, factor, function) stands for the integrand
    factor function(R, t') J_n(a R) dR, with the factor per wave number, and
    the terms add up to the kernel times dt', where `start` is None, or else
    to dF, with the kernel t' F and F = start at the arrival."""
    return {
        "image": (((0, 1.0, lambda r, t: r / t),), None),
        "slope": (((1, -a, lambda r, t: np.ones(r.size)),), None),
        "propagator": (((1, a * delay, lambda r, t: 1.0 / t),), None),
        "Q": (
            (
                (0, 1.0, lambda r, t: r / t**3),
                (1, a * delay * delay, lambda r, t: 1.0 / t**3),
            ),
            -1.0 / delay,
        ),
        "E": (((0, -delay, lambda r, t: r / t**3),), 0.0),
    }


def _delayed_weights(a, delay, step, count, names, chunk=32):
    """The weights of the kernels `names` of _delayed_kernels, per kernel an
    array (2, wave numbers, count): the integrals of the kernel against the
    hat functions of the nodes j step, j = 0 .. count - 1, and against their
    rising halves alone, which the node at t' = t takes.

    The integration runs in R on pieces of at most a radian of the fastest
    mode, of which a step of t' spans many right after the arrival. All the
    kernels take the same points, and so the same Bessel functions. Where the
    kernel is t' F, every dF counts with the integral of t' against the hats
    over the rest of its step, and F as it is at the start of a step with
    that over the whole step."""
    from scipy import sparse, special

    kernels = _delayed_kernels(a, delay)
    weights = [np.zeros((2, a.size, count)) for _ in names]
    first = int(math.floor(delay / step))
    if first >= count - 1:
        return weights
    lower = np.arange(first, count - 1) * step
    upper = lower + step
    arrival = np.maximum(lower, delay)
    radius_low = np.sqrt(arrival**2 - delay**2)
    radius_high = np.sqrt(np.maximum(upper**2 - delay**2, 0.0))
    pieces = np.ceil(float(np.max(a)) * (radius_high - radius_low)).astype(int)
    pieces = np.maximum(pieces, 1)
    owner = np.repeat(np.arange(lower.size), pieces)
    within = np.arange(owner.size) - np.repeat(np.cumsum(pieces) - pieces, pieces)
    width = ((radius_high - radius_low) / pieces)[owner, None]
    radius = (radius_low[owner, None] + (within[:, None] + _NODES) * width).ravel()
    weight = (_WEIGHTS * width).ravel()
    owner = np.repeat(owner, _NODES.size)
    time = np.sqrt(radius * radius + delay * delay)

    def hats(t, low, high):
        """The rising and the falling half of the hats at t."""
        return (t - low) / step, (high - t) / step

    def rest(t, low, high):
        """The integrals of t' against both from t to the end of the step."""
        since, left = hats(t, low, high)
        square = 1.0 + since * (1.0 + since)
        return (
            step * left * (0.5 * low * (1.0 + since) + step * square / 3.0),
            step * left * left * (0.5 * high - step * left / 3.0),
        )

    def per_step(values):
        """The sums over the points of each step, as a matrix."""
        points = np.arange(owner.size)
        return sparse.csr_matrix(
            (values, (owner, points)), shape=(lower.size, owner.size)
        )

    prepared = []
    for name in names:
        terms, start = kernels[name]
        measures = hats if start is None else rest
        rising, falling = measures(time, lower[owner], upper[owner])
        matrices = []
        for order, factor, function in terms:
            values = weight * function(radius, time)
            matrices.append(
                (
                    order,
                    np.broadcast_to(factor, a.shape),
                    per_step(values * rising),
                    per_step(values * falling),
                    per_step(values),
                )
            )
        prepared.append((matrices, start))
    whole = rest(arrival, lower, upper)

    # in chunks of modes, which bounds the memory of the modes times the points
    for part in (slice(low, low + chunk) for low in range(0, a.size, chunk)):
        x = radius[:, None] * a[None, part]
        bessel = (special.j0(x), special.j1(x))
        for target, (matrices, start) in zip(weights, prepared):
            rising = falling = gain = 0.0
            for order, factor, by_rising, by_falling, by_step in matrices:
                rising = rising + factor[part] * (by_rising @ bessel[order])
                falling = falling + factor[part] * (by_falling @ bessel[order])
                if start is not None:
                    gain = gain + factor[part] * (by_step @ bessel[order])
            if start is not None:
                # F at the start of the steps
                before = np.full(gain.shape, start)
                before[1:] += np.cumsum(gain[:-1], axis=0)
                rising = rising + before * whole[0][:, None]
                falling = falling + before * whole[1][:, None]
            target[0, part, first + 1 :] += rising.T
            target[1, part, first + 1 :] += rising.T
            target[0, part, first:-1] += falling.T
    return weights


def _hat_halves(kernel, step, count):
    """The integrals of kernel(t') against the hat functions of the nodes
    j step, j = 0 .. count - 1: their rising halves, below the node, and
    their falling halves, above it, each (wave numbers, nodes)."""
    lower = np.arange(count - 1) * step
    upper = lower + step
    rising, falling = 0.0, 0.0
    for node, weight in zip(_NODES, _WEIGHTS):
        t = lower + node * step
        values = kernel(t) * (weight * step)
        rising = rising + values * (t - lower) / step
        falling = falling + values * (upper - t) / step
    shape = np.shape(rising)[:-1] + (count,)
    up, down = np.zeros(shape), np.zeros(shape)
    up[..., 1:] = rising
    down[..., :-1] = falling
    return up, down


def _convolve(weights, values):
    """sum_j w_j f(t - j step) per node of time, summed over the modes, with
    the weights and the rising halves of _delayed_weights, of which the node
    at t' = t takes the latter; f is zero before t = 0."""
    from scipy import fft

    whole, rising = weights
    count = values.shape[1]
    size = fft.next_fast_len(2 * count - 1, real=True)
    spectrum = np.zeros(size // 2 + 1, dtype=complex)
    # in chunks of modes, which bounds the memory of the transforms
    for part in (slice(low, low + 64) for low in range(0, values.shape[0], 64)):
        spectrum += np.einsum(
            "km,km->m",
            fft.rfft(whole[part], size, axis=1),
            fft.rfft(values[part], size, axis=1),
        )
    return fft.irfft(spectrum, size)[:count] + values[:, 0] @ (rising - whole)


def _delayed(values, delay, step):
    """f(t - tau) per node of time, linear between the nodes and zero before
    t = 0."""
    time = np.arange(values.size) * step
    return np.interp(time - delay, time, values, left=0.0)


def _smooth_step(t, rise):
    """fault1d.smooth_step for arrays."""
    t, rise = np.broadcast_arrays(
        np.asarray(t, dtype=float), np.asarray(rise, dtype=float)
    )
    inside = (t > 0.0) & (t < rise) & (rise > 0.0)
    safe_t = np.where(inside, t, 0.5)
    safe_rise = np.where(inside, rise, 1.0)
    value = np.exp((safe_t - safe_rise) ** 2 / (safe_t * (safe_t - 2.0 * safe_rise)))
    return np.where(inside, value, np.where(t >= rise, 1.0, 0.0))


def _smooth_step_rate(t, rise):
    """fault1d.smooth_step_rate for arrays."""
    t, rise = np.broadcast_arrays(
        np.asarray(t, dtype=float), np.asarray(rise, dtype=float)
    )
    inside = (t > 0.0) & (t < rise) & (rise > 0.0)
    safe_t = np.where(inside, t, 0.5)
    safe_rise = np.where(inside, rise, 1.0)
    product = safe_t * (safe_t - 2.0 * safe_rise)
    value = np.exp((safe_t - safe_rise) ** 2 / product)
    rate = value * (
        -2.0 * safe_rise * safe_rise * (safe_t - safe_rise) / (product * product)
    )
    return np.where(inside, rate, 0.0)


def _yoffe_rate(t, tau_s, tau_r):
    """fault1d._yoffe_convolution of the rate, for arrays: the pieces between
    the kinks of the triangle, at s = t - 2 tau_s, t - tau_s and t, in
    ascending order of the angle phi of s = tau_r sin^2(phi), each by the
    same Gauss-Legendre rule."""
    t, tau_s, tau_r = np.broadcast_arrays(
        np.asarray(t, dtype=float),
        np.asarray(tau_s, dtype=float),
        np.asarray(tau_r, dtype=float),
    )
    nodes, weights = fault1d._GAUSS_NODES, fault1d._GAUSS_WEIGHTS

    def angle(s):
        return np.arcsin(np.sqrt(np.clip(s / tau_r, 0.0, 1.0)))

    breaks = (
        np.zeros(t.shape),
        angle(t - 2.0 * tau_s),
        angle(t - tau_s),
        angle(t),
        np.full(t.shape, 0.5 * math.pi),
    )
    total = np.zeros(t.shape)
    for low, high in zip(breaks[:-1], breaks[1:]):
        half = 0.5 * (high - low)[..., None]
        phi = 0.5 * (high + low)[..., None] + half * nodes
        u = t[..., None] - tau_r[..., None] * np.sin(phi) ** 2
        width = tau_s[..., None]
        triangle = np.where(
            u <= 0.0,
            0.0,
            np.where(u <= width, u, np.maximum(2.0 * width - u, 0.0)) / (width * width),
        )
        total += np.sum(weights * half * np.cos(phi) ** 2 * triangle, axis=-1)
    return 4.0 / math.pi * total


def _first_crossings(time, values, threshold):
    """fault1d._first_crossing per column of `values`, against a threshold
    per column or one for all, NaN where the values stay below it."""
    threshold = np.broadcast_to(threshold, values.shape[1:])
    above = values >= threshold
    reached = above.any(axis=0)
    index = np.argmax(above, axis=0)
    columns = np.arange(values.shape[1])
    before = values[np.maximum(index - 1, 0), columns]
    after = values[index, columns]
    with np.errstate(divide="ignore", invalid="ignore"):
        fraction = np.where(
            after != before, (threshold - before) / (after - before), 1.0
        )
    previous = time[np.maximum(index - 1, 0)]
    crossing = np.where(
        index == 0, time[0], previous + fraction * (time[index] - previous)
    )
    return np.where(reached, crossing, np.nan)


def fault_along(model, dynamic_rupture, y):
    """The parameters of the fault at the points (0, y, 0) as the solver
    takes them: per easi parameter an array along y, and the parameters of
    the parameter file, with lowercase names, under the key None."""
    import easimodel

    rows = [easimodel.evaluate_at(model, (0.0, float(value), 0.0)) for value in y]
    if any(row is None for row in rows):
        raise fault1d.Unsupported("the fault is not given everywhere along y")
    fault = {name: np.array([row[name] for row in rows]) for name in rows[0]}
    fault[None] = {key.lower(): value for key, value in dynamic_rupture.items()}
    return fault


class Antiplane:
    """The spectral boundary integral method of an antiplane rupture on the
    plane x = 0.

    `medium` is the isotropic fault1d.Medium of both sides, `length` the
    period L along y, `width` the period W along x, or None for a solid that
    extends to infinity along x, and `count` the number of points along y,
    which start at y = -L / 2 + `offset`.
    """

    # the direction of the slip, in its y and z components
    axis = "z"
    direction = np.array((0.0, 1.0))
    # the jump of the velocity and the one of the displacement in a solution
    jumps = ("slip-rate", "slip")
    # the nodes of time of the shortest blocks of the past (see _memory), a
    # power of two
    block = 32

    def __init__(self, medium, length, width=None, count=512, offset=0.0):
        if not medium.is_isotropic():
            raise fault1d.Unsupported("the spectral method takes an isotropic solid")
        self.mu = float(medium.stiffness[3, 3])
        self.speed = math.sqrt(self.mu / medium.rho)
        # the fastest wave, which reaches farthest, and the one that takes the
        # traction of the radiation damping eta V away from the fault
        self.fastest = self.carrier = self.speed
        self.eta = 0.5 * self.mu / self.speed
        self.length, self.width, self.count = length, width, count
        self.y = -0.5 * length + offset + np.arange(count) * (length / count)
        self.k = 2.0 * math.pi / length * np.arange(count // 2 + 1)
        # what a slip that has come to rest takes from the traction, per slip
        self.stiffness = 0.5 * self.mu * self.k

    def _direct_kernel(self, argument):
        """The transfer kernel at the arguments c |k| t'."""
        return _transfer_kernel(argument)

    def _image_weights(self, distance, step, count):
        """The weights of an image of the fault at `distance`, those of the
        slip rate after the wave has arrived and those of the slip, each as
        _delayed_weights, for -2 eta times what they add to the traction."""
        a = self.speed * self.k
        slope, image = _delayed_weights(
            a, distance / self.speed, step, count, ("slope", "image")
        )
        return slope, (a * a)[:, None] * image

    def _weights(self, step, steps):
        """The weights of what the slip of the past transfers, of the fault
        and all its images: per mode, of the slip rate and the slip, and node
        of time before the current one."""
        count = steps + 1
        rising, falling = _hat_halves(
            lambda t: self._direct_kernel(self.speed * self.k[:, None] * t), step, count
        )
        direct = np.stack((rising + falling, rising))
        # the weight of t' = 0, which the slip rate of the current node takes
        self.current = direct[0, :, 0]
        kinds = 1 if self.width is None else 2
        # the hat of the node at t' = t counts with its rising half only
        weights = np.zeros((2, self.k.size, kinds, count))
        weights[:, :, 0] = self.stiffness[:, None] * direct
        self.delays = []
        if self.width is not None:
            if not self.width / self.fastest > step:
                raise fault1d.Unsupported(
                    "the step is not shorter than the time a wave takes across the period"
                )
            n = 1
            while n * self.width / self.fastest < steps * step:
                image = self._image_weights(n * self.width, step, count)
                self.delays.append(n * self.width / self.carrier)
                for kind, each in enumerate(image):
                    weights[:, :, kind] -= 2.0 * self.eta * each
                n += 1
        self.weights, self.ends = weights
        # the slip rate and the slip so far, their real and imaginary parts,
        # and what they transfer to the nodes to come (see _memory)
        self.past = np.zeros((self.k.size, kinds, 2, count))
        self.later = np.zeros((self.k.size, 2, count))
        self.spectra = {}

    def _memory(self, rate_k, slip_k, n, step):
        """What the slip up to t_n transfers to t_{n+1}, per mode, but for the
        weight of t' = 0; to be called for n = 0, 1, ...

        The latest nodes add up directly, and all before them in blocks, by
        Fourier transforms (Hairer, Lubich and Schlichte, 1985): once the
        first half of a block of 2, 4, 8, ... times `block` nodes is known,
        what it transfers to all of the second half goes to self.later."""
        from scipy import fft

        node = n + 1
        count = self.past.shape[-1]
        for past, values in zip(self.past.swapaxes(0, 1), (rate_k, slip_k)):
            past[:, 0, n], past[:, 1, n] = values[:, n].real, values[:, n].imag
        latest = node - node % self.block
        if latest == node:
            half = node & -node
            size = 2 * half
            if size not in self.spectra:
                self.spectra[size] = fft.rfft(self.weights[..., :size], size)
            known = fft.rfft(self.past[..., node - half : node], size)
            sent = fft.irfft(
                np.einsum("kqf,kqcf->kcf", self.spectra[size], known), size
            )
            end = min(node + half, count)
            self.later[..., node:end] += sent[..., half : half + end - node]
        parts = self.later[..., node] + np.einsum(
            "kqm,kqcm->kc",
            self.weights[..., node - latest : 0 : -1],
            self.past[..., latest:node],
        )
        # the hat of the node at t' = t counts with its rising half only
        surplus = self.weights[..., node] - self.ends[..., node]
        parts -= np.einsum("kq,kqc->kc", surplus, self.past[..., 0])
        memory = parts[:, 0] + 1j * parts[:, 1]
        t = node * step
        for delay in self.delays:
            if delay >= t:
                break
            # V at t - delay, linear between the steps
            position = (t - delay) / step
            lower = min(int(math.floor(position)), n)
            fraction = position - lower
            upper = min(lower + 1, n)
            memory -= (2.0 * self.eta) * (
                (1.0 - fraction) * rate_k[:, lower] + fraction * rate_k[:, upper]
            )
        return memory

    def _transfer(self, slip_k, rate_k, memory):
        """The stress the slip transfers at t_{n+1}, per mode, from the slip
        and the slip rate of t_{n+1} and what _memory gives."""
        return memory - self.stiffness * (slip_k - self.current * rate_k)

    def transfer(self, rate_k, slip_k, step):
        """The stress that a given slip transfers along the fault, per mode
        and step, from its slip rate and its slip per mode and step; it starts
        from rest."""
        steps = rate_k.shape[1] - 1
        self._weights(step, steps)
        result = np.zeros_like(rate_k)
        for n in range(steps):
            memory = self._memory(rate_k, slip_k, n, step)
            result[:, n + 1] = self._transfer(
                slip_k[:, n + 1], rate_k[:, n + 1], memory
            )
        return result

    def solve(self, fault, end, step, iterations=50):
        """Integrate up to `end` with steps of `step`.

        `fault` gives the parameters of the fault at the points along y, as
        fault_along does. Returns the times and, per time and point, the slip
        rate along the axis of the slip, z here, the slip, the shear traction
        along it and the normal stress, which the slip leaves as the loading
        gives it, the
        friction coefficient, the accumulated slip and the largest slip rate
        so far, and with rate and state the state psi; with thermal
        pressurization, the normal stress is the effective one, and the pore
        pressure, as SeisSol states it (-p), and the temperature come along;
        and per point the times the fault ruptures, where the slip rate first
        reaches fault1d.RUPTURE_SLIP_RATE, and weakens (see the weakened
        method of the law), NaN where it does not.
        """
        steps = int(round(end / step))
        self._weights(step, steps)
        friction = _friction_law(fault, self.axis)
        loading = _Loading(fault, self.axis)
        thermal = None
        if int(fault[None].get("thermalpress", 0)):
            if not friction.takes_pore_pressure:
                raise fault1d.Unsupported(
                    "thermal pressurization takes slip weakening or rate and state"
                )
            thermal = _ThermalPressurization(fault)
            thermal.prepare(step, steps, self.count)
        if int(fault[None].get("dilatancy", 0)):
            raise fault1d.Unsupported("the dilatancy has a solution on fault1d only")
        if int(fault[None].get("faultopening", 0)):
            raise fault1d.Unsupported(
                "a fault that both slips and opens has a solution on fault1d only"
            )
        if "rs_weakeningtemp" in fault[None]:
            raise fault1d.Unsupported(
                "a weakening temperature has a solution on fault1d only"
            )
        if float(fault[None].get("rs_weakeningexponent", 1.0)) != 1.0:
            raise fault1d.Unsupported(
                "contacts that melt have a solution on fault1d only"
            )

        modes = self.k.size
        rate_k = np.zeros((modes, steps + 1), dtype=complex)
        slip_k = np.zeros((modes, steps + 1), dtype=complex)
        rate = np.zeros((steps + 1, self.count))
        slip = np.zeros((steps + 1, self.count))
        traction = np.zeros((steps + 1, self.count))
        normal_stress = np.zeros((steps + 1, self.count))
        coefficient = np.zeros((steps + 1, self.count))
        # the state of rate and state, which the solution reports
        states = np.zeros((steps + 1, self.count))
        time = np.arange(steps + 1) * step

        # the pore pressure p, which lowers the compression of the normal
        # stress, from its initial value p_0 = -tp_iniPressure on
        pressure = 0.0
        if thermal is not None:
            pressure = -thermal.pore_pressure
            pore = np.full((steps + 1, self.count), thermal.pore_pressure)
            temperature = np.full((steps + 1, self.count), thermal.t0)
        shear, normal = loading(0.0)
        state = friction.initial_state(shear, normal + pressure)
        rate[0] = friction.rate(shear, normal + pressure, state, 0.0, self.eta)
        rate_k[:, 0] = np.fft.rfft(rate[0])
        traction[0] = shear - self.eta * rate[0]
        normal_stress[0] = normal + pressure
        coefficient[0] = friction.friction(state, rate[0], 0.0, normal + pressure)
        reported = isinstance(friction, _RateAndState)
        if reported:
            states[0] = state

        for n in range(steps):
            t = time[n + 1]
            memory = self._memory(rate_k, slip_k, n, step)
            shear, normal = loading(t)
            # what rounding leaves of the traction, which the slip rate takes
            # divided by eta, bounds how closely the iteration can settle
            settled = 1e-12 * max(1.0, np.max(np.abs(shear)) / self.eta)
            if thermal is not None:
                thermal.begin()
                heated = np.abs(traction[n] * rate[n])

            def heating(guess, transfer):
                # the mean heating of the step, with the traction of the end
                # that the slip rate leaves
                ending = np.abs((shear + transfer - self.eta * guess) * guess)
                return 0.5 * (heated + ending)

            guess = rate[n]
            for _ in range(iterations):
                new_slip = slip[n] + 0.5 * step * (rate[n] + guess)
                new_state = friction.advance(
                    state, rate[n], guess, step, t, normal + pressure
                )
                transfer_k = self._transfer(
                    np.fft.rfft(new_slip), np.fft.rfft(guess), memory
                )
                transfer = np.fft.irfft(transfer_k, self.count)
                if thermal is not None:
                    _, rise = thermal.changes(heating(guess, transfer))
                    pressure = rise - thermal.pore_pressure
                update = friction.rate(
                    shear + transfer, normal + pressure, new_state, t, self.eta, guess
                )
                change = np.max(np.abs(update - guess))
                guess = update
                if change <= max(settled, 1e-12 * np.max(np.abs(guess))):
                    break
            else:
                raise fault1d.Unsupported(f"the step at t = {t:.6g} does not settle")
            rate[n + 1] = guess
            slip[n + 1] = slip[n] + 0.5 * step * (rate[n] + guess)
            state = friction.advance(state, rate[n], guess, step, t, normal + pressure)
            rate_k[:, n + 1] = np.fft.rfft(rate[n + 1])
            slip_k[:, n + 1] = np.fft.rfft(slip[n + 1])
            traction[n + 1] = shear + transfer - self.eta * rate[n + 1]
            if thermal is not None:
                current = heating(guess, transfer)
                warming, rise = thermal.changes(current)
                pressure = rise - thermal.pore_pressure
                thermal.record(current)
                pore[n + 1] = -pressure
                temperature[n + 1] = thermal.t0 + warming
            normal_stress[n + 1] = normal + pressure
            coefficient[n + 1] = friction.friction(
                state, rate[n + 1], t, normal + pressure
            )
            if reported:
                states[n + 1] = state
        speed = np.abs(rate)
        accumulated = np.zeros(rate.shape)
        accumulated[1:] = np.cumsum(0.5 * step * (speed[1:] + speed[:-1]), axis=0)
        solution = {
            "time": time,
            "slip-rate": rate,
            "slip": slip,
            "traction": traction,
            "normal-stress": normal_stress,
            "friction": coefficient,
            "accumulated-slip": accumulated,
            "peak-slip-rate": np.maximum.accumulate(speed, axis=0),
            "rupture-time": _first_crossings(time, speed, fault1d.RUPTURE_SLIP_RATE),
        }
        if reported:
            solution["state"] = states
        if isinstance(friction, _ImposedSlipRate):
            # the traction the fault would carry if it were welded
            solution["locked-traction"] = traction + self.eta * rate
        if thermal is not None:
            solution["pore-pressure"] = pore
            solution["temperature"] = temperature
        solution["dynamic-stress-time"] = friction.weakened(solution)
        return solution

    def _sources(self, x, end):
        """The distances from which the fault and its images reach the point
        at x before `end`, each with the sign of the displacement it sends
        there (see the description of the module)."""
        if self.width is None:
            if x == 0.0:
                raise fault1d.Unsupported("the point lies on the fault")
            return [(abs(x), math.copysign(1.0, x))]
        offset = x % self.width
        if min(offset, self.width - offset) <= 1e-9 * self.width:
            raise fault1d.Unsupported("the point lies on the fault")
        sources = []
        n = 0
        reach = self.fastest * end
        while min(offset, self.width - offset) + n * self.width < reach:
            for distance, sign in (
                (offset + n * self.width, 1.0),
                ((n + 1) * self.width - offset, -1.0),
            ):
                if distance < reach:
                    sources.append((distance, sign))
            n += 1
        return sources

    def _modes_at(self, solution, y):
        """The modes of the slip rate, the slip and their derivatives along y
        at y, per wave number and time of the solution, which add up to them:
        off the fault, the field is smooth along y, as the modes of the front
        decay away from it, so that its Fourier series holds at any y."""
        # the real Fourier series at y, of the modes of numpy.fft.rfft
        factor = np.full(self.k.size, 2.0)
        factor[0] = 1.0
        if self.count % 2 == 0:
            factor[-1] = 1.0
        factor = factor * np.exp(1j * self.k * (y - self.y[0])) / self.count
        modes = []
        for name in self.jumps:
            values = factor[:, None] * np.fft.rfft(solution[name], axis=1).T
            modes += [values.real, -self.k[:, None] * values.imag]
        return modes

    def radiated(self, solution, x, y):
        """The particle velocity (x, y, z) and the stress (ordered as
        fault1d.VOIGT) that the slip of `solution` leaves at the point (x, y),
        per time of the solution, as the receivers record them: without the
        initial stress."""
        time = solution["time"]
        step = time[1] - time[0]
        rate, _, slip, slip_along = self._modes_at(solution, y)
        rate_sum, along_sum = rate.sum(axis=0), slip_along.sum(axis=0)
        a = self.speed * self.k
        # the weights of all the faults add up, with the sign of what is odd in x
        propagator, slope, image = (np.zeros((2, *rate.shape)) for _ in range(3))
        velocity, along, across = (np.zeros(time.size) for _ in range(3))
        for distance, sign in self._sources(x, time[-1]):
            delay = distance / self.speed
            if not delay > step:
                raise fault1d.Unsupported(
                    "the point lies closer to the fault than a wave travels in a step"
                )
            weights = _delayed_weights(
                a, delay, step, time.size, ("propagator", "slope", "image")
            )
            propagator += sign * weights[0]
            slope += weights[1]
            image += weights[2]
            arrived = _delayed(rate_sum, delay, step)
            velocity += 0.5 * sign * arrived
            along += 0.5 * sign * _delayed(along_sum, delay, step)
            across += arrived
        velocity -= 0.5 * _convolve(propagator, rate)
        along -= 0.5 * _convolve(propagator, slip_along)
        across += _convolve(slope, rate) + _convolve((a * a)[:, None] * image, slip)

        velocities = np.zeros((time.size, 3))
        velocities[:, 2] = velocity
        stress = np.zeros((time.size, 6))
        stress[:, fault1d.VOIGT.index("yz")] = self.mu * along
        stress[:, fault1d.VOIGT.index("xz")] = -(0.5 * self.mu / self.speed) * across
        return velocities, stress


def _difference_kernel(argument, ratio):
    """What the difference of the S and the P waves leaves in the transfer
    kernels of the slip in the plane and of the opening, in T = c_s |k| t:

        Ji0(T) - Ji0(r T) / r^2 + T J0(T) - T J0(r T) / r - T^2 (C(T) - C(r T)),

    with Ji0 the integral of J0 from 0 and the antiplane kernel C, whose Laplace
    transform is (2 / p^3) [sqrt(p^2 + 1) - sqrt(p^2 + r^2) / r]. The terms in T
    and T^2 cancel to an oscillation of the order sqrt(T)."""
    from scipy import special

    integral, _ = special.itj0y0(argument)
    integral_p, _ = special.itj0y0(ratio * argument)
    return (
        integral
        - integral_p / (ratio * ratio)
        + argument * special.j0(argument)
        - argument * special.j0(ratio * argument) / ratio
        - argument
        * argument
        * (_transfer_kernel(argument) - _transfer_kernel(ratio * argument))
    )


def _inplane_transfer_kernel(argument, ratio):
    """C_II(T), the transfer kernel of an in-plane slip in T = c_s |k| t, at
    the ratio r = c_p / c_s of the wave speeds, from C_II(0) = 1 to 0:

        1 + J1(T) / (2 kappa) - D(T) / kappa,

    kappa = 1 - 1 / r^2 and D the kernel of _difference_kernel, whose Laplace
    transform in p = s / (c_s |k|) is (1 / p) [1 - Q(p) / (2 kappa)],
    Q(p) = (2 + p^2)^2 / (p^2 sqrt(p^2 + 1)) - (4 / r) sqrt(p^2 + r^2) / p^2 - p."""
    from scipy import special

    kappa = 1.0 - 1.0 / (ratio * ratio)
    waves = special.j1(argument) / (2.0 * kappa)
    return 1.0 + waves - _difference_kernel(argument, ratio) / kappa


def _opening_transfer_kernel(argument, ratio):
    """C_I(T), the transfer kernel of an opening, as _inplane_transfer_kernel,
    from C_I(0) = 1 to 0:

        1 + r^2 J1(r T) / (2 kappa) - 2 Ji0(r T) + D(T) / kappa,

    Ji0 the integral of J0 from 0, whose Laplace transform is that of C_II with
    Q(p) = r (2 + p^2)^2 / (p^2 sqrt(p^2 + r^2)) - 4 sqrt(p^2 + 1) / p^2 - r p."""
    from scipy import special

    kappa = 1.0 - 1.0 / (ratio * ratio)
    integral, _ = special.itj0y0(ratio * argument)
    waves = ratio * ratio * special.j1(ratio * argument) / (2.0 * kappa)
    return 1.0 + waves - 2.0 * integral + _difference_kernel(argument, ratio) / kappa


class Inplane(Antiplane):
    """The spectral boundary integral method of an in-plane rupture on the
    plane x = 0, which slips along y (see the description of the module), in
    the arguments of Antiplane."""

    axis = "y"
    direction = np.array((1.0, 0.0))

    def __init__(self, medium, length, width=None, count=512, offset=0.0):
        super().__init__(medium, length, width, count, offset)
        self.lam = float(medium.stiffness[0, 1])
        self.fastest = math.sqrt((self.lam + 2.0 * self.mu) / medium.rho)
        self.ratio = self.fastest / self.speed
        self.kappa = 1.0 - 1.0 / (self.ratio * self.ratio)
        self.stiffness = self.mu * self.kappa * self.k

    def _direct_kernel(self, argument):
        return _inplane_transfer_kernel(argument, self.ratio)

    def _waves(self, distance, step, count, shear, pressure):
        """The weights of the kernels `shear` of the S wave from `distance`
        and `pressure` of its P wave (see _delayed_weights)."""
        return (
            _delayed_weights(c * self.k, distance / c, step, count, names)
            for c, names in ((self.speed, shear), (self.fastest, pressure))
        )

    def _image_weights(self, distance, step, count):
        """As Antiplane._image_weights; the slip of an image transfers from the
        arrival of its P wave on, its slip rate from that of its S wave."""
        (slope, near_s), (near_p,) = self._waves(
            distance, step, count, ("slope", "Q"), ("Q",)
        )
        near = near_p / self.fastest - near_s / self.speed
        return slope, (4.0 * self.k**2 * self.speed**3)[:, None] * near

    def radiated(self, solution, x, y):
        """As Antiplane.radiated (see the description of the module)."""
        time = solution["time"]
        step = time[1] - time[0]
        rate, rate_along, slip, slip_along = self._modes_at(solution, y)
        rate_sum, along_sum = rate.sum(axis=0), slip_along.sum(axis=0)
        c_s, c_p, mu, lam = self.speed, self.fastest, self.mu, self.lam
        # the weights of all the faults add up, with the sign of what is odd in x
        shear_wave, pressure_wave, near_e, near_q, image, slope = (
            np.zeros((2, *rate.shape)) for _ in range(6)
        )
        # the velocity along y, du_y/dy, div u and sigma_xy
        velocity_y, along, divergence, across = (np.zeros(time.size) for _ in range(4))
        for distance, sign in self._sources(x, time[-1]):
            delay, early = distance / c_s, distance / c_p
            if not early > step:
                raise fault1d.Unsupported(
                    "the point lies closer to the fault than a wave travels in a step"
                )
            of_shear, of_pressure = self._waves(
                distance,
                step,
                time.size,
                ("propagator", "E", "Q", "image", "slope"),
                ("propagator", "E", "Q"),
            )
            shear_wave += sign * of_shear[0]
            pressure_wave += sign * of_pressure[0]
            near_e += sign * (of_pressure[1] - of_shear[1])
            near_q += of_pressure[2] / c_p - of_shear[2] / c_s
            image += of_shear[3]
            slope += of_shear[4]
            arrived = _delayed(rate_sum, delay, step)
            velocity_y += 0.5 * sign * arrived
            along += 0.5 * sign * _delayed(along_sum, delay, step)
            divergence += sign * _delayed(along_sum, early, step)
            across += arrived / c_s
        near = (self.k * c_s)[:, None] ** 2
        odd = near * near_e - 0.5 * shear_wave
        velocity_y += _convolve(odd, rate)
        along += _convolve(odd, slip_along)
        velocity_x = _convolve(c_s * c_s * near_q - 0.5 * c_s * image, rate_along)
        divergence -= _convolve(pressure_wave, slip_along)
        divergence *= c_s * c_s / (c_p * c_p)
        across += _convolve(slope / c_s, rate) + _convolve(4.0 * near * near_q, slip)

        velocity = np.zeros((time.size, 3))
        velocity[:, 0] = velocity_x
        velocity[:, 1] = velocity_y
        normal_y = lam * divergence + 2.0 * mu * along
        stress = np.zeros((time.size, 6))
        stress[:, fault1d.VOIGT.index("xx")] = 2.0 * (lam + mu) * divergence - normal_y
        stress[:, fault1d.VOIGT.index("yy")] = normal_y
        stress[:, fault1d.VOIGT.index("zz")] = lam * divergence
        stress[:, fault1d.VOIGT.index("xy")] = -0.5 * mu * across
        return velocity, stress


class Opening(Inplane):
    """The spectral boundary integral method of a fault on the plane x = 0 that
    opens and does not slip (see the description of the module), in the arguments
    of Antiplane. By symmetry, there is no shear traction on the fault then."""

    axis = "x"
    jumps = ("opening-rate", "gap")

    def __init__(self, medium, length, width=None, count=512, offset=0.0):
        super().__init__(medium, length, width, count, offset)
        self.carrier = self.fastest
        self.eta = 0.5 * medium.rho * self.fastest

    def _direct_kernel(self, argument):
        return _opening_transfer_kernel(argument, self.ratio)

    def _image_weights(self, distance, step, count):
        """As Antiplane._image_weights, from the arrival of the P wave on."""
        (near_s,), (slope, image, near_p) = self._waves(
            distance, step, count, ("Q",), ("slope", "image", "Q")
        )
        near = near_p / self.fastest - near_s / self.speed
        transfer = self.kappa * image - (self.speed**2 / self.fastest) * near
        return slope, (4.0 * (self.k * self.speed) ** 2)[:, None] * transfer

    def solve(self, fault, end, step, iterations=50):
        """Integrate up to `end` with steps of `step`, for the parameters `fault`
        of Antiplane.solve.

        Returns the times and, per time and point, the opening rate, the gap
        between the two sides, all the opening there has been, the normal stress
        and the friction coefficient of linear slip weakening, which the opening
        weakens as a slip does; and per point the times the fault ruptures, where
        the opening rate first reaches fault1d.RUPTURE_SLIP_RATE, and weakens,
        where the opening reaches d_c, NaN where it does not.

        Where the two sides meet again, in the course of a step, the gap and the
        opening rate vanish at the end of it.
        """
        bond = _Bond(fault)
        loading = _Loading(fault, "y")
        if np.any(loading.shear != 0.0) or any(
            np.any(shear != 0.0) for _, shear, *_ in loading.sources
        ):
            raise fault1d.Unsupported("a fault that opens takes no shear traction")
        steps = int(round(end / step))
        self._weights(step, steps)
        time = np.arange(steps + 1) * step
        rate, gap, opened, normal_stress = np.zeros((4, steps + 1, self.count))
        rate_k, gap_k = np.zeros((2, self.k.size, steps + 1), dtype=complex)

        _, normal = loading(0.0)
        rate[0] = np.maximum(normal - bond.tension(opened[0], gap[0]), 0.0) / self.eta
        rate_k[:, 0] = np.fft.rfft(rate[0])
        normal_stress[0] = normal - self.eta * rate[0]
        for n in range(steps):
            memory = self._memory(rate_k, gap_k, n, step)
            _, normal = loading(time[n + 1])
            # see Antiplane.solve
            settled = 1e-12 * max(1.0, np.max(np.abs(normal)) / self.eta)
            halfway = gap[n] + 0.5 * step * rate[n]
            opened_so_far = opened[n] + 0.5 * step * np.maximum(rate[n], 0.0)
            guess, width = rate[n], halfway + 0.5 * step * rate[n]
            touches = np.zeros(self.count, dtype=bool)
            for _ in range(iterations):
                transfer_k = self._transfer(
                    np.fft.rfft(width), np.fft.rfft(guess), memory
                )
                welded = normal + np.fft.irfft(transfer_k, self.count)
                moved = opened_so_far + 0.5 * step * np.maximum(guess, 0.0)
                update = (welded - bond.tension(moved, width)) / self.eta
                width = halfway + 0.5 * step * update
                # what has come to touch stays so unless something pulls it apart,
                # lest it alternate between the two, as the opening rate jumps
                touches = (width <= 0.0) | (touches & (update <= 0.0))
                update = np.where(touches, 0.0, update)
                width = np.where(touches, 0.0, width)
                change = np.max(np.abs(update - guess))
                guess = update
                if change <= max(settled, 1e-12 * np.max(np.abs(guess))):
                    break
            else:
                raise fault1d.Unsupported(
                    f"the step at t = {time[n + 1]:.6g} does not settle"
                )
            rate[n + 1], gap[n + 1] = guess, width
            opened[n + 1] = opened_so_far + 0.5 * step * np.maximum(guess, 0.0)
            rate_k[:, n + 1] = np.fft.rfft(guess)
            gap_k[:, n + 1] = np.fft.rfft(width)
            normal_stress[n + 1] = welded - self.eta * guess
        return {
            "time": time,
            "opening-rate": rate,
            "gap": gap,
            "accumulated-opening": opened,
            "normal-stress": normal_stress,
            "friction": bond.friction(opened),
            "rupture-time": _first_crossings(
                time, np.abs(rate), fault1d.RUPTURE_SLIP_RATE
            ),
            "dynamic-stress-time": _first_crossings(time, opened, bond.d_c),
        }

    def radiated(self, solution, x, y):
        """As Antiplane.radiated (see the description of the module)."""
        time = solution["time"]
        step = time[1] - time[0]
        rate, rate_along, gap, gap_along = self._modes_at(solution, y)
        rate_sum, along_sum = rate.sum(axis=0), gap_along.sum(axis=0)
        c_s, c_p, mu, lam = self.speed, self.fastest, self.mu, self.lam
        # the weights of all the faults add up, with the sign of what is odd in x
        shear_wave, pressure_wave, near_e, near_q, image, slope = (
            np.zeros((2, *rate.shape)) for _ in range(6)
        )
        # the velocity along x, sigma_xy / mu and c_p div u
        velocity_x, across, divergence = (np.zeros(time.size) for _ in range(3))
        for distance, sign in self._sources(x, time[-1]):
            delay, early = distance / c_s, distance / c_p
            if not early > step:
                raise fault1d.Unsupported(
                    "the point lies closer to the fault than a wave travels in a step"
                )
            of_shear, of_pressure = self._waves(
                distance,
                step,
                time.size,
                ("propagator", "E", "Q"),
                ("propagator", "E", "Q", "image", "slope"),
            )
            shear_wave += sign * of_shear[0]
            pressure_wave += sign * of_pressure[0]
            near_e += sign * (of_pressure[1] - of_shear[1])
            near_q += of_pressure[2] / c_p - of_shear[2] / c_s
            image += of_pressure[3]
            slope += of_pressure[4]
            arrived = _delayed(rate_sum, early, step)
            velocity_x += 0.5 * sign * arrived
            across += sign * (
                _delayed(along_sum, early, step) - _delayed(along_sum, delay, step)
            )
            divergence -= 0.5 * arrived
        near = (self.k * c_s)[:, None] ** 2
        velocity_x -= _convolve(0.5 * pressure_wave + near * near_e, rate)
        across -= _convolve(pressure_wave - shear_wave + 2.0 * near * near_e, gap_along)
        divergence -= _convolve(0.5 * slope, rate) + _convolve(near * image, gap)
        # the displacement along y, per derivative of the gap along y
        parallel = c_s * c_s * near_q - 0.5 * c_p * (1.0 - 2.0 / self.ratio**2) * image
        velocity_y = _convolve(parallel, rate_along)
        along = -_convolve((self.k * self.k)[:, None] * parallel, gap)

        velocity = np.zeros((time.size, 3))
        velocity[:, 0] = velocity_x
        velocity[:, 1] = velocity_y
        normal_z = lam * divergence / c_p
        normal_y = normal_z + 2.0 * mu * along
        stress = np.zeros((time.size, 6))
        stress[:, fault1d.VOIGT.index("xx")] = (
            2.0 * (lam + mu) * divergence / c_p - normal_y
        )
        stress[:, fault1d.VOIGT.index("yy")] = normal_y
        stress[:, fault1d.VOIGT.index("zz")] = normal_z
        stress[:, fault1d.VOIGT.index("xy")] = mu * across
        return velocity, stress


class _Bond:
    """The tension that a fault without a slip takes, as fault1d.FaultOpening,
    and the friction coefficient of linear slip weakening (FL=16, or FL=2), per
    point."""

    def __init__(self, fault):
        law = int(fault[None].get("fl", 16))
        if law not in (2, 16):
            raise fault1d.Unsupported(
                f"a fault that opens takes slip weakening here, not FL={law}"
            )
        if "forced_rupture_time" in fault:
            raise fault1d.Unsupported("a forced opening has a solution on fault1d only")
        self.mu_s, self.mu_d, self.d_c = fault["mu_s"], fault["mu_d"], fault["d_c"]
        self.strength = fault.get("tensile_strength", 0.0)
        self.distance = fault.get("tensile_dc", self.d_c)
        self.loss = fault.get("gap_pressureLoss", 0.0)
        self.width = fault.get("gap_pressureLossWidth", 1.0)

    def tension(self, opened, gap):
        """The normal stress of the open fault, after the opening `opened` so
        far, at the width `gap`."""
        share = np.maximum(1.0 - opened / self.distance, 0.0)
        return self.strength * share + self.loss * np.clip(gap / self.width, 0.0, 1.0)

    def friction(self, opened):
        """The friction coefficient after a slip or an opening by `opened`."""
        weakening = np.minimum(opened / self.d_c, 1.0)
        return self.mu_s - (self.mu_s - self.mu_d) * weakening


class _Loading:
    """The shear traction along `axis`, z for an antiplane and y for an
    in-plane rupture, and the normal stress on the welded fault, per point:
    the initial stress and the nucleations, as fault1d.Loading."""

    def __init__(self, fault, axis="z"):
        parameters = fault[None]
        size = np.shape(
            next(value for name, value in fault.items() if name is not None)
        )
        other = "y" if axis == "z" else "z"

        def field(name):
            values = fault.get(name)
            return np.zeros(size) if values is None else values

        tractions = (
            "T_n",
            "T_s",
            "T_d",
            "Pn0",
            "Ts0",
            "Td0",
            "Tnuc_n",
            "Tnuc_s",
            "Tnuc_d",
        )
        if any(name in fault for name in tractions):
            raise fault1d.Unsupported(
                "tractions in fault coordinates are not supported"
            )
        if np.any(field(f"s_x{other}") != 0.0):
            raise fault1d.Unsupported(f"the rupture takes no traction along {other}")
        self.normal = field("s_xx")
        self.shear = field(f"s_x{axis}")
        self.sources = []
        count = int(parameters.get("nucleationcount", 1))
        for index in range(count):
            suffix = "" if index == 0 else str(index + 1)
            prefix = f"nuc{suffix}_"
            if not any(f"{prefix}{c}" in fault for c in ("xx", "xy", "xz")):
                continue
            if np.any(field(f"{prefix}x{other}") != 0.0):
                raise fault1d.Unsupported(
                    f"the rupture takes no traction along {other}"
                )
            rise = fault.get(f"nuc{suffix}_rise_time")
            if rise is None:
                rise = float(parameters.get(f"t{suffix}_0", 0.0))
            onset = fault.get(f"nuc{suffix}_onset")
            if onset is None:
                onset = float(parameters.get(f"s{suffix}_0", 0.0))
            self.sources.append(
                (field(f"{prefix}xx"), field(f"{prefix}x{axis}"), onset, rise)
            )

    def __call__(self, t):
        normal, shear = self.normal, self.shear
        for dn, dz, onset, rise in self.sources:
            fraction = _smooth_step(t - onset, rise)
            normal = normal + fraction * dn
            shear = shear + fraction * dz
        return shear, normal


def _given(fault, *names, default=None):
    """A parameter of the fault: per point where the easi model gives it,
    otherwise the value of the parameter file, whose names are
    case-insensitive."""
    for name in names:
        if name in fault:
            return fault[name]
    for name in names:
        if name.lower() in fault[None]:
            return float(fault[None][name.lower()])
    if default is None:
        raise fault1d.Unsupported(f"the case gives none of {', '.join(names)}")
    return default


class _ThermalPressurization:
    """fault1d.ThermalPressurization per point: the temperature and the pore
    pressure at the centre of the shear zone, from the frictional heating
    tau V of each step, constant over it, against the kernels of fault1d,
    integrated exactly over the steps. The heating of a step is the mean of
    tau V at its ends, as the state of rate and state takes the mean slip
    rate. tp_halfWidthShearZone and tp_hydraulicDiffusivity may vary along
    the fault."""

    def __init__(self, fault):
        self.a_th = float(_given(fault, "tp_thermalDiffusivity", "alpha_th"))
        self.rho_c = float(_given(fault, "tp_heatCapacity", "rho_c"))
        self.lam = float(_given(fault, "tp_undrainedTPResponse", "tp_lambda"))
        self.t0 = float(_given(fault, "tp_iniTemp", "iniTemp"))
        # the initial pore pressure as SeisSol states it, -p_0
        self.pore_pressure = float(_given(fault, "tp_iniPressure", "iniPressure"))
        self.a_hy = np.asarray(_given(fault, "tp_hydraulicDiffusivity"), dtype=float)
        self.width = np.asarray(_given(fault, "tp_halfWidthShearZone"), dtype=float)
        # along the fault, or one for all of it
        self.uniform = np.ptp(self.a_hy) == 0.0 and np.ptp(self.width) == 0.0
        if self.uniform:
            self.a_hy, self.width = self.a_hy.flat[0], self.width.flat[0]

    def _kernels(self, low, high):
        """fault1d.ThermalPressurization._kernels, per point."""
        width = self.width * self.width

        def root(diffusivity, lag):
            return np.sqrt(width + 2.0 * diffusivity * lag)

        scale = 1.0 / math.sqrt(2.0 * math.pi)
        thermal = (
            2.0 * scale * (high - low) / (root(self.a_th, high) + root(self.a_th, low))
        )
        pressure = (
            2.0
            * scale
            * (
                high / (root(self.a_hy, high) + root(self.a_th, high))
                - low / (root(self.a_hy, low) + root(self.a_th, low))
            )
        )
        return thermal, pressure

    def prepare(self, step, count, points):
        """Tabulate the kernels of the end of a step for `count` steps of
        width `step`: the step j < n, seen from t_(n + 1), lies at the lags
        [(n - j) step, (n - j + 1) step], and the step n itself at [0, step]."""
        distance = np.arange(1, count + 1, dtype=float)
        if not self.uniform:
            distance = distance[:, None]
        # the most distant step first, in the order the heating is recorded
        thermal, pressure = self._kernels(distance * step, (distance + 1.0) * step)
        self.history = (thermal[::-1].copy(), pressure[::-1].copy())
        self.local = self._kernels(0.0, step)
        self.heating = np.zeros((count, points))
        self.recorded = 0

    def begin(self):
        """The part of the temperature and the pressure change at the end of
        the next step that the recorded steps leave."""
        count = self.recorded
        past = self.heating[:count]
        size = len(self.history[0])
        if self.uniform:
            self.past = tuple(kernel[size - count :] @ past for kernel in self.history)
        else:
            self.past = tuple(
                np.einsum("jn,jn->n", kernel[size - count :], past)
                for kernel in self.history
            )

    def changes(self, current):
        """Temperature and pressure change at the end of the next step, with
        the heating `current` within it."""
        temperature = self.past[0] + current * self.local[0]
        change = self.past[1] + current * self.local[1]
        return temperature / self.rho_c, self.lam * change / self.rho_c

    def record(self, heating):
        """Close a step with its heating."""
        self.heating[self.recorded] = heating
        self.recorded += 1


def imposed_slip(fault):
    """The y and z components of the slip that an imposed slip rate gives,
    per point, from (strike_slip, dip_slip) in the fault frame."""
    frame = fault1d.fault_frame(fault1d.Inputs(fault[None], {}))
    return frame.T @ np.array((fault["strike_slip"], fault["dip_slip"]))


def in_plane(fault):
    """Whether the fault slips along y, as an in-plane rupture, rather than
    along z: where its shear traction, or the slip it imposes, lies along y."""
    law = int(fault[None].get("fl", 16))
    if law in (33, 34):
        along_y, along_z = imposed_slip(fault)
        return bool(np.max(np.abs(along_y)) > np.max(np.abs(along_z)))
    names = [name for name in fault if isinstance(name, str)]
    along_y = [
        name for name in names if name == "s_xy" or re.fullmatch(r"nuc\d*_xy", name)
    ]
    return any(np.any(fault[name] != 0.0) for name in along_y)


def only_opens(fault):
    """Whether the fault may open (faultOpening=1), and has no shear traction
    under which it could slip."""
    shear = [
        name
        for name in fault
        if isinstance(name, str) and re.fullmatch(r"(s|nuc\d*)_x[yz]", name)
    ]
    return bool(int(fault[None].get("faultopening", 0))) and not any(
        np.any(fault[name] != 0.0) for name in shear
    )


def _friction_law(fault, axis="z"):
    """The friction law of the parameter file, per point; an imposed slip
    rate slips along `axis`."""
    law = int(fault[None].get("fl", 16))
    if int(fault[None].get("nonlinearradiationdamping", 0)):
        raise fault1d.Unsupported("nonlinear radiation damping is not supported")
    law = 16 if law == 2 else law
    if int(fault[None].get("prakashclifton", 0)) and law != 6:
        if law != 16:
            raise fault1d.Unsupported(
                "the regularization after Prakash and Clifton takes linear slip "
                f"weakening here, not FL={law}"
            )
        law = 6
    if law in (16, 6, 1058):
        return _SlipWeakening(fault, law)
    if law in (3, 4, 7, 103):
        return _RateAndState(fault, law)
    if law in (33, 34):
        return _ImposedSlipRate(fault, law, axis)
    raise fault1d.Unsupported(
        "the spectral method takes slip weakening, rate and state and imposed "
        f"slip rates, not FL={law}"
    )


class _ImposedSlipRate:
    """The imposed slip rates FL=33 (regularized Yoffe) and FL=34 (Gaussian),
    as fault1d.ImposedSlipRate, per point: the slip (strike_slip, dip_slip)
    at the rate of the time since rupture_onset, whatever the traction, along
    `axis`. It has no state, and no friction coefficient."""

    takes_pore_pressure = False

    def __init__(self, fault, law, axis="z"):
        self.law = law
        along = dict(zip("yz", imposed_slip(fault)))
        other = "y" if axis == "z" else "z"
        if np.any(np.abs(along[other]) > 1e-12 * np.max(np.abs(along[axis]))):
            raise fault1d.Unsupported(f"the rupture slips along {axis} only")
        self.slip = along[axis]
        self.onset = fault["rupture_onset"]
        if law == 33:
            self.tau_s = fault["tau_S"]
            self.tau_r = np.maximum(fault["tau_R"], self.tau_s)
        else:
            self.rise = fault["rupture_rise_time"]

    def initial_state(self, shear, normal):
        """A law without state keeps zeros."""
        return np.zeros(np.shape(shear))

    def advance(self, state, rate, guess, step, t, normal):
        """Nothing to advance."""
        return state

    def rate(self, shear, normal, state, t, eta, start=None):
        """The imposed slip rate at the time `t`, whatever the traction."""
        local = t - self.onset
        if self.law == 33:
            return self.slip * _yoffe_rate(local, self.tau_s, self.tau_r)
        return self.slip * _smooth_step_rate(local, self.rise)

    def friction(self, state, rate, t, normal):
        """An imposed slip rate has no friction coefficient."""
        return np.full(np.shape(rate), np.nan)

    def weakened(self, solution):
        """Such a fault never weakens."""
        return np.full(solution["slip-rate"].shape[1], np.nan)


class _SlipWeakening:
    """Linear slip weakening (FL=16, or FL=2), with or without a forced
    rupture time, its proxy of thermal pressurization (FL=1058) and its
    Prakash-Clifton regularization (FL=6), as fault1d.SlipWeakening, per
    point. Its state is the accumulated slip; with FL=6, also the strength
    that the slip rate sees, which relaxes towards the strength of slip
    weakening at the rate (|V| + v*) / L, and that strength itself.

    With lsw_healingThreshold V_h > 0, the fault heals instantaneously as
    SeisSol heals it: once its slip rate has exceeded V_h, a slip rate below
    V_h restores the static friction coefficient mu_s, which the strength of
    the next step takes, without undoing the accumulated slip; above V_h
    again, the friction coefficient is that of the accumulated slip. The
    state then holds as well the largest slip rate so far, whether the slip
    rate of its time heals the fault, and whether the strength of its time
    is the healed one."""

    def __init__(self, fault, law):
        self.law = law
        # the proxy stands in for the pore pressure
        self.takes_pore_pressure = law != 1058
        parameters = fault[None]
        threshold = float(parameters.get("lsw_healingthreshold", -1.0))
        # the slip rate is never below a threshold of zero or less
        self.healing = threshold if threshold > 0.0 else None
        self.mu_s, self.mu_d, self.d_c = fault["mu_s"], fault["mu_d"], fault["d_c"]
        self.cohesion = fault.get("cohesion", 0.0)
        self.forced = None
        if "forced_rupture_time" in fault:
            if law == 1058:
                raise fault1d.Unsupported(
                    "a forced rupture time with FL=1058 is not supported"
                )
            self.forced = (
                fault["forced_rupture_time"],
                float(parameters.get("t_0", 0.0)),
            )
        self.exponent = float(_given(fault, "TpProxyExponent", default=1.0 / 3.0))
        if law == 6:
            self.v_star = float(_given(fault, "pc_vstar", "v_star"))
            self.length = float(_given(fault, "pc_prakashLength", "L"))

    def _coefficient(self, t, accumulated, healed=None):
        """The friction coefficient of slip weakening, mu_s where `healed`."""
        if self.law == 1058:
            friction = self.mu_d + (self.mu_s - self.mu_d) / (
                1.0 + accumulated / self.d_c
            ) ** (self.exponent)
        else:
            weakening = np.minimum(accumulated / self.d_c, 1.0)
            if self.forced is not None:
                onset, rise = self.forced
                if rise > 0.0:
                    weakening = np.maximum(
                        weakening, np.clip((t - onset) / rise, 0.0, 1.0)
                    )
                else:
                    weakening = np.where(t >= onset, 1.0, weakening)
            friction = self.mu_s - (self.mu_s - self.mu_d) * weakening
        if healed is not None:
            friction = np.where(healed, self.mu_s, friction)
        return friction

    def strength(self, t, accumulated, normal, healed=None):
        """The strength of slip weakening, with mu_s where `healed`."""
        friction = self._coefficient(t, accumulated, healed)
        return -self.cohesion - np.minimum(normal, 0.0) * friction

    def friction(self, state, rate, t, normal):
        """The friction coefficient that SeisSol reports at the time of the
        state, which the strength of the next step takes: with healing, mu_s
        where the slip rate of the time heals the fault."""
        weakening = self._weakening(state)
        accumulated = weakening if self.law != 6 else weakening[0]
        healed = None if self.healing is None else state[-2] > 0.5
        return self._coefficient(t, accumulated, healed)

    def weakened(self, solution):
        """When the accumulated slip reaches d_c, per point."""
        return _first_crossings(
            solution["time"], solution["accumulated-slip"], self.d_c
        )

    def initial_state(self, shear, normal):
        """The rows of the state before any slip: the accumulated slip, for FL=6 the
        strength, and what the healing needs."""
        accumulated = np.zeros(np.shape(shear))
        rows = [accumulated]
        if self.law == 6:
            strength = self.strength(0.0, accumulated, normal)
            rows += [strength, strength]
        if self.healing is not None:
            # no slip rate so far, and nothing healed
            rows += [accumulated] * 3
        return np.array(rows) if len(rows) > 1 else accumulated

    def _weakening(self, state):
        """The state of slip weakening, without that of the healing."""
        if self.healing is None:
            return state
        return state[0] if self.law != 6 else state[:3]

    def advance(self, state, rate, guess, step, t, normal):
        """The state at the end of a step, from that at its start, the slip
        rates at both ends, and the time and the normal stress at its end.
        With FL=6, the strength of slip weakening varies linearly over the
        step, and the regularized one follows it as it does then. Whether
        the strength of the end is healed, the slip rate of the start
        decides, as in SeisSol that of the sub-step before."""
        healed = None
        if self.healing is not None:
            healed = state[-2] > 0.5
        weakening = self._weakening(state)
        if self.law != 6:
            advanced = weakening + 0.5 * step * (np.abs(rate) + np.abs(guess))
        else:
            accumulated = weakening[0] + 0.5 * step * (np.abs(rate) + np.abs(guess))
            strength = self.strength(t, accumulated, normal, healed)
            mean = 0.5 * (np.abs(rate) + np.abs(guess))
            relaxation = (mean + self.v_star) * step / self.length
            weight = -np.expm1(-relaxation) / relaxation
            regularized = strength - (strength - weakening[2]) * weight
            regularized = regularized + (weakening[1] - weakening[2]) * np.exp(
                -relaxation
            )
            advanced = np.array([accumulated, regularized, strength])
        if self.healing is None:
            return advanced
        peak = state[-3]
        heals = (peak > self.healing) & (np.abs(guess) < self.healing)
        return np.vstack(
            [np.atleast_2d(advanced), np.maximum(peak, np.abs(guess)), heals, healed]
        )

    def rate(self, shear, normal, state, t, eta, start=None):
        """The slip rate that the traction of the welded fault leaves."""
        weakening = self._weakening(state)
        if self.law == 6:
            strength = weakening[1]
        else:
            healed = None if self.healing is None else state[-1] > 0.5
            strength = self.strength(t, weakening, normal, healed)
        return np.sign(shear) * np.maximum(np.abs(shear) - strength, 0.0) / eta


def _log_sinh(x):
    """log(sinh(x)) for x > 0, without overflow."""
    return x + np.log(-np.expm1(-2.0 * x) / 2.0)


def _arsinh_exp(log_z):
    """asinh(exp(log_z)), also where exp(log_z) overflows, and its derivative."""
    z = np.exp(np.minimum(log_z, 300.0))
    root = np.sqrt(1.0 + z * z)
    value = np.log1p(z + z * z / (1.0 + root))
    return np.where(log_z > 300.0, log_z + math.log(2.0), value), z / root


def _solve_slip_rate(friction, shear, sigma, eta, start=None):
    """The slip rate V >= 0 that solves shear - eta V = sigma f(V), per point
    of shear >= 0, by Newton in u = ln V within a bracket, from `start` where
    it lies inside; friction(u) gives f and df/du at V = exp(u). f grows with
    V, so that there is at most one root, and none where sigma f(0) holds the
    shear: the fault is locked there, and the slip rate 0. A point is done
    where rounding alone, of the tractions and of u, can make up what is left
    of the shear."""
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):

        def residual(u):
            value, slope = friction(u)
            rate = np.exp(u)
            return sigma * value + eta * rate - shear, sigma * slope + eta * rate

        rate = np.zeros(np.shape(shear))
        moving = shear > 0.0
        moving &= residual(np.full(rate.shape, -np.inf))[0] < 0.0
        if not moving.any():
            return rate
        upper = np.where(moving, np.log(np.where(moving, shear, 1.0) / eta), 0.0)
        lower = upper - 1.0
        if start is not None:
            guess = np.log(np.abs(start))
            lower = np.where((-np.inf < guess) & (guess < upper), guess, lower)
        u = lower
        for _ in range(64):
            high = moving & (residual(lower)[0] > 0.0)
            if not high.any():
                break
            lower, upper = (
                np.where(high, lower - 2.0 * (upper - lower), lower),
                np.where(high, lower, upper),
            )
        rounding = 8.0 * np.finfo(float).eps
        for _ in range(200):
            value, slope = residual(u)
            upper = np.where(value > 0.0, u, upper)
            lower = np.where(value < 0.0, u, lower)
            size = np.maximum(1.0, np.abs(u))
            done = np.abs(value) <= rounding * (shear + size * slope)
            candidate = np.where(done, u, u - value / slope)
            outside = ~done & ~((lower < candidate) & (candidate < upper))
            candidate = np.where(outside, 0.5 * (lower + upper), candidate)
            settled = np.abs(candidate - u) <= 1e-15 * size
            u = candidate
            if np.all(settled[moving]):
                break
        else:
            raise fault1d.Unsupported("the slip rate does not settle")
        rate[moving] = np.exp(u[moving])
    return rate


class _RateAndState:
    """The rate-and-state laws FL=3 (aging), FL=4 (slip), FL=7 (severe
    velocity weakening) and FL=103 (fast velocity weakening), as
    fault1d.RateAndState, per point. Its state is psi, which a step advances
    in closed form at the mean slip rate V of the step: psi relaxes towards
    L / V with aging law, ln(V psi / L) towards 0 with slip law, and psi
    towards the steady state of V with FL=103, all at the rate V / L, and
    with FL=7, psi towards V L / V_0 at the rate V_0 / L."""

    takes_pore_pressure = True

    def __init__(self, fault, law):
        self.law = law
        size = np.shape(fault["s_xx"])

        def field(*names):
            return np.broadcast_to(np.asarray(_given(fault, *names), dtype=float), size)

        # the names easi takes, of which the parameter file may give some
        self.a = field("rs_a")
        self.b = field("rs_b", "RS_b")
        self.length = field("rs_sl0", "RS_sl0")
        self.v0 = field("rs_sr0")
        self.f0 = field("rs_f0", "RS_f0")
        if law == 103:
            self.mu_w = field("rs_muw", "RS_muw", "mu_w")
            self.v_w = field("rs_srW")
        self.initial_rate = math.hypot(
            float(_given(fault, "rs_iniSlipRate1")),
            float(_given(fault, "rs_iniSlipRate2")),
        )

    def initial_state(self, shear, normal):
        """The state that holds the traction at the initial slip rate."""
        friction = np.abs(shear) / -normal
        rate = self.initial_rate
        if self.law == 7:
            weakening = (self.f0 + self.a * rate / (rate + self.v0) - friction) / self.b
            slipping = weakening < 1.0
            # where no state slips at the initial slip rate: locked, and healed
            healed = self.length * rate / self.v0
            safe = np.where(slipping, weakening, 0.0)
            return np.where(slipping, self.length * safe / (1.0 - safe), healed)
        psi = self.a * (
            math.log(2.0) + _log_sinh(friction / self.a) - np.log(rate / self.v0)
        )
        if self.law == 103:
            return psi
        return self.length / self.v0 * np.exp((psi - self.f0) / self.b)

    def advance(self, state, rate, guess, step, t=None, normal=None):
        """The state at the end of a step, from that at its start and the
        slip rates at both ends."""
        mean = 0.5 * (np.abs(rate) + np.abs(guess))
        if self.law == 7:
            # the steady state is large where V_0 / L is small, and the
            # relaxation towards it tiny: their product, and not their sum
            steady = mean * self.length / self.v0
            return state + (steady - state) * -np.expm1(-self.v0 / self.length * step)
        relaxation = mean * step / self.length
        with np.errstate(divide="ignore", invalid="ignore"):
            if self.law == 3:
                # psi e^-x + (L / V) (1 - e^-x), x = V t / L, and t where V = 0
                weight = np.where(
                    relaxation > 0.0,
                    -np.expm1(-relaxation)
                    / np.where(relaxation > 0.0, relaxation, 1.0),
                    1.0,
                )
                return state * np.exp(-relaxation) + step * weight
            if self.law == 4:
                logarithm = np.log(mean * state / self.length)
                return np.where(
                    mean > 0.0,
                    state * np.exp(np.expm1(-relaxation) * logarithm),
                    state,
                )
            steady = self._steady_state(np.where(mean > 0.0, mean, 1.0))
            return np.where(
                mean > 0.0, state - (state - steady) * -np.expm1(-relaxation), state
            )

    def friction(self, state, rate, t=None, normal=None):
        """The friction coefficient of the slip rate under the state."""
        speed = np.abs(rate)
        if self.law == 7:
            return (
                self.f0
                + self.a * speed / (speed + self.v0)
                - self.b * state / (state + self.length)
            )
        big_psi = state
        if self.law != 103:
            big_psi = self.f0 + self.b * np.log(self.v0 * state / self.length)
        with np.errstate(divide="ignore"):
            log_z = big_psi / self.a - np.log(2.0 * self.v0) + np.log(speed)
        return self.a * _arsinh_exp(log_z)[0]

    def weakened(self, solution):
        """As fault1d.RateAndState.weakened, per point: when the friction
        coefficient of FL=103 falls to mu_w + 0.05 (f_0 - mu_w), not before
        the rupture time; NaN for the other laws."""
        time = solution["time"]
        weakened = np.full(solution["slip-rate"].shape[1], np.nan)
        if self.law != 103:
            return weakened
        threshold = self.mu_w + 0.05 * (self.f0 - self.mu_w)
        for point, start in enumerate(solution["rupture-time"]):
            if np.isnan(start):
                continue
            after = time >= start
            crossing = fault1d._first_crossing(
                time[after], -solution["friction"][after, point], -threshold[point]
            )
            if crossing is not None:
                weakened[point] = crossing
        return weakened

    def _steady_state(self, rate):
        """The steady state of FL=103 at the slip rate."""
        ratio = rate / self.v0
        f_lv = self.f0 - (self.b - self.a) * np.log(ratio)
        mu_ss = self.mu_w + (f_lv - self.mu_w) / (1.0 + (rate / self.v_w) ** 8) ** 0.125
        return self.a * (math.log(2.0) - np.log(ratio) + _log_sinh(mu_ss / self.a))

    def rate(self, shear, normal, state, t, eta, start=None):
        """The slip rate that the traction of the welded fault leaves, under
        the state."""
        sigma = -normal
        if np.any(sigma <= 0.0):
            raise fault1d.Unsupported("the normal stress is not compressive")
        if self.law == 7:
            weakening = self.f0 - self.b * state / (state + self.length)

            def friction(u):
                rate = np.exp(u)
                value = weakening + self.a * rate / (rate + self.v0)
                return value, self.a * rate * self.v0 / (rate + self.v0) ** 2

        else:
            big_psi = state
            if self.law != 103:
                big_psi = self.f0 + self.b * np.log(self.v0 * state / self.length)
            offset = big_psi / self.a - np.log(2.0 * self.v0)

            def friction(u):
                value, slope = _arsinh_exp(offset + u)
                return self.a * value, self.a * slope

        magnitude = _solve_slip_rate(friction, np.abs(shear), sigma, eta, start)
        return np.sign(shear) * magnitude


# --------------------------------------------------------------------------
# self-test
# --------------------------------------------------------------------------


def _klein_gordon(medium, k, half_width, slip, end, step, probe):
    """The traction mu dU/dx (0, t) of the mode U(x, t) cos(k y) of an
    antiplane slip slip(t) cos(k y) on the faults x = n W of a solid periodic
    across them, and U, dU/dt and dU/dx at the grid point nearest to
    x = probe, from U_tt = c^2 (U_xx - k^2 U) on 0 < x < W / 2, with
    U = slip / 2 on the fault and U = 0 halfway to the next, by finite
    differences of the second order at `step`, and at the Courant number 1,
    or just below, at which they carry the waves along x without error.
    Returns the traction, the position of the grid point and its U, dU/dt
    and dU/dx, per step."""
    mu = float(medium.stiffness[3, 3])
    speed = math.sqrt(mu / medium.rho)
    points = int(math.floor(half_width / (speed * step)))
    spacing = half_width / points
    courant = (speed * step / spacing) ** 2
    index = int(round(probe / spacing))
    previous = np.zeros(points + 1)
    current = np.zeros(points + 1)
    traction = [0.0]
    field = [(0.0, 0.0, 0.0)]
    for n in range(1, int(round(end / step)) + 2):
        following = np.empty_like(current)
        following[1:-1] = (
            2.0 * current[1:-1]
            - previous[1:-1]
            + courant * (current[2:] - 2.0 * current[1:-1] + current[:-2])
            - (speed * step * k) ** 2 * current[1:-1]
        )
        following[0] = 0.5 * slip(n * step)
        following[-1] = 0.0
        # the rate of the previous step, centred
        rate = (following[index] - previous[index]) / (2.0 * step)
        field[-1] = (field[-1][0], rate, field[-1][2])
        previous, current = current, following
        traction.append(
            mu * (-3.0 * current[0] + 4.0 * current[1] - current[2]) / (2.0 * spacing)
        )
        gradient = (current[index + 1] - current[index - 1]) / (2.0 * spacing)
        field.append((current[index], 0.0, gradient))
    return np.array(traction[:-1]), index * spacing, np.array(field[:-1])


def _plane_strain(medium, k, half_width, jump, end, step, probe, spacing, opens=False):
    """The mode of the wave number k of a jump of the displacement along y, or
    along x where the fault `opens`, of jump(t) cos(k y) on the faults x = n W of
    a solid periodic across them. With the displacement U(x, t) cos(k y) in the
    direction of the jump, and X(x, t) sin(k y) in the other one,

        rho U_tt = m_u U_xx - m_x k^2 U + (lambda + mu) k X_x,
        rho X_tt = m_x X_xx - m_u k^2 X - (lambda + mu) k U_x,

    on 0 < x < W / 2, for the moduli m_u = mu and m_x = lambda + 2 mu, or the
    other way around where the fault opens; with U = jump / 2, and without the
    traction that the jump leaves zero, on the fault, i.e. m_x X_x = lambda k U,
    or mu k U where it opens; and with U = 0 and X_x = 0 halfway to the next, by
    finite differences of the second order on the grid of `spacing`, at the
    Courant number 1/2 of the P wave. Returns, per step, the traction on the fault
    along the jump, m_u U_x + mu k X, or m_u U_x + lambda k X where it opens, and,
    at the grid point nearest to x = probe, U, X, U_t, X_t, U_x and X_x; and the
    position of the point."""
    mu = float(medium.stiffness[3, 3])
    lam = float(medium.stiffness[0, 1])
    modulus = lam + 2.0 * mu
    of_u, of_x = (modulus, mu) if opens else (mu, modulus)
    free, held = (mu, lam) if opens else (lam, mu)
    points = int(round(half_width / spacing))
    h = half_width / points
    index = int(round(probe / h))
    substeps = int(math.ceil(step / (0.5 * h / math.sqrt(modulus / medium.rho))))
    dt = step / substeps
    along = [np.zeros(points + 1) for _ in range(2)]
    across = [np.zeros(points + 1) for _ in range(2)]
    traction = [0.0]
    field = [np.zeros(6)]
    total = int(round(end / step))
    # one substep beyond the end, for the rates of the last sample
    for n in range(1, total * substeps + 2):
        previous_u, u = along
        previous_x, x = across
        # the free traction on the fault; X_x = 0, and U odd, halfway to the next
        x_out = np.concatenate(([x[1] - 2.0 * h * free * k * u[0] / of_x], x, [x[-2]]))
        u_out = np.concatenate(([0.0], u, [-u[-2]]))
        slope_u = (u_out[2:] - u_out[:-2]) / (2.0 * h)
        slope_u[0] = (-3.0 * u[0] + 4.0 * u[1] - u[2]) / (2.0 * h)
        slope_x = (x_out[2:] - x_out[:-2]) / (2.0 * h)
        curvature_u = (u_out[2:] - 2.0 * u + u_out[:-2]) / (h * h)
        curvature_x = (x_out[2:] - 2.0 * x + x_out[:-2]) / (h * h)
        next_u = (
            2.0 * u
            - previous_u
            + dt
            * dt
            / medium.rho
            * (of_u * curvature_u - of_x * k * k * u + (lam + mu) * k * slope_x)
        )
        next_x = (
            2.0 * x
            - previous_x
            + dt
            * dt
            / medium.rho
            * (of_x * curvature_x - of_u * k * k * x - (lam + mu) * k * slope_u)
        )
        next_u[0] = 0.5 * jump(n * dt)
        next_u[-1] = 0.0
        if (n - 1) % substeps == 0:
            # the rates of the sample of the step before, centred
            field[-1][2] = (next_u[index] - previous_u[index]) / (2.0 * dt)
            field[-1][3] = (next_x[index] - previous_x[index]) / (2.0 * dt)
        along, across = [u, next_u], [x, next_x]
        if n % substeps == 0:
            slope = (-3.0 * next_u[0] + 4.0 * next_u[1] - next_u[2]) / (2.0 * h)
            traction.append(of_u * slope + held * k * next_x[0])
            field.append(
                np.array(
                    (
                        next_u[index],
                        next_x[index],
                        0.0,
                        0.0,
                        (next_u[index + 1] - next_u[index - 1]) / (2.0 * h),
                        (next_x[index + 1] - next_x[index - 1]) / (2.0 * h),
                    )
                )
            )
    return np.array(traction[: total + 1]), np.array(field[: total + 1]), index * h


def _growing_crack(method, medium, share, count=512, steps=256):
    """How far the traction of the class `method` is off the constant one on a
    crack that grows from a point to both sides at the constant speed v, the
    `share` of the one of the S waves; relative, on the inner half of the crack
    and in the second half of the time.

    The jump across such a crack is A sqrt(v^2 t^2 - y^2), for a slip (Kostrov,
    1964; Burridge, 1973) as for an opening (Broberg, 1960). With -Z(k) A the
    Laplace transform at s = 1 of the traction that A cos(k y) delta(t) leaves,
    it takes the traction

        A v int_0^inf Z(q / v) / (1 + q^2)^(3/2) dq

    from every point of the crack, at all times. In units of mu and c_s, Z is
    beta / 2 for a slip along z, R / (2 beta) for one along y and R / (2 alpha)
    for an opening, with beta^2 = k^2 + 1, alpha^2 = k^2 + 1 / r^2 and
    R = (k^2 + beta^2)^2 - 4 k^2 alpha beta."""
    from scipy import integrate, special

    length = 800.0
    solver = method(medium, length, None, count)
    slowness = (solver.speed / solver.fastest) ** 2

    def impedance(k):
        beta, alpha = math.sqrt(k * k + 1.0), math.sqrt(k * k + slowness)
        if method is Antiplane:
            return 0.5 * beta
        # k^2 - alpha beta, without cancellation
        difference = -(k * k * (1.0 + slowness) + slowness) / (k * k + alpha * beta)
        rayleigh = 1.0 + 4.0 * k * k * (1.0 + difference)
        return 0.5 * rayleigh / (alpha if method is Opening else beta)

    taken, _ = integrate.quad(
        lambda q: share * impedance(q / share) / (1.0 + q * q) ** 1.5,
        0.0,
        math.inf,
        epsrel=1e-10,
    )
    # up to the arrival of the waves of the next crack of the period
    v = share * solver.speed
    end = 0.9 * length / (solver.fastest + 2.0 * v)
    time = np.linspace(0.0, end, steps + 1)
    front = v * time
    argument = np.outer(solver.k, front)
    # the modes of the jump and of its rate, as rfft gives them, without the
    # shortest ones, which the front has at all wave numbers
    modes = np.exp(1j * solver.k * solver.y[0]) * (count / length)
    modes *= np.cos(0.5 * math.pi * solver.k / solver.k[-1]) ** 2
    shape = np.divide(
        special.j1(argument),
        argument,
        out=np.full_like(argument, 0.5),
        where=argument > 0.0,
    )
    jump = modes[:, None] * math.pi * front**2 * shape
    rate = modes[:, None] * math.pi * v * front * special.j0(argument)
    traction = solver.transfer(rate, jump, end / steps) - solver.eta * rate
    traction = np.fft.irfft(traction, count, axis=0) / (solver.mu * taken)
    inside = np.abs(solver.y)[:, None] < 0.5 * front
    inside[:, : steps // 2] = False
    return float(np.max(np.abs(traction[inside] + 1.0)))


def self_test():
    """Hold the method against what is known in closed form or computed
    otherwise.

    Returns the failures, as text.
    """
    import easimodel

    failures = []
    medium = fault1d.Medium.isotropic(2700.0, 3.24e10, 3.24e10)

    def check(label, deviation, tolerance):
        status = "ok" if deviation <= tolerance else "FAILED"
        print(
            f"[{status}] {label}: deviation {deviation:.3g}, tolerance {tolerance:.3g}"
        )
        if not deviation <= tolerance:
            failures.append(label)

    # a uniform slip under a constant friction across the faults x = n W: the
    # mode k = 0 alone, which transfers nothing along the fault; the wave each
    # side sends out arrives at the next fault after T = W / c, from both of
    # its sides, so that eta V(t) = tau(t) - strength - 2 eta sum V(t - n T)
    width, end, step = 400.0 / 3.0, 0.12, 2e-5
    solver = Antiplane(medium, 800.0, width, 8)
    loading = {"s_xx": -120.0e6, "s_xz": 70.0e6, "nuc_xz": 10.0e6}
    friction = {"mu_s": 0.6, "mu_d": 0.6, "d_c": 1.0}
    fault = {name: np.full(8, value) for name, value in {**loading, **friction}.items()}
    fault[None] = {"t_0": 0.02}
    series = solver.solve(fault, end, step)
    delay = width / solver.speed

    def rate(t):
        if t <= 0.0:
            return 0.0
        shear = 70.0e6 + 10.0e6 * fault1d.smooth_step(t, 0.02)
        echoes = sum(rate(t - n * delay) for n in range(1, int(t / delay) + 1))
        return max(0.0, (shear - 0.6 * 120.0e6) / solver.eta - 2.0 * echoes)

    # the slip rate is linear between the steps, which it is not where the
    # fault starts or stops slipping, so that the echoes of these times are
    # off by a fraction of a step there
    exact = np.array([rate(t) for t in series["time"]])
    check(
        "a uniform slip across periodic faults",
        float(np.max(np.abs(series["slip-rate"][:, 0] - exact)) / np.max(exact)),
        3e-3,
    )
    # the plane waves of that slip at x = 0.3 W: the waves of the fault, at
    # x + n W, carry +V / 2, those of the next, at (n + 1) W - x, -V / 2, and
    # all of them the stress -eta V
    x = 0.3 * width
    velocity, stress = solver.radiated(series, x, 0.0)
    time = series["time"]
    exact_velocity = np.zeros(time.size)
    exact_stress = np.zeros(time.size)
    for n in range(4):
        for distance, sign in ((x + n * width, 1.0), ((n + 1) * width - x, -1.0)):
            arrived = np.array([rate(t - distance / solver.speed) for t in time])
            exact_velocity += 0.5 * sign * arrived
            exact_stress -= solver.eta * arrived
    check(
        "the plane waves of a uniform slip across periodic faults",
        fault1d.largest(
            float(np.max(np.abs(velocity[:, 2] - exact_velocity)))
            / float(np.max(np.abs(exact_velocity))),
            float(np.max(np.abs(stress[:, 4] - exact_stress)))
            / float(np.max(np.abs(exact_stress))),
            float(np.max(np.abs(np.delete(velocity, 2, axis=1)))),
            float(np.max(np.abs(np.delete(stress, (3, 4), axis=1)))),
        ),
        3e-3,
    )

    # the same slip, weakened to 0.6 by a forced rupture at t = 0 over t_0
    # from mu_s = 0.7, to which the fault heals once the echoes slow it below
    # lsw_healingThreshold = 0.5 m/s, and under which it stays locked: the
    # traction stays below 0.7 * 120 MPa. The slip rate of a step heals the
    # strength of the next, as in SeisSol, so that the fault stops up to two
    # steps after the time the slip rate falls below the threshold.
    healing = {
        **loading,
        "mu_s": 0.7,
        "mu_d": 0.6,
        "d_c": 1.0,
        "forced_rupture_time": 0.0,
    }
    fault = {name: np.full(8, value) for name, value in healing.items()}
    fault[None] = {"t_0": 0.02, "lsw_healingthreshold": 0.5}
    solver = Antiplane(medium, 800.0, width, 8)
    series = solver.solve(fault, end, step)

    def free(t):
        if t <= 0.0:
            return 0.0
        shear = 70.0e6 + 10.0e6 * fault1d.smooth_step(t, 0.02)
        strength = (0.7 - 0.1 * min(t / 0.02, 1.0)) * 120.0e6
        echoes = sum(free(t - n * delay) for n in range(1, int(t / delay) + 1))
        return max(0.0, (shear - strength) / solver.eta - 2.0 * echoes)

    time = series["time"]
    unhealed = np.array([free(t) for t in time])
    # the first time it falls below the threshold, between the steps
    below = int(np.argmax((np.maximum.accumulate(unhealed) > 0.5) & (unhealed < 0.5)))
    early, late = time[below - 1], time[below]
    for _ in range(40):
        middle = 0.5 * (early + late)
        early, late = (middle, late) if free(middle) >= 0.5 else (early, middle)
    healed = np.where(time < late, unhealed, 0.0)
    exact = np.concatenate(([0.0], np.cumsum(0.5 * step * (healed[1:] + healed[:-1]))))
    check(
        "the slip of a uniform slip that heals across periodic faults",
        float(np.max(np.abs(series["slip"][:, 0] - exact)) / exact[-1]),
        1e-3,
    )
    stop = int(np.argmax(time >= late)) + np.argmax(
        series["slip-rate"][time >= late, 0] <= 0.0
    )
    check(
        "the steps from the healing to the stop of the slip",
        (time[stop] - late) / step,
        2.0,
    )
    check(
        "the slip rate and the friction coefficient but mu_s after the stop",
        float(
            np.max(np.abs(series["slip-rate"][stop:, 0]))
            + np.max(np.abs(series["friction"][stop:, 0] - 0.7))
        ),
        0.0,
    )

    # a mode of a prescribed slip, against the finite differences of its wave
    # equation across the faults: the transfer kernel and the images, and the
    # propagators of the field off the fault
    duration = 0.01

    def slip(t):
        return (t / duration) ** 3 * math.exp(-t / duration)

    def slip_rate(t):
        return (
            (3.0 - t / duration)
            * (t / duration) ** 2
            * math.exp(-t / duration)
            / duration
        )

    step = 6.103515625e-05 / 2.0
    time = np.arange(int(round(end / step)) + 1) * step
    solver = Antiplane(medium, 800.0, width, 16)
    mode = 5
    rate_k = np.zeros((solver.k.size, time.size), dtype=complex)
    slip_k = np.zeros_like(rate_k)
    rate_k[mode] = [slip_rate(t) for t in time]
    slip_k[mode] = [slip(t) for t in time]
    computed = solver.transfer(rate_k, slip_k, step)[mode].real
    computed = computed - solver.eta * rate_k[mode].real
    exact, probe, field = _klein_gordon(
        medium, solver.k[mode], 0.5 * width, slip, end, step, 0.15 * width
    )
    check(
        f"the traction of the mode k = {solver.k[mode]:.4g} / m across periodic faults",
        float(np.max(np.abs(computed - exact)) / np.max(np.abs(exact))),
        1e-4,
    )
    # the same mode at the points, cos(k (y - y_0)) of the series of rfft, and
    # its field off the fault, which is odd in x, but for mu du/dx; once
    # across the periodic faults and once in a solid that extends to
    # infinity, where the finite differences reach far enough that what their
    # boundary reflects does not return to the point within the time
    angle = solver.k[mode] * (solver.y - solver.y[0])
    prescribed = {
        "time": time,
        "slip-rate": np.outer(rate_k[mode].real, np.cos(angle)),
        "slip": np.outer(slip_k[mode].real, np.cos(angle)),
    }
    infinite = Antiplane(medium, 800.0, None, 16)
    _, far, alone = _klein_gordon(
        medium, solver.k[mode], 2.0 * solver.speed * end, slip, end, step, probe
    )
    for method, x, values, side, y in (
        (solver, probe, field, 1.0, 30.0),
        (solver, probe, field, -1.0, -110.0),
        (infinite, far, alone, -1.0, 30.0),
    ):
        velocity, stress = method.radiated(prescribed, side * x, y)
        phase = solver.k[mode] * (y - solver.y[0])
        expected = (
            (velocity[:, 2], side * values[:, 1] * math.cos(phase)),
            (stress[:, 4], solver.mu * values[:, 2] * math.cos(phase)),
            (
                stress[:, 3],
                -side * solver.mu * solver.k[mode] * values[:, 0] * math.sin(phase),
            ),
        )
        solid = "across periodic faults" if method.width else "alone"
        check(
            f"the field of the mode k = {solver.k[mode]:.4g} / m at "
            f"({side * x:.4g}, {y:.4g}) {solid}",
            fault1d.largest(
                *(
                    float(np.max(np.abs(computed - exact)) / np.max(np.abs(exact)))
                    for computed, exact in expected
                )
            ),
            1e-4,
        )

    # the in-plane slip of the same mode and of a mode of eight times the
    # wave number, whose P waves reach the next fault before the S waves, and
    # its field off the fault, against the finite differences of the plane
    # strain of the mode on a grid of 2.5 cm, to whose error the deviations
    # converge; and the opening of these modes
    lam, mu = float(medium.stiffness[0, 1]), float(medium.stiffness[3, 3])
    modulus = lam + 2.0 * mu
    short = 0.06
    inplane_time = time[time <= short + 0.5 * step]
    for (mode, probe_y), method in itertools.product(
        ((5, 30.0), (40, 33.0)), (Inplane, Opening)
    ):
        opens = method is Opening
        kind = "opening" if opens else "in-plane"
        solver = method(medium, 800.0, width, 2 * mode + 2)
        k = solver.k[mode]
        rate_k = np.zeros((solver.k.size, inplane_time.size), dtype=complex)
        slip_k = np.zeros_like(rate_k)
        rate_k[mode] = [slip_rate(t) for t in inplane_time]
        slip_k[mode] = [slip(t) for t in inplane_time]
        computed = solver.transfer(rate_k, slip_k, step)[mode].real
        computed = computed - solver.eta * rate_k[mode].real
        exact, values, probe = _plane_strain(
            medium, k, 0.5 * width, slip, short, step, 0.15 * width, 0.025, opens
        )
        check(
            f"the traction of the {kind} mode k = {k:.4g} / m across periodic faults",
            float(np.max(np.abs(computed - exact)) / np.max(np.abs(exact))),
            2e-4,
        )
        angle = k * (solver.y - solver.y[0])
        prescribed = {
            "time": inplane_time,
            solver.jumps[0]: np.outer(rate_k[mode].real, np.cos(angle)),
            solver.jumps[1]: np.outer(slip_k[mode].real, np.cos(angle)),
        }
        u, x, rate_u, rate_x, slope_u, slope_x = values.T
        for side, y in ((1.0, probe_y), (-1.0, probe_y - 140.0)):
            velocity, stress = solver.radiated(prescribed, side * probe, y)
            phase = k * (y - solver.y[0])
            cosine, sine = math.cos(phase), math.sin(phase)
            # the displacement along the jump is odd in x, the other one even
            if opens:
                expected = (
                    (velocity[:, 0], side * rate_u * cosine),
                    (velocity[:, 1], rate_x * sine),
                    (stress[:, 5], side * mu * (slope_x - k * u) * sine),
                    (stress[:, 0], (modulus * slope_u + lam * k * x) * cosine),
                    (stress[:, 1], (lam * slope_u + modulus * k * x) * cosine),
                    (stress[:, 2], lam * (slope_u + k * x) * cosine),
                )
            else:
                expected = (
                    (velocity[:, 0], rate_x * sine),
                    (velocity[:, 1], side * rate_u * cosine),
                    (stress[:, 5], mu * (k * x + slope_u) * cosine),
                    (stress[:, 0], side * (modulus * slope_x - lam * k * u) * sine),
                    (stress[:, 1], side * (lam * slope_x - modulus * k * u) * sine),
                    (stress[:, 2], side * lam * (slope_x - k * u) * sine),
                )
            check(
                f"the field of the {kind} mode k = {k:.4g} / m at "
                f"({side * probe:.4g}, {y:.4g}) across periodic faults",
                fault1d.largest(
                    *(
                        float(np.max(np.abs(computed - exact)) / np.max(np.abs(exact)))
                        for computed, exact in expected
                    )
                ),
                1e-2 if mode == 40 else 3e-4,
            )

    # a uniform opening under a load that closes the gap again, in a solid that
    # extends to infinity: the 0D problem of fault1d
    given = {"s_xx": -40.0e6, "nuc_xx": 48.0e6, "nuc2_xx": -14.0e6, "mu_s": 0.677}
    given.update({"mu_d": 0.525, "d_c": 0.02, "tensile_strength": 4.0e6})
    given.update({"tensile_dc": 0.01, "gap_pressureLoss": 1.0e6})
    given.update({"gap_pressureLossWidth": 0.004})
    rupture = {"FL": 16, "faultOpening": 1, "XRef": -1.0e5, "nucleationcount": 2}
    rupture.update({"t_0": 0.03, "s2_0": 0.05, "t2_0": 0.02})
    exact = fault1d.Problem(rupture, given, medium, medium).solve(0.12, 1e-5)
    fault = {name: np.full(8, value) for name, value in given.items()}
    fault[None] = {key.lower(): value for key, value in rupture.items()}
    computed = Opening(medium, 800.0, None, 8).solve(fault, 0.12, 3e-5)
    exact["normal-stress"] = exact["effective-normal-stress"]
    for name in ("gap", "accumulated-opening", "opening-rate", "normal-stress"):
        reference = exact[name][::3]
        error = np.abs(computed[name][:, 0] - reference) / np.max(np.abs(reference))
        # the rate and the stress jump where the two sides meet
        jumps = name in ("opening-rate", "normal-stress")
        check(
            f"the {name.replace('-', ' ')} of a uniform opening",
            float(np.mean(error) if jumps else np.max(error)),
            1e-4,
        )
    check(
        "the rupture and dynamic stress times of a uniform opening",
        fault1d.largest(
            *(
                abs(float(computed[name][0]) - exact[name]) / exact[name]
                for name in ("rupture-time", "dynamic-stress-time")
            )
        ),
        1e-4,
    )

    # cracks that grow from a point, and cracks at rest of the half length L / 4
    # in a row of the period L, under a uniform stress: the jump across them
    # follows from the stress function of Westergaard (1939)
    modulus_strain = 4.0 * mu * (lam + mu) / (lam + 2.0 * mu)
    for method, kind, stiffness in (
        (Antiplane, "slip along z", 2.0 * mu),
        (Inplane, "slip along y", modulus_strain),
        (Opening, "opening", modulus_strain),
    ):
        for share in (0.5, 0.8):
            check(
                f"the traction on a crack that grows at {share:g} c_s, with a jump of "
                f"the {kind}",
                _growing_crack(method, medium, share),
                2e-4,
            )
        solver = method(medium, 800.0, None, 1024)
        ratio = np.cos(math.pi * solver.y / 800.0) / math.cos(0.25 * math.pi)
        jump = np.arccosh(np.maximum(ratio, 1.0)) * 4.0 * 800.0 / (math.pi * stiffness)
        smooth = np.cos(0.5 * math.pi * solver.k / solver.k[-1]) ** 2
        taken = np.fft.irfft(solver.stiffness * smooth * np.fft.rfft(jump), 1024)
        check(
            f"the traction on a row of cracks at rest, with a jump of the {kind}",
            float(np.max(np.abs(taken[np.abs(solver.y) < 100.0] - 1.0))),
            2e-4,
        )

    # a mode that decays within a fraction of the width does not reach the
    # next fault, but for the part of the slip faster than c |k|, which is
    # tiny here: its images transfer next to nothing, however fast their
    # kernels oscillate right after they arrive
    solver = Antiplane(medium, 12.5, width, 16)
    rate_k = np.zeros((solver.k.size, time.size), dtype=complex)
    slip_k = np.zeros_like(rate_k)
    mode = 4
    rate_k[mode] = [slip_rate(t) for t in time]
    slip_k[mode] = [slip(t) for t in time]
    periodic = solver.transfer(rate_k, slip_k, step)[mode]
    solver.width = None
    alone = solver.transfer(rate_k, slip_k, step)[mode]
    check(
        f"the images of the mode k = {solver.k[mode]:.4g} / m",
        float(np.max(np.abs(periodic - alone)) / np.max(np.abs(alone))),
        1e-5,
    )

    # the image of a slip rate of 1 m/s from t = 0 on, of a mode whose kernels
    # oscillate some thirty times in the first step after it arrives, against
    # the quadrature of -(mu / c) [J0(a R(t)) + a^2 int G(t') (t - t') dt']
    from scipy import integrate, special

    width = 800.0 / 3.0
    solver = Antiplane(medium, 4.0 * math.pi, width, 16)
    mode = 8
    rate_k = np.zeros((solver.k.size, time.size), dtype=complex)
    slip_k = np.zeros_like(rate_k)
    rate_k[mode] = 1.0
    slip_k[mode] = time
    periodic = solver.transfer(rate_k, slip_k, step)[mode].real
    solver.width = None
    alone = solver.transfer(rate_k, slip_k, step)[mode].real
    a, delay = solver.speed * solver.k[mode], width / solver.speed
    deviation = 0.0
    for index in range(int(delay / step) + 1, time.size, 61):
        t = time[index]
        integral, _ = integrate.quad(
            lambda u, t=t: special.j0(a * math.sqrt(max(u * u - delay * delay, 0.0)))
            * (t - u),
            delay,
            t,
            limit=2000,
            epsabs=1e-10 / (a * a),
            epsrel=1e-10,
        )
        image = special.j0(a * math.sqrt(t * t - delay * delay)) + a * a * integral
        deviation = fault1d.largest(
            deviation, abs((periodic - alone)[index] * solver.speed / solver.mu + image)
        )
    check(
        f"the image of a constant slip rate of the mode k = {solver.k[mode]:.4g} / m",
        deviation,
        1e-8,
    )

    # the forced rupture front of fault2d-supershear.yaml, which fault1d.Front
    # solves, up to the time to which its solution holds
    rupture = {"FL": 16, "t_0": 0.02, "XRef": -1.0e5}
    model = easimodel.load(Path(__file__).parent / "cases" / "fault2d-supershear.yaml")
    solver = Antiplane(medium, 1200.0, None, 256)
    series = solver.solve(fault_along(model, rupture, solver.y), end, step)
    front = fault1d.Front(rupture, model, medium, medium, 1200.0, math.inf)
    for y in (300.0, -356.25):
        point = (0.0, y, 0.0)
        exact = front.problem_at(point).solve(end, step)["slip-rate"]
        held = series["time"] <= front.window(point)
        computed = series["slip-rate"][:, int(round((y + 600.0) / (1200.0 / 256)))]
        check(
            f"the forced rupture front at y = {y}",
            float(np.max(np.abs(computed[held] - exact[held])) / np.max(exact[held])),
            3e-3,
        )

    # a uniform slip of every other law on a fault between two solids that
    # extend to infinity: the 0D problem of fault1d, which integrates its own
    # way, with what SeisSol reports from the Gauss points of the fault
    def uniform(law, rupture, given, method=Antiplane):
        problem = fault1d.Problem(rupture, given, medium, medium)
        exact = problem.solve(0.06, 1e-5)
        solver = method(medium, 800.0, None, 8)
        fault = {name: np.full(8, value) for name, value in given.items()}
        fault[None] = {key.lower(): value for key, value in rupture.items()}
        computed = solver.solve(fault, 0.06, 3e-5)
        deviation = {}
        for name in ("slip-rate", "friction", "accumulated-slip", "peak-slip-rate"):
            if name not in exact:
                continue
            reference = exact[name][::3]
            error = np.max(np.abs(computed[name][:, 0] - reference))
            deviation[name] = float(error / np.max(np.abs(reference)))
        for name in ("pore-pressure", "temperature"):
            if name in computed:
                # the change, which is small against the initial value
                values = computed[name][:, 0] - computed[name][0, 0]
                reference = exact[name][::3] - exact[name][0]
                error = np.max(np.abs(values - reference))
                deviation[name] = float(error / np.max(np.abs(reference)))
        if "state" in computed:
            values, reference = computed["state"][:, 0], exact["state"][::3]
            if law in (3, 4):
                # psi of aging and slip law spans orders of magnitude
                error = np.max(np.abs(np.log(values) - np.log(reference)))
            else:
                error = np.max(np.abs(values - reference)) / np.max(np.abs(reference))
            deviation["state"] = float(error)
        label = f"FL={law}"
        if int(rupture.get("thermalPress", 0)):
            label += " with thermal pressurization"
        if method is Inplane:
            label += " in plane"
        check(f"a uniform slip under {label}", deviation.pop("slip-rate"), 1e-5)
        check(
            f"what the Gauss points report of a uniform slip under {label}",
            fault1d.largest(*deviation.values()),
            3e-5,
        )
        # the times of the events, which both take between the steps of the
        # method, where a slip rate that sets in with a kink, as that of FL=6
        # and FL=7 does, crosses fault1d.RUPTURE_SLIP_RATE elsewhere than
        # between the finer steps of fault1d
        sampled = {name: value[::3] for name, value in exact.items() if np.ndim(value)}
        sampled["rupture-time"] = fault1d._first_crossing(
            sampled["time"], sampled["slip-rate"], fault1d.RUPTURE_SLIP_RATE
        )
        events = ["rupture-time"]
        if not problem.imposed:
            sampled["dynamic-stress-time"] = problem.friction.weakened(sampled)
            events.append("dynamic-stress-time")
        deviation = 0.0
        for name in events:
            value, reference = computed[name][0], sampled[name]
            if reference is None:
                deviation = max(deviation, 0.0 if np.isnan(value) else math.inf)
            else:
                # an event that only the reference has is infinitely far off
                deviation = max(
                    deviation,
                    math.inf if np.isnan(value) else abs(value - reference) / 3e-5,
                )
        check(
            f"the rupture and dynamic stress times of a uniform slip under {label}, "
            "in steps",
            deviation,
            1e-2,
        )

    # the imposed slip rates of fault1d-imposed.yaml, along z
    imposed = {"strike_slip": 0.0, "dip_slip": -1.0, "rupture_onset": 1.5625e-2}
    imposed.update({"tau_S": 1.5625e-2, "tau_R": 6.25e-2, "rupture_rise_time": 6.25e-2})
    for law in (33, 34):
        uniform(law, {"FL": law, "XRef": -1.0e5}, imposed)
    # in plane, along y, where the uniform slip transfers nothing either
    uniform(
        33,
        {"FL": 33, "XRef": -1.0e5},
        {**imposed, "strike_slip": -1.0, "dip_slip": 0.0},
        Inplane,
    )
    given = {"s_xx": -120.0e6, "s_xy": 72.0e6, "nuc_xy": 14.0e6}
    given.update({"mu_s": 0.677, "mu_d": 0.525, "d_c": 0.08})
    uniform(16, {"FL": 16, "t_0": 0.02, "XRef": -1.0e5}, given, Inplane)
    # thermal pressurization, of fault1d-rs-fvw-tp.yaml and SEISSOL_TP, with an
    # initial pore pressure
    thermal = {
        "thermalPress": 1,
        "tp_iniTemp": 483.15,
        "tp_iniPressure": -20.0e6,
        "tp_thermalDiffusivity": 1.0e-6,
        "tp_heatCapacity": 2.7e6,
        "tp_undrainedTPResponse": 0.1e6,
    }
    shear_zone = {"tp_halfWidthShearZone": 0.005, "tp_hydraulicDiffusivity": 4.0e-4}
    regularized = {"pc_vstar": 0.1, "pc_prakashLength": 0.01}
    for law, extra, pressurized in (
        (6, regularized, False),
        (1058, {}, False),
        (16, {}, True),
        (6, regularized, True),
    ):
        given = {"s_xx": -120.0e6, "s_xz": 72.0e6, "nuc_xz": 14.0e6}
        given.update({"mu_s": 0.677, "mu_d": 0.525, "d_c": 0.08})
        if law == 1058:
            given.update({"d_c": 0.01, "s_xz": 75.0e6})
        rupture = {"FL": law, "t_0": 0.02, "XRef": -1.0e5, **extra}
        if pressurized:
            given.update({"s_xx": -132.0e6, "cohesion": -4.0e6, **shear_zone})
            rupture.update(thermal)
        uniform(law, rupture, given)
    parameters = {
        "rs_f0": 0.6,
        "rs_sr0": 1e-6,
        "rs_b": 0.012,
        "rs_iniSlipRate1": 1e-16,
        "rs_iniSlipRate2": 0.0,
        "t_0": 0.02,
        "XRef": -1.0e5,
    }
    loading = {"s_xx": -120.0e6, "s_xz": 75.0e6, "nuc_xz": 40.0e6}
    for law, extra, changes, pressurized in (
        (3, {"rs_a": 0.008, "rs_sl0": 0.02}, {}, False),
        (4, {"rs_a": 0.008, "rs_sl0": 0.1}, {}, False),
        (7, {"rs_a": 0.008, "rs_sl0": 0.02}, {"s_xz": 70.8e6}, False),
        (103, {"rs_a": 0.01, "rs_sl0": 0.2, "rs_srW": 0.1}, {"s_xz": 40.0e6}, False),
        (103, {"rs_a": 0.01, "rs_sl0": 0.2, "rs_srW": 0.1}, {"s_xz": 34.0e6}, True),
    ):
        given = {**loading, **changes, **extra}
        rupture = {**parameters, "FL": law}
        if law == 103:
            given["nuc_xz"] = 45.0e6
            rupture.update({"rs_b": 0.014, "rs_muW": 0.2})
        if pressurized:
            given.update(shear_zone)
            rupture.update(thermal)
        uniform(law, rupture, given)
    return failures


def main(argv=None):
    """Runs the comparison with closed forms (`self-test`)."""
    import argparse
    import sys

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser(
        "self-test", help="check the method against independent solutions"
    )
    args = parser.parse_args(argv)
    if args.command == "self-test":
        if not scipy_loads():
            print(
                "skipped: the method needs scipy, which is not there or does not load"
            )
            return 77
        failures = self_test()
        if failures:
            print(f"{len(failures)} of the checks failed", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

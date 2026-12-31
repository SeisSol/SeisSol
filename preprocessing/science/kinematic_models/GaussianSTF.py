"""The slip rate function of friction law 34, from the steps of a smooth function."""

from math import exp


def SmoothStep(time, Tnuc):
    """Rises smoothly from 0 to 1 between the times 0 and `Tnuc`."""
    if time <= 0:
        return 0
    elif time < Tnuc:
        return exp((time - Tnuc) ** 2 / (time * (time - 2.0 * Tnuc)))
    else:
        return 1.0


def GaussianSTF(time, Tnuc, dt):
    """What the smooth step gained during the last `dt`."""
    if time > 0 and time < Tnuc:
        Gnuc = SmoothStep(time, Tnuc) - SmoothStep(time - dt, Tnuc)
    else:
        Gnuc = 0
    return Gnuc

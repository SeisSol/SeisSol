..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _time_step_width:

Time step width
===============

Every cell has a largest time step, which follows from its shape, its largest wave speed :math:`v` and
the convergence order :math:`O`. With global time stepping, the smallest one of them is the time step of
all cells; with :doc:`local time stepping <local-timestepping>`, it determines the cluster of the cell.
``FixTimeStep`` is an upper limit for all cells.

.. code-block:: Fortran

    &Discretization
    ...
    TraceCFL = 1.0
    /

There are two rules for the time step of a cell, each with a CFL number of its own. The rule by
``TraceCFL`` applies if this parameter is given, or if ``CFL`` is not; it is 1 if not given.
The rule by ``CFL`` applies if this is the only one of the two in the parameter file.

The rule by the trace constant
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

    \Delta t = \mathtt{TraceCFL} \cdot \frac{\kappa}{G v}, \qquad
    G = \max_w \frac{\int_{\partial K} w^2 \, \mathrm{d}S}{\int_K w^2 \, \mathrm{d}V}

The trace constant :math:`G` of the cell :math:`K` is the largest value that this ratio takes for a
polynomial :math:`w` of the degree :math:`O - 1`. No more than :math:`v G` times the energy in the cell
can pass its boundary per unit of time. The number :math:`\kappa` depends on the order alone:

================ ==== ==== ===== ===== ===== ===== ==== ==== ==== ==== ====
order            2    3    4     5     6     7     8    9    10   11   12
================ ==== ==== ===== ===== ===== ===== ==== ==== ==== ==== ====
:math:`\kappa`   1.99 1.99 1.987 1.979 1.971 1.954 1.93 1.90 1.85 1.82 1.76
================ ==== ==== ===== ===== ===== ===== ==== ==== ==== ==== ====

Above the order 12, :math:`\kappa = 2 \ln 2 \approx 1.386`, which is proven for every order.

With this measure, the CFL number means the same for each order and for each shape of a cell:

* Up to 1, i.e. :math:`v \Delta t G = \kappa`, no polynomial loses more energy through the boundary of the
  cell within a time step than there is in the cell. That is proven for every tetrahedron, and makes a step
  stable whose corrector tests the fluxes with functions that the equation moves along. The corrector of
  SeisSol keeps its test functions at rest. There is no proof for that, but in all of our computations, it
  was stable up to 1 as well.
* From :math:`v \Delta t G = 2` on, this fails for flat cells of which two vertices almost coincide. For
  these cells, the corrector of SeisSol becomes unstable at the same number: the solution in a single cell
  then grows by more than a thousandth in each step. Hence, SeisSol warns if ``TraceCFL`` is larger than 1.
* Cells of a better shape allow more, above all in an elastic medium, where only a part of the waves has the
  speed :math:`v`.

For the orders from 4 on, :math:`\kappa` is as large as the proofs allow. For the orders 2 and 3, it would allow 2 and
1.993. There, we have chosen 1.99, to keep a distance to 2: right above it, waves grow at once, at 2.002 already by a
thousandth per step (order 2, acoustic medium).

How much more a cell allows also depends on the numerical flux (see :doc:`numerical-flux`). On meshes of equal cells,
waves start to grow at the following values of :math:`v \Delta t G`, depending on the shape of the cells and on the
order (2 to 6). The elastic medium has :math:`\lambda = \mu`.

=================================================== ===================
medium and flux                                     :math:`v \Delta t G`
=================================================== ===================
acoustic, ``godunov``                               2.0 to 2.5
elastic, ``godunov``                                2.2 to 2.8
elastic, ``rusanov``                                2.0 to 2.3
elastic, ``godunov-shearcentered`` on all faces     1.3 to 2.4
=================================================== ===================

The Rusanov flux treats all waves as if they had the speed :math:`v`, and hence leaves little reserve. With
``godunov-shearcentered`` on all faces, the default is too much for many meshes; take ``TraceCFL = 0.6`` there. Next to
a fault only, which is what it is meant for, it was stable up to 2.09.

The rule takes the largest wave speed of a cell as it is, also in an anisotropic medium, where it depends on the
direction. :math:`G` depends on the four heights of the cell alone. SeisSol interpolates it in a table over all shapes,
which makes it up to 1 % too large, but never too small. For a regular tetrahedron, it is
:math:`5 / r`, :math:`8.4 / r`, :math:`11.8 / r`, :math:`16.9 / r`, :math:`21.7 / r`, :math:`28.5 / r` and
:math:`34.8 / r` for the orders 2 to 8, and :math:`43.3 / r`, :math:`51.3 / r`, :math:`61.3 / r` and
:math:`71.0 / r` for the orders 9 to 12, with the radius :math:`r` of the insphere; for the flat cells
above, it is the largest one, namely up to 1.7 times as large.

The rule by the insphere
~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

    \Delta t = \mathtt{CFL} \cdot \frac{2 r}{(2 O - 1) v}

This rule knows the shape of a cell only by the radius :math:`r` of its insphere, and what the number
means depends on both the shape and the order. In an acoustic medium, the condition above holds up to 0.64
for a regular tetrahedron and up to 0.40 for the flat cells at order 4, but up to 0.54 and 0.32 at order 6.
The following table lists the time step with ``TraceCFL = 1``, relative to the one with ``CFL = 0.5``:

================================================ ==== ==== ==== ==== ==== ==== ==== ==== ==== ==== ====
order                                            2    3    4    5    6    7    8    9    10   11   12
================================================ ==== ==== ==== ==== ==== ==== ==== ==== ==== ==== ====
regular tetrahedron                              1.19 1.18 1.18 1.05 1.00 0.89 0.83 0.75 0.69 0.62 0.57
a sixth of a cube, around its diagonal           1.18 1.17 1.14 1.03 0.96 0.86 0.79 0.71 0.65 0.59 0.54
flat: one vertex above the middle of the others  1.06 1.05 0.98 0.89 0.81 0.73 0.66 0.60 0.54 0.50 0.45
thin: one vertex far away from the others        1.06 1.05 0.97 0.87 0.79 0.71 0.64 0.58 0.52 0.48 0.43
flat: two vertices almost coincide               0.93 0.88 0.79 0.71 0.63 0.57 0.51 0.46 0.42 0.38 0.35
================================================ ==== ==== ==== ==== ==== ==== ==== ==== ==== ==== ====

At higher orders, the insphere rule thus takes steps that are far too long: with ``CFL = 0.5``, the step at order 10
is 1.5 to 2.4 times the one with ``TraceCFL = 1``. We have seen runs with ``CFL = 0.5`` become unstable at the orders 8, 10,
and 12. SeisSol warns if ``CFL`` is too large even for a regular tetrahedron: for 0.5, that is from order 7 on.

Other limits
~~~~~~~~~~~~

Both rules are about the waves. Of everything else in a cell, only attenuation limits the time step for
stability, because its mechanisms relax explicitly in time. The cells with attenuation, and no others, take time
steps of at most a sixth of the period of the fastest mechanism (see :ref:`attenuation`), whatever
``FixTimeStep`` is.

The following do not lower the CFL number that is stable, and so they have no limit of their own. We have tested
that at order 4 with flat cells (cubes squeezed to a quarter of their width, cut into six tetrahedra), starting
from noise. All of them were stable as far as the waves alone:

* friction: linear slip weakening, also with a slip-weakening distance of :math:`10^{-5}` m, and rate-and-state
  friction, also with thermal pressurization,
* plasticity, with relaxation times ``Tv`` from zero to a hundred time steps,
* the drag in a poroelastic medium, with permeabilities from :math:`10^{-16}` to :math:`10^{-8}` m²,
* free surfaces, also with gravity, and absorbing boundaries.

A shorter time step can still be more accurate. What a point source releases within a time step enters its cell
at the end of the step, and the plastic relaxation follows the elastic step. Both are errors of the first order
in the time step. For a point source with a Gaussian moment rate, we have found errors of 1 to 5 % at the largest
time step, and half of that at half of the time step. The error by the size of the cells was larger at the same
receivers.

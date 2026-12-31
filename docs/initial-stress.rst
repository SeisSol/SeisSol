..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _initial-stress:

Initial stress
==============

SeisSol computes how the stress changes. The stress that the rock has before the earthquake
enters a run at two places only:

- on the faults, whose strength and stress drop it sets, from the file of the faults
  (``ModelFileName`` in ``&DynamicRupture``);
- in the off-fault plasticity, which adds it to the change to find out where the rock yields,
  from the file of the plasticity (``PlasticityFileName`` in ``&Equations``, or the material file).

No part of a run asks whether this stress carries the weight of the rock. If it does not, no
wave starts that would tell. Still, the strength of a fault may not fit the rock beside it, and
rock may yield from the first timestep on.

SeisSol can check how well a stress carries the weight, and it can bring one into balance: a
pre-run finds the stress in which the rock is at rest, and the run takes it from there.

When it is in balance
---------------------

The stress :math:`\sigma`, in which a tension is positive, carries the weight if

.. math::

   \nabla \cdot \sigma + \rho \mathbf{g} = 0,

with the density :math:`\rho` of the rock and all that is in it, and if there is no traction at
the surface. Under a flat surface, a vertical stress equal to the weight above does, together with
horizontal stresses that depend on the depth only. Horizontal stresses that change along their own
direction need shear stresses as well. Under topography, or where the density changes sideways,
those that are a share of the vertical stress already do.

Rock yields, and a fault slips, according to the effective stress
:math:`\sigma' = \sigma + p I`, which leaves out the pressure :math:`p` in the pores, and files
often give this one. The weight rests on both.

What the check says
-------------------

A check of the run as far as the material model (see :ref:`parameter-check`) compares the stress
with the weight, the surface, the strength of the rock and the faults:

.. code-block:: bash

    ./SeisSol_YOUR_CONFIGURATION --check --check-depth=model parameters.par

It takes the stress of the rock from the file of the plasticity. For a run without plasticity, or
to give the pore pressure as well, name a file for it:

.. code-block:: fortran

  &Equilibrium
  StressFile = 'stress.yaml'   ! s_xx, s_yy, s_zz, s_xy, s_yz, s_xz, and p with effective stresses
  /

For the SCEC benchmark TPV13, whose plasticity takes effective stresses, it says:

.. code-block:: none

  The initial stress of the rock against its weight, at 3937 of 3937 nodes of the mesh, from "tpv12_13_material.yaml"
    the stress carries 62.9 % of the weight on average (if it is an effective stress, give the pore pressure as p)
    force that is missing: 37.1 % of the weight or less at half of the nodes, 40.58 % or less at 99 % of them, up to 62.02 % at (18657.4, -20000, -11024.1)
    traction at the surface: none
    yield from the start: no cells
    traction on the faults against the one in the rock beside them: the same

The water in the pores carries the rest, 1000 of 2700 kg/m\ :sup:`3`. With its pressure ``p`` in
the file, the stress carries 99.9 % (the benchmark has 9.8 m/s\ :sup:`2` for the gravity, the run
9.81).

The lines tell:

- **What the stress carries on average.** Much less than all of it hints at effective stresses
  without their ``p``, and a few percent less or more at a density that is not the one of the
  material file.
- **The force that is missing at the nodes of the mesh**, as a share of the weight of the rock
  around each of them: what linear finite elements would push the node with. It also tells of a
  stress that jumps from one cell to the next, e.g. between two mesh groups. In cells in which the
  stress jumps or bends, the check only knows it at its points, and finds some force even if the
  stress is in balance; in TPV13, the horizontal stresses do so at a depth of 11951 m.
- **The traction at the surface**, which nothing holds there: of the effective stress, so that the
  water above a sea floor counts as its pore pressure.
- **How many cells yield from the start**, at the points of the plasticity, and how far their
  stress is beyond the strength at most, as :math:`\sqrt{J_2}` of the Drucker-Prager criterion.
- **How far the traction on the faults is from the one of the rock beside them**, of which it
  takes the mean of both sides.

On a large mesh, it looks at about 8000 of the nodes with all cells around them, and at as many
faces of the surface and of the faults, spread evenly over the mesh. It leaves out fluids, and
cannot evaluate a model that reads files with ASAGI. In the report of the check
(``--check=<file>``), the numbers are in ``initialStress``.

Bringing it into balance
------------------------

Under topography, or where the density changes sideways, there is no formula for a realistic stress
that carries the weight. A pre-run finds one:

.. code-block:: bash

    ./SeisSol_YOUR_CONFIGURATION --equilibrium parameters.par

It starts from the stress of the file, lets the rock move under its weight, and takes the motion
out of it until it rests. It writes the stress to ``<OutputFile>-equilibrium.h5``, and the run
takes it from there:

.. code-block:: fortran

  &Equations
  InitialStressFile = 'output/run-equilibrium.h5'
  /

The pre-run does not look at this parameter, so that one parameter file is enough for both. The
check, on the other hand, does: with it, it tells how well the stress of the pre-run carries the
weight, and which of the rock yields under it. For TPV13, the force missing falls from up to
49.75 % of the weight around a node to 0.29 %.

The stress to start from matters. The pre-run adds what the weight lacks, and this as elastic
rock would: it cannot know what has happened to the rock since it formed. The horizontal stress of
the tectonics, or a ratio between the horizontal and the vertical stress, has to be in the file.

What the pre-run computes
~~~~~~~~~~~~~~~~~~~~~~~~~

It has the mesh and the materials of the run, and computes its waves. The unknown stress is the
whole one, though, not the change, and there is the weight:

.. math::

   \rho \, \partial_t \mathbf{v} = \nabla \cdot \sigma + \rho \mathbf{g} - s \rho \mathbf{v},

where the rate :math:`s` damps the motion. The surface is free, and so is the one of the sea. The
faults are closed; there are no sources; and the rock neither yields nor attenuates waves. A fluid
starts from the pressure of its own weight, whatever the file says.

With the pressure ``p`` of the pores in the file, the stress is the effective one, before and
after. The pressure stays as it is, and carries its part of the weight.

The sides and the bottom of the model must not hold the rock up while it settles. All faces of the
mesh that have no free surface become rollers for the pre-run: the rock moves along them, but not
across, and they keep the shear traction that the file gives. ``Sides = 'fixed'`` lets nothing move
there. That is needed if nothing else holds the model, as on a slope with periodic sides. SeisSol
warns if the walls leave the model a direction to slide in.

.. code-block:: fortran

  &Equilibrium
  StressFile = 'stress.yaml'         ! the stress to start from; the one of the plasticity if not given
  Tolerance = 1.0e5                  ! the stress that the rock may still lack to carry its weight, in Pa
  Sides = 'rollers'                  ! or 'fixed'
  Configuration = 'elastic-o4-f64'   ! the one that the pre-run computes in; those of the run if not given
  Damping = 0.7                      ! the rate s, in 1/s; from the size of the model if not given
  MaximumTime = 300.0                ! the simulated time after which it gives up, in s
  /

How long it takes, and how good it is
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The motion fades fastest if the slowest oscillation of the model just does not swing any more, and
so SeisSol chooses the damping by the size of the model and its wave speeds. The rest comes after
the time that a P wave takes to cross the model a few times. Every so often, the log says how much
of the weight the damping still carries:

.. code-block:: none

  The rock extends over 40 x 30 x 20 km; its slowest oscillation takes about 17.2516 s. The motion fades at 0.728418 1/s, and the pre-run looks at the stress every 2.74568 s, for up to 274.568 s.
  The stress lacks up to 0.642183 MPa of what carries the weight (tolerance: 0.1 MPa); it changed by up to 15.753 MPa in the last 2.74568 s.
  ...
  The stress lacks up to 0.0587648 MPa of what carries the weight (tolerance: 0.1 MPa); it changed by up to 0.821026 MPa in the last 2.74568 s.
  The stress is at rest.

If soft layers make the model swing slower than estimated, the damping adapts itself.

The pre-run ends when the rock lacks less than ``Tolerance`` at two looks in a row. How near the
stress is to the exact one then also depends on the cells:

- The settling rock sends waves, and what the cells do not resolve of them stays behind as small
  stresses that hold each other. They become smaller with the order very fast. On a slope of
  20\ :math:`^\circ` with three layers, the stress is off by 7e-4, 3e-4, 1e-6 and 2e-7 of its
  largest value with the orders 2, 3, 4 and 6. **Take order 4 or higher**; an order lower than the
  one of the run makes the pre-run cheaper, and its file fits any order.
- Along the ground of a sharp valley, and at every other edge of the surface that points into the
  rock, the stress of the waves is singular. In the cells there, a part of what the first stress
  lacked stays behind, at any order and size of the cells: about 1 % below flanks of 14\ :math:`^\circ`
  and 27\ :math:`^\circ`. The stress carries the weight there as well, but it is not quite the one of
  an elastic rock that has settled. So start from a stress that lacks as little as possible, e.g.
  with the weight of the rock right above each point, up to the topography.
- A stress that jumps has to do so at faces of the mesh, e.g. between two mesh groups. Within a
  cell, no polynomial holds a jump. It overshoots, there may be rock that yields for this reason
  only, and the stress goes on to change a little even though it carries the weight. TPV13 has such
  a jump at a depth of 11951 m: 0.2 % of its cells yield from the start with the stress of the
  pre-run, and none with the one of the file.
- In single precision, no ``Tolerance`` below about 1e-5 of the largest stress makes sense.

What the run takes from it
~~~~~~~~~~~~~~~~~~~~~~~~~~

- **The plasticity** takes the stress at its points. Its own file needs ``bulkFriction`` and
  ``plastCo`` only; if it gives a stress as well, that one does not count.
- **The faults** take the mean of the stresses on both sides, at each of their points, if their file
  gives neither ``s_xx``, ... nor ``T_n``, ... . If it does, its stress counts, and the log says how
  far it is from the one of the rock. A stress for the nucleation still comes from the file of the
  faults. Faults in porous rock have to give the pore pressure ``p`` there in any case.

The run may have any number of processes, other time steps, and other orders and precisions than
the pre-run, but it needs the same mesh. If the file belongs to another one, or if the pre-run did
not come to rest, the run stops at its start.

The file
~~~~~~~~

The file is HDF5, with one row for each cell of the mesh, in the order of the mesh file:

- ``stress``: for each of ``s_xx``, ``s_yy``, ``s_zz``, ``s_xy``, ``s_yz``, ``s_xz`` the
  coefficients of the basis functions of the cell, in Pa;
- ``pressure``: the ones of the pressure in the pores, if the stress is an effective one;
- ``corners``: the coordinates of its four corners, by which the run finds out whether it has the
  same mesh;
- the attributes ``order``, ``atRest`` (1 or 0), ``time`` (the simulated time of the pre-run), and
  ``remaining`` (the stress that the rock still lacks to carry its weight, in Pa).

What it cannot do
~~~~~~~~~~~~~~~~~

- Porous rock whose fluid flows (``poroelastic``) is not supported. Compute the pre-run with
  another executable, and effective stresses.
- The rock stays elastic. Where the stress in balance is beyond the strength, the run lets it yield
  from its start; the check says how many cells do.
- The gravity is the one of the run (``GravitationalAcceleration``), and points along -z everywhere.
- On GPUs, the pre-run needs a build with TensorForge.

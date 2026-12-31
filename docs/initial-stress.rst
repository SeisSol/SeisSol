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

When it is in balance
---------------------

The stress :math:`\sigma`, in which a tension is positive, carries the weight if

.. math::

   \nabla \cdot \sigma + \rho \mathbf{g} = 0,

with the density :math:`\rho` of the rock and all that is in it, and if there is no traction at
the surface. Under a flat surface, and with a density that depends on the depth only, that is a
vertical stress equal to the weight above, and horizontal stresses that depend on the depth only.
Topography, and a density that changes sideways, need shear stresses as well.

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

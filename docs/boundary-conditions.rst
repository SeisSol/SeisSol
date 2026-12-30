..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _boundary_conditions:

Boundary conditions
===================

Every face of the mesh carries a face type. Interior faces and dynamic rupture faces
join two cells; the remaining types close the domain and are evaluated from the cell
behind the face alone. Which mesh tag maps to which face type is described in
:doc:`puml-mesh-format`; this page describes what the types do.

Overview
--------

.. list-table::
   :header-rows: 1
   :widths: 22 12 66

   * - Face type
     - Default tag
     - What it does
   * - ``regular``
     - 0, 6
     - An interior face between two cells.
   * - ``freeSurface``
     - 1
     - The traction vanishes on the face.
   * - ``freeSurfaceGravity``
     - 2
     - The surface may move, with the hydrostatic pressure of its own elevation
       acting on it. Requires a cell without shear, see below.
   * - ``dynamicRupture``
     - 3, ≥ 65
     - A frictional interface; see :doc:`dynamic-rupture`.
   * - ``dirichlet``
     - 4
     - The exterior state is an affine function of the interior one, read from a
       file: walls, planes of symmetry, prescribed states.
   * - ``outflow``
     - 5
     - Absorbing: outgoing waves leave, nothing comes back in.
   * - ``analytical``
     - 7
     - The exterior state is the analytical solution of the scenario.

Not every boundary condition is available in every build. A material model states
which face types are defined for it, and a solver states which ones its kernels
implement; a mesh that uses one that is not available is rejected at startup, with
the reason. The free surface with gravity additionally has to be checked per cell,
since its precondition is a property of the material in the cell rather than of the
material model.

Free surface
------------

The traction on the face is zero. Nothing has to be configured.

Free surface with gravity
-------------------------

The surface is free to move, and the hydrostatic pressure of its own elevation acts
on it. This is the ocean surface in a tsunami setup. The surface elevation follows an
ODE that is integrated along with the timestep, and its potential energy is reported
in the :doc:`energy-output`.

The ODE is closed with a single pressure and a scalar acoustic impedance, so the cell
behind the face must not carry shear. The cells of the ``acoustic`` and the
``viscoacoustic`` configurations never do. In an elastic or a viscoelastic run this means
the cell needs a vanishing shear modulus — which is how an ocean column is modelled,
coupled to the solid through the same solver. A face of this type on a cell with shear is
rejected at startup, and so is one on an anisotropic or a poroelastic cell.

The gravitational acceleration is set in the equations block:

.. code-block:: Fortran

  &equations
  GravitationalAcceleration = 9.81
  /

It acts along the normal of the surface, against the elevation. So the surface at rest
is a level one of the gravity field: a plane, or, with curved cells (see
:doc:`curvilinear-elements`), e.g. the sphere of an ocean on a planet, along which the
normal turns from point to point. The oscillation of such an ocean is known in closed
form, and one of the initial conditions of SeisSol (``Ocean_sphere``, see
:doc:`initial-condition`).

Absorbing
---------

Only the outgoing characteristics leave the domain and nothing enters. This is exact
for a wave arriving perpendicular to the face and increasingly approximate the more
oblique the incidence, so place absorbing boundaries far enough from the region of
interest, or put a :doc:`sponge` in front of them, for which SeisSol can add the cells itself
(see :ref:`absorbing-layer`).

Dirichlet
---------

The state in the ghost cell behind the face is an affine function of the state inside:

.. math::

   q_\text{ghost} = A \, q_\text{inside} + b

Both :math:`A` and :math:`b` are read from an :doc:`easi` file, named in the equations
block:

.. code-block:: Fortran

  &equations
  BoundaryFileName = 'boundary.yaml'
  /

The condition is sampled once per face, at the face barycenter, so it may vary from
face to face but not within one. On a curved face, one that is stated in the coordinates
of the face (see below) refers to those at every point.

With several simulations (fused ones, or more with ``SimCount``), ``BoundaryFileName<i>``
gives the simulation ``i`` of the run, counted from zero, a condition of its own; a
simulation without one takes the one of ``BoundaryFileName``. The simulations fused into a
cell share the map :math:`A` of its faces and the frame it is stated in (see below), so
their conditions can differ in the offset :math:`b` only; the copies of the cells that
``SimCount`` adds can take any condition.

Terms
~~~~~

The entries of :math:`A` are named ``map_{to}_{from}`` and those of :math:`b` are
named ``const_{to}``, where both names are quantities of the material at hand. For an
elastic material these are

.. code-block:: text

  s_xx  s_yy  s_zz  s_xy  s_yz  s_xz  v1  v2  v3

Entries that are not supplied default to the identity for :math:`A` and to zero for
:math:`b`, so a file only states what it changes.

If the cells of a run are of several media, e.g. of a solid and of a fluid (see
:ref:`several_configurations`), the file states the terms of all of them, and each cell takes
those between the quantities of its own medium. A term that no medium of the run has is an
error, and the message lists the names it could have been.

The offset :math:`b` prescribes a state over the timestep and is weighted with the
timestep width accordingly.

Frame
~~~~~

By default the condition is stated in global coordinates. A condition that mirrors or
fixes a direction is diagonal in the face-aligned basis instead, and on a boundary
that is not axis-aligned it cannot be written down globally at all. Setting

.. code-block:: yaml

  frame: 1

states the condition in the face-aligned basis, where the first axis is the face
normal, the second the strike direction and the third the dip direction. The
quantities keep their positions but refer to those axes, so for an elastic material

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Name
     - Means, with ``frame: 1``
   * - ``s_xx``
     - normal stress :math:`\sigma_{nn}`
   * - ``s_yy``, ``s_zz``
     - the in-plane normal stresses
   * - ``s_xy``, ``s_xz``
     - the shear tractions :math:`\sigma_{ns}`, :math:`\sigma_{nd}`
   * - ``s_yz``
     - the in-plane shear stress
   * - ``v1``
     - normal velocity
   * - ``v2``, ``v3``
     - the tangential velocities

``frame: 0``, the default, states the condition in global coordinates.

Along a curved face, the normal turns, and the two directions in the face with it: the
rigid wall below is one everywhere on a sphere.

Examples
~~~~~~~~

What has the opposite sign in the state outside vanishes at the face. A smooth wall, along which
a fluid slides, turns the normal velocity around:

.. code-block:: yaml

  !ConstantMap
    map:
      frame: 1
      map_v1_v1: -1.0

A solid slides along a smooth wall if there is no shear traction either. This is also its
plane of symmetry, so that half of a symmetric domain can be meshed:

.. code-block:: yaml

  !ConstantMap
    map:
      frame: 1
      map_v1_v1: -1.0
      map_s_xy_s_xy: -1.0
      map_s_xz_s_xz: -1.0

In a run with a solid and a fluid, this file serves both: the fluid has no shear traction and
takes the first term only. A porous solid needs ``map_v1_f_v1_f: -1.0`` as well, as no fluid
crosses the plane.

A rigid wall holds a solid in all directions:

.. code-block:: yaml

  !ConstantMap
    map:
      frame: 1
      map_v1_v1: -1.0
      map_v2_v2: -1.0
      map_v3_v3: -1.0

Where the mirror image has the opposite motion, the plane between the two is another plane of
symmetry, which holds a solid in its plane and lets it move freely along its normal:

.. code-block:: yaml

  !ConstantMap
    map:
      frame: 1
      map_v2_v2: -1.0
      map_v3_v3: -1.0
      map_s_xx_s_xx: -1.0

A porous solid needs ``map_p_p: -1.0`` as well.

Along each of the three directions, a solid needs a condition for its velocity or for its
traction. Where the state outside has both as they are inside, e.g. in the plane of a wall that
is given by the term ``map_v1_v1`` alone, there is none at all, and the face can let energy in.

A prescribed normal traction, stated globally on a boundary whose normal is the x
axis:

.. code-block:: yaml

  !ConstantMap
    map:
      const_s_xx: 1.0e6

.. _boundary_damaged_solids:

Damaged solids
~~~~~~~~~~~~~~

The state of a :doc:`damaged solid <damage>` holds the strain in place of the stress, and its terms
have the names of its components, ``eps_xx`` to ``eps_xz``. A condition can hold such a solid at a
face or let it move freely there, along the normal of the face and along each of the two directions
in it, but do nothing else. Along each of the three, it turns around either the velocity (``v1``,
``v2``, ``v3``) or the strain between this direction and the normal (``eps_xx``, ``eps_xy``,
``eps_xz``), which stands for the traction along it. So the rigid wall is the one above, and the
plane of symmetry is

.. code-block:: yaml

  !ConstantMap
    map:
      frame: 1
      map_v1_v1: -1.0
      map_eps_xy_eps_xy: -1.0
      map_eps_xz_eps_xz: -1.0

SeisSol stops at the start with any other condition at a damaged cell, among them all with an
offset. A curved face has to treat the two directions in it alike, and to state its condition in its
own frame, unless it is the same in every frame, as that of the rigid wall is. Where the boundaries
hold the background stress (``heldbackground``, see :doc:`damage`), the traction that vanishes is
the one without it.

Analytical
----------

The state behind the face is the analytical solution of the configured scenario,
evaluated at the face nodes, or at the points the flux of a curved face is integrated at,
and integrated over the timestep. It is used to measure
convergence against a known solution rather than to model a physical boundary.

The scenario has to be one that can be evaluated at an arbitrary time, not only at
:math:`t = 0`. Of the scenarios in :doc:`initial-condition` every analytically given
one qualifies; a scenario read from a file does not, since it supplies a state at
:math:`t = 0` alone. A mesh with analytical faces combined with such a scenario is
rejected at startup.

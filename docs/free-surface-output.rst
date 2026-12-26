..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _free_surface_output:

Free surface output
===================

Introduction
------------

Velocities and ground deformations can be imaged as a surface
representation, in a file that can be opened in ParaView. Threads or
nodes can be dedicated to write this output (see :ref:`asynchronous-output`),
but it is usually not necessary. The output to enabled in the Output
namelist:

.. code-block:: Fortran

  &Output
  SurfaceOutput = 1
  SurfaceOutputRefinement = 1
  SurfaceOutputInterval = 0.5
  surfacevtkorder = -1
  surfaceprojection = 'l2'
  surfacetimeseries = 'snapshot'
  /

If ``SurfaceOutputRefinement = 0``, one triangle is outputted for each
mesh cell. The unknowns are evaluated at the center of each cell.
``SurfaceOutputRefinement = 1`` subdivides each triangle, into 4
subtriangles. Higher SurfaceOutputRefinement would further subdivide
each subtriangle.

Every level multiplies the number of output cells per face by four, and the
refined surface is held in memory while the output is assembled, so a deep
refinement is expensive rather than impossible: from level 4 on, SeisSol warns
and states how many output cells that puts on every surface face.

``surfaceprojection`` controls how the solution reaches the output points. ``l2`` (the default)
averages over each subtriangle, which is what the free surface output has always done; the
alternative, ``pointwise``, evaluates the solution at the output points instead. Note that the
default differs from the one of ``wavefieldprojection``, so that both outputs keep the behavior
they had before they were unified.

variables
---------

   | **v1**, **v2**, **v3**: ground velocities, x y and z components
   | **u1**, **u2**, **u3**: ground displacements, x y and z components

Additionally, the writer outputs a quantity called "locationFlag", which has the values
0 and 1 when at the elastic or acoustic side of an elastic-acoustic interface.
In this way, we can distinguish between both sides of the interface even though they have the same coordinates.
It has the value 2 for an ordinary free surface boundary condition and the value 3 for a free surface with gravity
boundary condition.
This value can be used to filter the output (which contains all these surfaces), for example using Paraview's Threshold filter.

Region
------

The faces written may be restricted to a region given by a script or an easi file, which gives
``surface`` as a function of the position ``x``, ``y``, ``z``, of the ``group`` of the cell and of
the parameters of its material: a face is written if it is positive at one of its vertices. The
file is named by ``OutputRegionFileName`` and may give the region of the wavefield output as well,
see :ref:`output_region_file`.

.. code-block:: text

   # regions.sderiv: the free surface within 20 km of the epicenter
   in x, y
   out def surface = 2.0e4 - sqrt(x*x + y*y)

Derived outputs
---------------

``surfacescript`` names a program whose outputs are written along with the free surface, at the
same points; it is written like the one of the wavefield output (see :ref:`derived_outputs`). On a
face, a program reads the quantities of the cell the face belongs to, with their derivatives, and
the parameters of its material, and in addition the displacement of the face, ``u1``, ``u2``,
``u3`` (without derivatives); ``x``, ``y``, ``z`` are the output points on the face. The built-in
outputs are computed the same way, in one program with those of a script without state, and an
output of a script needs a name of its own, as for the wavefield. The state of a program lives
with the faces and is written to the checkpoints as for the wavefield, with the fingerprint of what
it depends on, its points (``surfacevtkorder``, ``surfaceoutputrefinement`` and
``surfaceprojection``) and the cadence of the calls. ``surfacescriptinterval`` bounds the time
between two evaluations of a program with state, as ``wavefieldscriptinterval`` does for the
wavefield.

.. code-block:: text

   # surface.sderiv: the peak ground displacement and velocity, and the divergence of the velocity
   in u1, u2, u3, v1, v2, v3, dx_v1, dy_v2, dz_v3
   state pgd = 0.0
   def displacement = max(pgd, sqrt(u1*u1 + u2*u2 + u3*u3))
   next pgd = displacement
   out pgd = displacement
   state pgv = 0.0
   def velocity = max(pgv, sqrt(v1*v1 + v2*v2 + v3*v3))
   next pgv = velocity
   out pgv = velocity
   out def divv = dx_v1 + dy_v2 + dz_v3

.. code-block:: Fortran

   &Output
   surfacescript = 'sderiv:surface.sderiv'
   /

High-Order VTKHDF Output
------------------------

The high-order free surface output can be enabled by setting ``surfacevtkorder`` in the ``output`` section to a positive value, corresponding to the order of the output polynomial per cell.

File groupings
--------------

``surfacetimeseries`` overrides ``outputtimeseries`` for the free surface
output, so that it can be written as one file for the whole run while the other
outputs stay one file per step, or the other way round. It takes effect only
with ``surfacevtkorder`` set; see :ref:`io_infrastructure` for what the
groupings are.

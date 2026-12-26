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
   import signal
   out def pgd = signal.peak(sqrt(u1*u1 + u2*u2 + u3*u3))
   out def pgv = signal.peak(sqrt(v1*v1 + v2*v2 + v3*v3))
   out def divv = dx_v1 + dy_v2 + dz_v3

.. code-block:: Fortran

   &Output
   surfacescript = 'sderiv:surface.sderiv'
   /

.. _ground_motion_outputs:

Ground motion over the whole run
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Measures of the ground motion need no time series of the surface: a program follows the time steps
and writes the measure alone. RotD50 of the horizontal velocity and the peak vertical one, both
after a high-pass of the second order at 0.1 Hz, with the library of sderiv:

.. code-block:: text

   # motions.sderiv
   import motion
   import signal
   out state def motions(v1, v2, v3, dt) =
     def v = signal.highpass([v1, v2, v3], 0.1, dt)
     def along = motion.rotated(v[0], v[1], motion.angles(180))
     in {rotd50 = motion.rotd50(signal.peak(along)), pgv_v = signal.peak(v[2])}

A filter that runs along with the simulation shifts the phase of the signal, which changes its
peaks. A recorded series is often filtered forward and then backward in time instead. That shifts
nothing, but needs the signal after the time in question. ``signal.zerophase(u, fc, h, n)`` does it
over a window: it keeps the last ``n`` values, runs the backward pass over them in every call, and
gives what the two passes make of them, the newest first, as if the series ended with the call. The
oldest, ``[n - 1]``, is the value of the whole series, ``n - 1`` calls late:

.. code-block:: text

   # zerophase.sderiv
   import motion
   import signal
   out state def motions(v1, v2, v3, dt) =
     def v = signal.zerophase([v1, v2, v3], 0.1, dt, n = 210)[209]
     def along = motion.rotated(v[0], v[1], motion.angles(180))
     in {rotd50 = motion.rotd50(signal.peak(along)), pgv_v = signal.peak(v[2])}

.. code-block:: Fortran

   &Output
   EpochInterval = 0.1
   surfacescript = 'sderiv:zerophase.sderiv'
   surfacescriptinterval = 0.1
   /

So the simulation has to run on for the length of the window after the motion of interest. Where it
does not, ``signal.zerophase_peak(v3, 0.1, dt, n = 210)`` is the peak that takes the values in the
window as if the series ended now.

- What the window cuts off is about 1e-4 of the signal if its ``n`` calls cover ``2.1 / fc``, 21 s
  here, and 1e-2 if they cover half of that. A window that covers less than a period of the corner,
  ``1 / fc``, ends the run in the call that fills it: ``zerophase`` has a check of it (see
  :ref:`checks <script_checks>`).
- The interval keeps ``n`` small, as the operations of the program grow with it; with a call per
  time step, the window would have to hold far more values. In turn, a peak misses what happens
  between two calls.
- The calls of a cell are a whole number of its time steps apart. So they may be closer than the
  interval, by up to a half where that is not much longer than a time step, and ``n`` has to allow
  for it.
- Every synchronization point is a call as well, i.e. wherever any output, the energies or a
  checkpoint is due. With ``EnergyOutputInterval = 0.05``, the window above covers only half of its
  21 s. The calls are exactly the interval apart if there is a synchronization point at each of its
  multiples and none in between. ``EpochInterval = 0.1`` gives those, and writes nothing (see
  :ref:`run-summary`); the intervals of all outputs then have to be multiples of 0.1, too.
- Every point keeps the window, ``n`` values of each signal and ``n`` time steps. The script above
  has 1,026 states of 8 bytes with those of the peaks (see ``sderiv check``), so a million output
  points take 8 GB. For its 11,840 operations SeisSol warns of an unusual size; the compiler took
  6 s for the kernel of a CPU and 13 s for that of an NVIDIA GPU.
- On an Intel GPU (Data Center GPU Max), the compiler takes 2.5 minutes for this kernel, at every
  start of SeisSol. The window cannot be much longer there: with ``n = 280``, the kernel still
  builds; with ``n = 420``, it needs more scratch memory than a thread of the GPU may have, and the
  run ends at its start.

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

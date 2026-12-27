..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _wave_field_output:

Wave field output
=================

Introduction
------------

The wavefield can be written in an hdf5 file, in order to visualize it in
ParaView. To speed up the process, it is recommended to dedicate a few
nodes to the writing tasks (see :ref:`asynchronous-output`).

Refinement
----------

| 0 (default): Refinement is disabled, i.e. only one cell is outputted
  for each element.
| 1: Refinement strategy is Face Extraction: 4 subcells per cell
| 2: Refinement strategy is Equal Face Area: 8 subcells per cell
| 3: Refinement strategy is Equal Face Area and Face Extraction: 32
  subcells per cell
| By default, the unknowns are evaluated at the center of the subcell; see
  ``wavefieldprojection`` below for the alternative.

.. note::

   Up to and including SeisSol v1.3, the subcells of a refined wavefield output were sampled in a
   different vertex labeling than the one the output mesh was built with. As a result, the value
   written for a subcell was the solution at the center of one of its siblings -- for
   ``refinement = 1``, three of the four subcells of every element were affected, and for
   ``refinement = 2`` and ``3`` the inner subcells were sampled at a point that is not the center
   of any subcell at all. Only ``refinement = 0`` was unaffected, since the center of the whole
   element is invariant under that relabeling. Output written with ``refinement > 0`` by an older
   version therefore differs from what SeisSol produces now, and the difference is not a
   regression.

wavefieldprojection
-------------------

Controls how the solution is transferred onto the output points:

| ``pointwise`` (default): the solution is evaluated at the output points. For
  ``wavefieldvtkorder = -1`` these are the subcell centers, so this reproduces the classic
  wavefield output.
| ``l2``: the solution is projected onto the output space in the L2 sense. For
  ``wavefieldvtkorder = -1`` this is the average over each subcell, which is conservative but
  differs from the point value by O(h^2).


.. _wavefield-iouputmask:

iOutputMask
-----------

iOutputMask allows switching on and off the writing of SeisSol unknowns.
The 6 first digits controls the components of the stress tensor
(sigma_xx, sigma_yy, sigma_zz, sigma_xy, sigma_yz, and sigma_xz),
and the 3 last digits the velocity components (u, v, w).
When using poroelasticity, 4 more flags are added, for pore pressure (p) and fluid velocities (u_f, v_f, w_f).

iPlasticityMask
---------------

iPlasticityMask allows switching on and off the writing of plasticity variables.
The 6 first digits controls the components of the off-fault plastic
strain tensor (ep_xx, ep_yy, ep_zz, ep_xy, ep_yz, and ep_xz),
and the last one the accumulated plastic strain (eta).

IntegrationMask
---------------

IntegrationMask allows switching on and off the writing of time integrated SeisSol unknowns.
The 6 first digits control the components of the time integrated stress tensor
(int_sigma_xx, int_sigma_yy, int_sigma_zz, int_sigma_xy, int_sigma_yz, and int_sigma_xz),
and the 3 last digits the displacement components (displacement_x, displacement_y, displacement_z).
Note that this output is associated with the prefix-low.xdmf file, and can only output
the cell average quantities.

The time integrals are those of the predictor over the time steps of each cell, added up in double
precision (also in a single-precision build): the integrals the scheme advances the solution with,
so that, e.g., the strain of the time integral of the velocity is the total strain of the scheme.


OutputRegionBounds
------------------

Using the OutputRegionBounds parameter, under the &Output heading, in
the parameter.par file, the user can define the region for which the
output is to be written. This region is provided in the following
format:

.. code-block:: Fortran

   OutputRegionBounds = xMin xMax yMin yMax zMin zMax

OutputGroups
------------------

Similar to the previous parameter, OutputGroups can be used to whitelist a set of
mesh groups (as specified in the xdmf mesh file) that are included in the wavefield output.
Cells whose group is not mentioned are not included in the output.
This feature works with OutputRegionBounds, only cells that satisfy both criteria are included.
It looks like this:

.. code-block:: Fortran

   OutputGroups = 1 2 ! only include groups 1 and 2

.. _output_region_file:

OutputRegionFileName
--------------------

A region of any shape is given by a model, a script (an sderiv module, ``sderiv:file`` or a
``.sderiv`` file, or a Lua model, ``lua:file`` or a ``.lua`` file) or an
:doc:`easi` file, named by ``OutputRegionFileName``. The model gives ``wavefield``, a function of
the position ``x``, ``y``, ``z``, of the ``group`` of a cell and of the parameters of its material
(see :ref:`script_material_parameters`; an easi file reads the position and the group only); a
cell is written if it is positive at one of its vertices, as with ``OutputRegionBounds``. A value
of a comparison (1 or 0) does, and so does a signed distance to the boundary of the region. The
model is evaluated once, when the output is set up. It works together with the two parameters
above: only the cells that satisfy all of them are included.

The same file may give ``surface``, the region of the free surface output (see
:doc:`free-surface-output`), where a face is written if ``surface`` is positive at one of its
vertices. An output the file does not name is not restricted, and a file that gives anything else
is an error.

.. code-block:: text

   # regions.sderiv
   in x, y, z, group
   # the wave field within 10 km of the hypocenter, in groups 1 and 2
   out def wavefield = if group <= 2 then 1.0e4 - sqrt(x*x + y*y + (z + 1.2e4)*(z + 1.2e4)) else 0.0
   # the free surface within the box |x| < 50 km, |y| < 30 km
   out def surface = abs(x) < 5.0e4 and abs(y) < 3.0e4

.. code-block:: Fortran

   &Output
   OutputRegionFileName = 'sderiv:regions.sderiv'
   /

Note that a region thinner than the cells may contain none of their vertices, and thus no cell:
widen it by the size of the cells.

Example
-------

| Here is an example of wavefield output parametrization:

.. code-block:: Fortran

   &Output
   OutputFile = '/output/prefix'
   iOutputMask     = 0 0 0 0 0 0 1 1 1
   iPlasticityMask = 0 0 0 0 0 0 1
   OutputRegionBounds = -5e3 5e3 -10e3 10e3 -8e3 0e0
   Format = 6                          ! Format (6=hdf5, 10= no output)
   TimeInterval = 5.0                  ! Index of printed info at time
   printIntervalCriterion = 2          ! Criterion for index of printed info: 1=timesteps,2=time,3=timesteps+time
   refinement = 1
   wavefieldvtkorder = -1
   wavefieldprojection = 'pointwise'
   wavefieldtimeseries = 'snapshot'
   /

File groupings
--------------

``wavefieldtimeseries`` overrides ``outputtimeseries`` for the wavefield output,
so that it can be written as one file for the whole run while the other outputs
stay one file per step, or the other way round. It takes effect only with
``wavefieldvtkorder`` set; see :ref:`io_infrastructure` for what the groupings
are.

At ``wavefieldvtkorder = -1`` and ``0`` the corners a cell shares with its
neighbors are written once, which makes the point array as large as the mesh
rather than as large as the mesh times the number of cells a vertex touches. The
merging happens within a rank, and can be switched off with
``SEISSOL_IO_VERTEXFILTER=0``.

High-Order VTKHDF Output
------------------------

The high-order wavefield output can be enabled by setting ``wavefieldvtkorder`` in the ``output`` section to a positive value, corresponding to the order of the output polynomial per cell.

.. _derived_outputs:

Derived outputs
---------------

``wavefieldscript`` names a program whose outputs are written along with the wavefield, at the
same points. It is an sderiv module (``sderiv:file`` or a ``.sderiv`` file) or a Lua module
(``lua:file`` or a ``.lua`` file), written pointwise. A program reads the quantities by name:

| ``q`` -- a quantity of the solution, e.g. ``v1`` or ``s_xx``
| ``q_r0``, ``q_r1``, ``q_r2`` -- its derivative along the reference coordinates of the cell
| ``dx_q``, ``dy_q``, ``dz_q`` -- its derivative in space
| ``int_q`` -- the time integral of ``q`` since the start, as the ``int-`` outputs write it (and
  its derivatives as above, e.g. ``dx_int_v1``)
| ``ep_xx`` ... ``eta`` -- the plastic strain, with plasticity
| ``rho``, ``mu``, ``lambda``, ... -- a parameter of the material of the cell (see
  :ref:`script_material_parameters`), the same at all points of the cell
| ``jinv00`` ... ``jinv22`` -- the inverse Jacobian of the cell, ``jinvkd`` = d xi_k / d x_d
| ``x``, ``y``, ``z``, ``t`` -- the output point and the time
| ``dt`` -- the time since the previous evaluation of the point

The values and derivatives are taken from the coefficients of the cell directly, so a program
pays for each of them once however many outputs read it. The built-in outputs (the quantities,
``int-`` quantities, strain, rotation and plastic strain) are computed the same way, and in the
same program as those of the script: what both read is computed once. An output of the script
therefore needs a name of its own; one that has the name of a built-in output (``v1`` with
``iOutputMask`` writing ``v1``, say) is an error at startup. A script with state stays a program
of its own, which follows the time steps (see below), so that the built-in outputs are still
only computed when they are written.

In a run of several materials, an output of the script that reads what the material of a
configuration does not have (``s_xx`` of a solid in the cells of a fluid, say) is NaN in its cells
(see :ref:`several_configurations`).

A program without state is evaluated when the output is written. A program with state follows
every time step of the cells, on the CPU and on a GPU, where it runs with its state in the memory
of the GPU, so that e.g. a maximum over time does not miss what happens between two outputs. Where
its outputs read the states only through their next values -- the value of ``state s = c next e`` is
one --, a step only updates the states, and the outputs are computed when they are written, from the
states the last step left: the same values, without the cost of a median over many angles, say, at
every step:

.. code-block:: text

   # pgv.sderiv
   in v1, v2, v3, dx_v1, dy_v2, dz_v3, int_v1, dt
   out def pgv = state s = 0 next max(s, sqrt(v1*v1 + v2*v2 + v3*v3))
   # the displacement, summed over the time steps
   out def u1 = state s = 0 next s + v1 * dt
   # the displacement, from the time integral of the solver
   out def u1int = int_v1
   out def divv = dx_v1 + dy_v2 + dz_v3

Where following every time step costs too much, ``wavefieldscriptinterval`` in ``&Output`` bounds
the time between two evaluations instead: a cell is then evaluated after every k-th time step of its
time cluster, k steps the most that fit into the interval (at least one), and always after the step
that ends at a synchronization point, i.e. where any output, the energies or a checkpoint is due.
The time steps stay what they are; ``dt`` is the time since the previous evaluation, which a maximum
then takes at fewer times, and a state that sums ``v1 * dt`` sums over longer steps:

.. code-block:: Fortran

   &Output
   wavefieldscript = 'sderiv:pgv.sderiv'
   wavefieldscriptinterval = 0.01   ! at most 0.01 s between two evaluations; 0, the default: every step
   /

.. _script_every:

What some scripts compute depends on the time between two calls, such as a mean over the last ten
values. These say themselves when they are called, by ``every`` in the head of the output:

.. code-block:: text

   # mean.sderiv: the mean of the vertical velocity over the last second
   import signal
   out state def mean(v3) every 0.1 = sum(signal.window(v3, 0, 10)) / 10

SeisSol calls the program at 0, 0.1, 0.2 and so on, and at no other time, whenever outputs, energies
or checkpoints are due. ``t`` is that time, and ``dt`` is 0 in the first call and 0.1 in all others.
Until the next call, the outputs keep the values of the last one, also an output that reads no state,
which SeisSol keeps in one then.

- The interval is one of the whole program. Every output gives the same one, or ``every 0.1``, on a
  line of its own, gives it for all of them. It may be computed, but not from values of the point:
  ``def h = 1 / 50`` and ``every h``, say.
- All cells are at the same time in a call, as they are for an output: a time step of every cell ends
  there. That costs little if the interval is much longer than the time steps. On a mesh for an
  earthquake where most cells step by 0.6 to 10 ms, calls every 0.1 s take 1 % more updates of cells,
  every 0.01 s 14 % more, and every 0.001 s 68 % more. A simulation epoch ends there, too, so the
  log reports the progress at every call (see :ref:`run-summary`).
- ``wavefieldscriptinterval`` is for scripts that do not say when they are called. Along with one that
  does, it is an error.
- Only the scripts of the wavefield and of the free surface output may have an interval. The run
  evaluates all others, such as those of a material or a boundary, wherever it needs their values.
- On a GPU, a script with an interval needs a build with the runtime compiler of the GPU.

A program may check what it computes (see :ref:`checks <script_checks>`). With ``check pgv < 50, "a
plausible velocity"`` in the script above, the first point that is faster ends the run, here one of
a run whose time steps were too large (``CFL = 2``):

.. code-block:: text

   expr: a plausible velocity -- point 297 of the call does not meet the check of the program (from
   .../pgv.sderiv:4:11) (t = 0.0376847491, x = 1106.88321, y = -289.053678, z = -8522.70682, cell = 141970)

A time integral can be taken either way. A state sums a value per time step, ``s + v1 * dt``: of
first order in time, but of any expression, such as the energy ``(v1*v1 + v2*v2 + v3*v3) * dt``.
``int_q`` is the time integral of a quantity that the solver adds up (see ``IntegrationMask``): as
accurate as the scheme, also on a GPU, and with its derivatives in space (``dx_int_v1``).

The same in Lua; a returned table names the outputs, and ``M.state`` declares the state:

.. code-block:: lua

   local M = {}
   M.state = { pgv = 0.0 }
   function M.evaluate(fields, v1, v2, v3, pgv)
     return { pgv = math.max(pgv, math.sqrt(v1*v1 + v2*v2 + v3*v3)) }
   end
   return M

.. code-block:: Fortran

   &Output
   wavefieldscript = 'sderiv:pgv.sderiv'
   /

The state lives with the cells, a value of 8 bytes per state, output point and fused simulation, and
is written to the checkpoints, so that a restarted run continues it. ``sderiv check`` gives the
number of states; an array has one per element. The checkpoint keeps with the state what
its values mean: the fingerprint of what the states depend on (their updates and what these read, by
name; not an output that no state reads, and not a comment), the output points
(``wavefieldvtkorder``, ``refinement``, ``wavefieldprojection`` and the number of fused
simulations), and when the program is called (after every time step, with
``wavefieldscriptinterval``, or ``every`` so many seconds; on a GPU of a build without the runtime
compiler of the GPU, at every write). A restart continues the state only if all three are
those of the run; otherwise the state starts over from its initial values, with a warning that names
both. ``acceptderivedstate = 1`` in ``&Output`` continues a state written by another program or at
another cadence all the same, but not one of other points. The dataset ``derivedstate`` of the
checkpoint has them as the attributes ``sderivStateFingerprint``, ``sderivStatePoints`` and
``sderivStateCadence``, and the normal form of the definitions of the states as
``sderivDefinitions``.

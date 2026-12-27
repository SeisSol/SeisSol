..
  SPDX-FileCopyrightText: 2022 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Breaking changes in backward compatibility
==========================================

To keep up-to-date with changes in compute-centers and geoscientists' needs, breaking changes sometimes needed to be introduced in SeisSol.

This page lists the changes from version 0.9.0 on after which a build, a parameter file, a mesh, a
checkpoint or a script needs an adjustment, and those after which a simulation gives other results.
The latest version comes first.

Version 2.0.0
-------------

These are the changes from version 1.3.2 (June 2025) to version 2.0.0.

Moving from 1.3 to 2.0
~~~~~~~~~~~~~~~~~~~~~~

Most simulations need only a few of the adjustments below. Look at these first:

* **Checkpoints:** version 2.0 cannot continue from a checkpoint of version 1.3. Finish a simulation
  that restarts from checkpoints with the version it began with (`Checkpoints of version 1.3`_).
* **Building:** set ``HOST_ARCH`` if you build SeisSol on another kind of processor than you compute on
  (`The target architecture`_), and check the versions of what SeisSol depends on (`The requirements`_).
* **Parameter file:** a file with ``WaveFieldOutput = 1`` writes the volume output even if it says
  ``Format = 10`` (`The switch of the volume output`_). Without a file of off-fault receivers, SeisSol needs
  ``ReceiverOutput = 0`` (`Receivers that SeisSol cannot place`_). To have the on-fault receivers during
  the run and not only at its end, set ``OutputInterval`` in the ``Pickpoint`` section
  (`When the on-fault receivers are written`_).
* **Mesh:** SeisSol stops at unknown face tags (`The face tags of a mesh`_), and reads no netCDF meshes any
  more (`Meshes in the netCDF format`_).
* **Memory:** each rank holds the ASAGI files as a whole, unless told otherwise
  (`The memory of ASAGI files`_).
* **Scripts:** the executables, some output files and some quantities of the energy output have new names,
  and the energy output has one column more (`The names of the executables`_, `The names of the output files`_,
  `The names of the energies`_, `The columns of the tables`_).
* **Results:** the seismic moment is computed in another way (`The seismic moment and the potency`_). The
  simulation itself changes with plasticity, with nucleations, with thermal pressurization, in anisotropic
  and in poroelastic media, and with the Rusanov flux; see :ref:`results_2_0`.
* **Outputs:** the refined volume output, the plastic strain and some points of the fault output show other
  values for the same simulation (`Refined volume outputs`_, `The amount of the plastic strain`_,
  `The points of the fault output`_).

Building and running
~~~~~~~~~~~~~~~~~~~~

The names of the executables
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The executables are named after what they compute,
``seissol-<equations>[-m<mechanisms>]-o<order>-<f32|f64>[-s<fused simulations>]``, and the proxy is
called ``proxyseissol-...``. Scripts that start SeisSol by name have to follow:

+------------------------------------------------+--------------------------------------------+
| old                                            | new                                        |
+================================================+============================================+
| ``SeisSol_Release_dhsw_6_elastic``             | ``seissol-elastic-o6-f64``                 |
+------------------------------------------------+--------------------------------------------+
| ``SeisSol_Release_sgfx90a_hip_6_elastic``      | ``seissol-elastic-o6-f32``                 |
+------------------------------------------------+--------------------------------------------+
| ``SeisSol_Release_dskx_4_viscoelastic2``       | ``seissol-viscoelastic-m3-o4-f64``         |
+------------------------------------------------+--------------------------------------------+
| ``SeisSol_proxy_Release_dhsw_6_elastic``       | ``proxyseissol-elastic-o6-f64``            |
+------------------------------------------------+--------------------------------------------+

The build type and the architecture are no part of the names any more. ``CUSTOM_BINARY_SUFFIX``
appends a text to them, e.g. to install builds for CPUs and for GPUs next to each other.
``NEW_BINARY_NAMING=OFF`` keeps the former names.

The requirements
^^^^^^^^^^^^^^^^

* Python 3.9 or later.
* easi 1.7.1 or later is best. SeisSol does not build with easi 1.5.0 to 1.7.0, since these versions
  compute some functions in ``!FunctionMap`` incorrectly (see :ref:`refused_easi`).
* For GPUs: CUDA 11.8 (12.4 with TensorForge), ROCm 6.0 and GemmForge 0.0.218, or later. The minimum
  versions were CUDA 11.0, ROCm 5.2 and GemmForge 0.0.207.
* SYCL only for the backends ``oneapi`` and ``acpp``. In version 1.3, every build for a GPU needed it, also
  the ones with CUDA or HIP
  (`#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_). The option ``SYCL_CC`` is gone.

The target architecture
^^^^^^^^^^^^^^^^^^^^^^^
(`#1471 <https://github.com/SeisSol/SeisSol/pull/1471>`_)

``HOST_ARCH`` is ``auto`` by default: the build is made for the processor of the machine that runs CMake.
It used to be ``hsw``. Give the architecture if SeisSol runs on another processor, e.g. if you build on a
login node; the executable may stop with an illegal instruction there (``SIGILL``) or be slower than it
could be. ``DEVICE_ARCH`` is found in the same way, if ``DEVICE_BACKEND`` is set.

The backends and code generators for GPUs
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* The code generator for the GPU is chosen with ``DEVICE_CODEGEN``: ``gemmforge-chainforge``,
  ``tensorforge``, ``tinytc``, or ``auto`` for one that is installed. ``GEMM_TOOLS_LIST`` is the list for
  the CPU.
* ``DEVICE_BACKEND=hipsycl`` is called ``acpp`` now; the former name still works. This backend needs
  TensorForge as the code generator. AMD GPUs need ``hip`` instead.
* Intel GPUs are given by their version in ``DEVICE_ARCH``, e.g. ``12_60_7`` for the Data Center GPU Max.
  ``bdw``, ``skl`` and ``pvc`` still work.

The viscoelastic equations
^^^^^^^^^^^^^^^^^^^^^^^^^^

``EQUATIONS=viscoelastic2`` is now called ``viscoelastic``; the former name still works. The deprecated
equations that had the name ``viscoelastic`` before, with the memory variables among the quantities,
are gone.

The memory of ASAGI files
^^^^^^^^^^^^^^^^^^^^^^^^^
(`#1524 <https://github.com/SeisSol/SeisSol/pull/1524>`_)

Every rank holds each ASAGI file as a whole: ``SEISSOL_ASAGI_MPI_MODE`` and ``SEISSOL_ASAGI_NUMA_MODE`` are
``OFF`` by default. They used to be ``WINDOWS`` and ``ON``, which spreads the files over the ranks. If the
memory does not suffice for your files, set these two values again (see :doc:`asagi`).

The environment variables
^^^^^^^^^^^^^^^^^^^^^^^^^

``FLOATING_POINT_EXCEPTION`` is now called ``SEISSOL_FLOATING_POINT_EXCEPTION``.
``SEISSOL_SERIAL_NODE_DEVICE_INIT``, ``SEISSOL_MINI_NUM_ELEMENTS`` and ``SEISSOL_MINI_NUM_REPEATS`` have no
effect any more.

The folders and tools of the repository
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* ``Documentation`` is now called ``docs``, and ``generated_code`` is called ``codegen``. The memory layouts
  are in ``codegen/config/cpu`` and ``codegen/config/gpu`` instead of ``auto_tuning/config``; change the path
  if you set ``MEMORY_LAYOUT``.
* The tools for Gambit, ICEM and netCDF meshes in ``preprocessing`` are gone, among them ``gmsh2gambit`` and
  ``cube_c``, and so is ``auto_tune.py``.
* ``preprocessing/science/read_ini_fault_parameter.py`` is now called
  ``evaluate_ini_model_parameters_easi.py``.

Parameter file and mesh
~~~~~~~~~~~~~~~~~~~~~~~

The switch of the volume output
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(`#1279 <https://github.com/SeisSol/SeisSol/pull/1279>`_)

``WaveFieldOutput`` in the ``Output`` section switches the volume output on or off, whatever ``Format`` says.
In version 1.3, ``Format = 10``, or a file without ``Format``, switched it off even with
``WaveFieldOutput = 1``. Without ``WaveFieldOutput``, ``Format`` decides as before (6: on, 10: off), and
without either of them, the volume output is off, as before.

The region and the groups of the volume output
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A zero in ``OutputRegionBounds`` is a bound like any other number; only six zeros mean that there are no bounds.
A single zero used to switch all of them off. ``OutputGroups`` works; it used to end the run with ``bad
conversion``.

Receivers that SeisSol cannot place
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(`#1206 <https://github.com/SeisSol/SeisSol/pull/1206>`_,
`#1439 <https://github.com/SeisSol/SeisSol/pull/1439>`_)

SeisSol stops if an off-fault receiver lies in no cell of the mesh, or if an on-fault receiver belongs to no
face of the fault. Version 1.3 left such receivers out; for the off-fault ones, it did not say so. Move them,
or take them out of the file.

SeisSol also stops if the off-fault receivers are on, but the file with their coordinates is not given
(``RFileName`` in the ``Output`` section). They are on by default: without such a file, write
``ReceiverOutput = 0`` into this section.

When the on-fault receivers are written
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(`#1407 <https://github.com/SeisSol/SeisSol/pull/1407>`_)

The samples of the on-fault receivers are written at the end of the run, and during it every
``OutputInterval`` seconds of simulated time, if this new parameter of the ``Pickpoint`` section is given.
Without it, a run that does not reach its end loses them (see :ref:`fault_receivers`). They used to be written
whenever there were ``MaxPickStore`` of them, 50 by default; this parameter has no effect any more.

The time steps between the samples of the on-fault receivers
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

With ``printTimeInterval = n`` in the ``Pickpoint`` section, an on-fault receiver takes a sample every
n-th time step of the cell in which it lies. With local time stepping or on several ranks, the steps of all
parts of the fault used to count together, so that the samples came at irregular times, which depended on the
number of ranks. With ``printTimeInterval = 1``, nothing changes.

Thermal pressurization
^^^^^^^^^^^^^^^^^^^^^^

SeisSol stops with an error if ``thermalPress = 1`` is set with a friction law other than the
rate-and-state ones (FL=3, 4, 7 and 103). It used to ignore the parameter, although the log said
``Thermal pressurization: on``; ``thermalPress = 0`` gives the results of before.

It also stops if the hydraulic and the thermal diffusivity are equal, or too close to each other (12 %
in single precision, about ten digits in double precision), at a point of the fault. The pore pressure
there used to be inaccurate, or not a number.

Meshes in the netCDF format
^^^^^^^^^^^^^^^^^^^^^^^^^^^
(`#1396 <https://github.com/SeisSol/SeisSol/pull/1396>`_)

SeisSol does not read meshes in the netCDF format (``meshgenerator = 'netcdf'``) any more. PUMGen converts
them to the PUML format, with ``pumgen -s netcdf`` (see :doc:`meshing-with-pumgen`). PUML meshes can be
periodic as well now (see :ref:`PUML_mesh_format`).

The face tags of a mesh
^^^^^^^^^^^^^^^^^^^^^^^

SeisSol stops if a face has a tag without a meaning, i.e. one from 8 to 64 (see :ref:`PUML_mesh_format`).
Version 1.3 wrote a warning, and went on.

In a mesh with the boundary format ``i32``, the default, a tag of 128 or more on the last face of a cell
used to remove the tags of all four faces of the cell. A fault with such a tag had holes there. The tags are
read correctly now.

Boundary conditions that the equations do not support
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

SeisSol stops at a mesh with a boundary condition that the equations of the build cannot apply:

* the free surface with gravity (face tag 2), the Dirichlet (4) and the analytical boundary condition (7)
  with the viscoelastic equations. Such faces used to absorb the waves.
* the free surface with gravity with the poroelastic equations. The gravity used to have no effect.
* the free surface with gravity on a cell with a shear modulus, since this condition holds for a fluid only.
  Such a mesh used to run, with the condition of a fluid on the solid. Give these faces, for example the land
  beside an ocean, the free surface without gravity (face tag 1).

Output
~~~~~~

The names of the output files
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Every mesh output is named after the part of the mesh it covers, in the XDMF and in the VTKHDF format
alike. Four names change with that:

+----------------------------------------------+------------------------------------+
| old                                          | new                                |
+==============================================+====================================+
| ``<prefix>.xdmf``                            | ``<prefix>-volume.xdmf``           |
+----------------------------------------------+------------------------------------+
| ``<prefix>-wavefield-<step>.vtkhdf``         | ``<prefix>-volume-<step>.vtkhdf``  |
+----------------------------------------------+------------------------------------+
| ``<prefix>-free-surface-<step>.vtkhdf``      | ``<prefix>-surface-<step>.vtkhdf`` |
+----------------------------------------------+------------------------------------+
| ``<prefix>-fault-elementwise-<step>.vtkhdf`` | ``<prefix>-fault-<step>.vtkhdf``   |
+----------------------------------------------+------------------------------------+

The data next to the first of them follow, e.g. ``<prefix>-volume_cell.h5`` in place of
``<prefix>_cell.h5``.

The text files of the receivers have no rank in their names any more
(`#1353 <https://github.com/SeisSol/SeisSol/pull/1353>`_):
``<prefix>-receiver-00001.dat`` and ``<prefix>-faultreceiver-00001.dat`` in place of
``<prefix>-receiver-00001-00000.dat`` and ``<prefix>-faultreceiver-00001-00000.dat``.

The header of the on-fault receiver files
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(`#1355 <https://github.com/SeisSol/SeisSol/pull/1355>`_,
`#1364 <https://github.com/SeisSol/SeisSol/pull/1364>`_)

The initial stress in the header is given as ``P_01``, ``T_s1`` and ``T_d1``, with the number of the fused
simulation, instead of ``P_0``, ``T_s`` and ``T_d``. A line ``# Receiver number <number>`` comes before the
coordinates, so that a script that counts the lines of the header finds one more. The title has another
wording. The columns of the data are the same.

Refined volume outputs
^^^^^^^^^^^^^^^^^^^^^^
(`#1180 <https://github.com/SeisSol/SeisSol/pull/1180>`_)

The values of a refined volume output (``refinement`` from 1 to 3) belong to the subcells they are written for. With
``refinement = 1``, three of the four subcells of a cell used to have the value of one of the others; with 2 and 3,
the subcells inside a cell had values from points that are the center of none of them.

The points of the fault output
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

An on-fault receiver, and a cell of the elementwise fault output, shows the values at the quadrature point of
the fault face that is nearest to it. That is the nearest one in space now. The distance used to be measured
in the reference triangle, where it depends on the numbering of the vertices, and at some places another
quadrature point came out nearest. The values there change with the point, by up to 1.5 percent in our
tests.

Without a friction law (``FL = 0``), the fault output shows the tractions that the closed fault holds, and no slip
rates. It used to show no shear traction, and the slip rates that would have released it.

The names of the energies
^^^^^^^^^^^^^^^^^^^^^^^^^

Three quantities of the energy output (``<prefix>-energy.csv``) were named after a sum of which they
are only one part. They carry the name of what they contain now (see :ref:`energy_output`); the
values are unchanged.

+--------------------------+------------------------------------+
| old                      | new                                |
+==========================+====================================+
| ``elastic_energy``       | ``elastic_strain_energy``          |
+--------------------------+------------------------------------+
| ``acoustic_energy``      | ``acoustic_potential_energy``      |
+--------------------------+------------------------------------+
| ``gravitational_energy`` | ``gravitational_potential_energy`` |
+--------------------------+------------------------------------+

The log follows: ``Elastic mechanical energy``, ``Acoustic mechanical energy`` and ``Gravitational
potential energy``, with ``kinetic`` for the share that was printed as ``kinematic``.

``plastic_moment`` appears once for each time at which the energies of the volume are computed. A
second line with the same number used to stand among the energies of the fault.

The columns of the tables
^^^^^^^^^^^^^^^^^^^^^^^^^
(`#1261 <https://github.com/SeisSol/SeisSol/pull/1261>`_,
`#1304 <https://github.com/SeisSol/SeisSol/pull/1304>`_,
`#1394 <https://github.com/SeisSol/SeisSol/pull/1394>`_)

A script that finds the columns of these tables by their position has to follow:

* ``<prefix>-energy.csv`` has the columns ``time``, ``variable``, ``simulation_index`` and ``measurement``.
  The third one is new: it gives the number of the fused simulation, and is 0 in all other builds.
* ``<prefix>-threadPinning.csv`` has a column ``device`` after ``hostname``.
* ``<prefix>-flops.csv`` has ``rank_<i>_hw_accumulated`` and ``rank_<i>_hw_epoch`` instead of
  ``rank_<i>_accumulated`` and ``rank_<i>_current``. The columns of one quantity follow each other for all
  ranks now. ``rank_<i>_nz_accumulated`` and ``rank_<i>_nz_epoch`` are new: they leave out the operations on
  zeros.

The seismic moment and the potency
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(`#905 <https://github.com/SeisSol/SeisSol/pull/905>`_,
`#1632 <https://github.com/SeisSol/SeisSol/pull/1632>`_)

The seismic moment and the potency of the energy output integrate the slip rate that the friction law
gives. They used to integrate the jump of the velocity across the fault;
``FaultEnergiesFromAcrossFaultVelocities = 1`` in the ``Output`` section goes back to that. The integral over
a face weighs its points by their quadrature rule now, where it used to take the plain average of them. The
moment and the magnitude change slightly, although the simulation itself does not.

The frictional work on a bimaterial fault
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``total_frictional_work`` and ``static_frictional_work`` of the energy output change on a fault between two
materials. Their computation used to combine the traction of each side with the impedance of the other one.
On a fault within one material, they stay, and so does the simulation itself.

Checkpoints
~~~~~~~~~~~

Checkpoints of version 1.3
^^^^^^^^^^^^^^^^^^^^^^^^^^

SeisSol 2.0 stops if it is given a checkpoint of version 1.3, since the displacement of the free surface is
missing in it. Continue the simulation with version 1.3, or start it anew.

Checkpoints of development versions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Checkpoints written between versions 1.3.2 and 2.0.0 restore two quantities incorrectly:

* The displacement of the free surface. It was stored under cell numbers that are local to a rank, so that
  after a restart, some faces had the displacement of another one; with another partitioning, most of them.
* The plastic strain (`#1658 <https://github.com/SeisSol/SeisSol/pull/1658>`_). The record ``pstrain`` held
  the parameters of the plasticity instead, so that the plastic strain and :math:`\eta` began at zero again
  after a restart.

.. _results_2_0:

Results
~~~~~~~

Plasticity
^^^^^^^^^^
(`#1468 <https://github.com/SeisSol/SeisSol/pull/1468>`_,
`#1469 <https://github.com/SeisSol/SeisSol/pull/1469>`_)

The parameters of the plasticity and the initial stress are read at the nodes of each cell at which the
plasticity is computed. Version 1.3 read them once per cell; ``PlasticityPointwise = 0`` in the
``Equations`` section goes back to that. The plastic strain is kept at the nodes as well.

The amount of the plastic strain
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(`#1692 <https://github.com/SeisSol/SeisSol/pull/1692>`_)

* The plastic strain grows by the stress that the relaxation releases, over :math:`2 \mu`. It used to grow by more: by
  half a percent for a time step of a hundredth of the relaxation time :math:`T_v`, by 6 percent for an eighth, and
  eightfold for 8 times :math:`T_v`. With :math:`T_v = 0`, it was not a number.
* The accumulated plastic strain :math:`\eta`, and with it the plastic moment, counts each shear component twice, as
  its definition does (Wollherr et al., 2018). In pure shear, both used to be smaller by the factor
  :math:`1 / \sqrt{2}`.

The stresses and the wave field stay as they were.

The time of a nucleation
^^^^^^^^^^^^^^^^^^^^^^^^
(`#1302 <https://github.com/SeisSol/SeisSol/pull/1302>`_)

The stress of a nucleation, and the strength that falls with ``forced_rupture_time``, are evaluated at each
point in time within a time step. They used to be evaluated for an earlier time, so that a nucleation came late
by up to one time step.

Rate-and-state friction
^^^^^^^^^^^^^^^^^^^^^^^

* With thermal pressurization and an initial pore pressure (``tp_iniPressure``), the fault starts under the
  effective normal stress, and thus at the initial slip rate (``RS_iniSlipRate1`` and ``RS_iniSlipRate2``).
  The initial state used to be computed under the total normal stress, so that the fault could start at a much
  higher slip rate. This changes TPV105, for example.
* With FL=103, the low-velocity friction coefficient :math:`f_0 - (b - a) \ln (V / V_0)` ends at zero, where it
  used to become negative (`#1504 <https://github.com/SeisSol/SeisSol/pull/1504>`_). It only comes this far if
  :math:`b - a` is large: more than about 0.03 for :math:`f_0 = 0.6` and :math:`V_0 = 10^{-6}` m/s.

The pore pressure on a fault in a porous medium
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In a poroelastic medium, the friction acts on the effective normal stress, to which the pore pressure
on the fault belongs: that of the initial state and of the nucleations (``p`` and ``nuc_p`` in the
fault file) and that of the waves. The slip rates and the shear tractions of the fault output
(``SRs``, ``SRd``, ``T_s``, ``T_d``, ``Ts0`` and ``Td0``) used to leave it out, so that they did not
agree with the slip and the peak slip rate next to them. The normal stress and the normal velocity
(``P_n``, ``Pn0`` and ``u_n``) used the impedances of an elastic medium, and take those of the porous
medium now.

The initial state variable of the rate-and-state laws and the initial strength of the Prakash-Clifton
regularization (FL=6) used to leave the pore pressure out as well, so that the rupture changes with
these laws where the initial state or a nucleation in effect at the start has one. In all other
media, the results stay (see :ref:`faults-in-porous-media`).

Other changes in poroelastic media
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* The shear impedance of a fault follows from the density with which the porous medium propagates shear
  waves, :math:`\rho_1 = \bar\rho - \rho_f^2 / m`, instead of the density of the solid grains. For the
  material of our test cases, it becomes 5 to 15 percent smaller. The results of dynamic rupture change
  accordingly.
* The predictor of the poroelastic equations uses other polynomials in time than that of the other equations.
  The fluxes between cells with different time steps, and the stresses of the fault output, did not take this
  into account (`#1374 <https://github.com/SeisSol/SeisSol/pull/1374>`_).
* With local time stepping, the fluxes from a cell with a larger time step were wrong in its last step before
  an output or the end of the run, if that step was cut off.

The Godunov flux in anisotropic media
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In the Godunov flux of an anisotropic medium, the coefficient :math:`c_{46}` stood where
:math:`c_{56}` belongs. The flux damped the waves at a face not quite as it should then, and the
results of anisotropic media change. That holds for a medium whose axis of symmetry is a coordinate
axis as well, since the two coefficients count in the coordinates of each face: in a transversely
isotropic medium with a vertical axis and 10 to 20 percent of anisotropy, the Godunov states at
faces of random directions were off by 1.6 percent (median) and by up to 4.3 percent.

The Rusanov flux between two materials
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

At the faces between two materials, the Rusanov flux (``numflux`` or ``numfluxnearfault``) damps the
jumps of what is continuous there in the exact solution: the traction, the velocity and the strain in
the plane of the face (in a fluid: the pressure, the normal velocity and the momentum along the
face). It used to damp the jumps of all quantities as within one material, also of the stresses in
the plane of the face, which differ between the materials. That disturbed the stresses in the cells
at such faces, and waves could grow without bound: in a periodic bar whose wave speeds differ by a
factor of two, the energy grew by 16 percent every 3750 time steps (order 4, CFL 0.5). Between two
different poroelastic materials, the Rusanov flux is now the Godunov flux. An initial condition with
the same stress in solids of different stiffness, whose strains differ then, does not stay as it is
with the Rusanov flux any more; with the Godunov flux, it does.

Within one material, the results stay, except in viscoelastic media. There, the memory variables now
follow what the damping does to the stresses; without that, they drifted away from the strain, and the
energy that the strain stores could rise for a while. The velocities and the stresses change slightly:
in our tests, the error of a plane wave by at most four percent of itself, and the energies of a run
that started from noise by at most 0.3 percent (order 6, :math:`Q_s = 10`). For the Godunov flux,
which is the default, all results stay.

The Rusanov flux at absorbing faces and between a solid and a fluid
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(`#1293 <https://github.com/SeisSol/SeisSol/pull/1293>`_)

Absorbing faces, and the faces between an elastic and an acoustic medium, always take the Godunov flux, also
if ``numflux`` or ``numfluxnearfault`` is ``'rusanov'``. Free surfaces already did.

The numerical flux next to the fault on several ranks
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``numfluxnearfault`` holds for both sides of a face where one of the two cells has a dynamic rupture
face, on any number of ranks. Where only the cell on another rank touched the fault, a rank used to
take ``numflux`` for its side of the face, and the other rank ``numfluxnearfault``. Runs with dynamic
rupture on several ranks whose two fluxes differ change at those faces.

Horizontal faults
^^^^^^^^^^^^^^^^^

A horizontal fault has a strike and a dip now: with a normal that points upwards, they are the directions of x
and y. Both were undefined, so that everything in the coordinates of the fault was not a number, e.g. the slip
rates of the fault output, and initial stresses given as tractions (``T_n``, ``T_s``, ``T_d``).

Receivers and point sources on the faces between cells
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

An off-fault receiver or a point source on a face, an edge or a vertex always belongs to the same one of the
cells that share it. Which one it was used to depend on the number of ranks and threads, and could differ from
run to run. The recorded stresses can differ considerably between the cells, e.g. on the fault or between two
materials.

An on-fault receiver between several faults, or where a fault bends, belongs to the closest face of the fault.
It could end up on one farther away.

The planar wave in viscoelastic media
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``cICType = 'Planarwave'`` sets up an S and a P wave in a viscoelastic medium, as in an elastic one. In place
of the P wave, it used to set up a relaxation of the memory variables that does not travel.

Versions 0.9 to 1.3
-------------------

Relative Paths
~~~~~~~~~~~~~~
(since 1.2.0, `#1156 <https://github.com/SeisSol/SeisSol/pull/1156>`_, August 2024)

SeisSol now looks for all paths in the parameter file first relatively to the parameter file,
and only then relative to the execution directory. This rule does not apply for the output directory.

Before this change, also all other paths were only viewed relative to the execution directory.

For absolute paths, nothing has changed.

DR Traction Computation
~~~~~~~~~~~~~~~~~~~~~~~
(since 1.1.0, `#895 <https://github.com/SeisSol/SeisSol/pull/895>`_, September 2023)

There was an adjustment in the Rate-and-State friction law computation; thus the results differ slightly between 1.0.1, and 1.1.0 onwards for the CPU computation.

The respective `commit <https://github.com/SeisSol/SeisSol/commit/73b284b7a8a2323170766f3ab594312a31f514c1>`_
updated the CPU implementation; the GPU implementation followed in version 2.0.0, with
`#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_.

FORTRAN Removal
~~~~~~~~~~~~~~~
(since 1.1.0, `#829 <https://github.com/SeisSol/SeisSol/pull/829>`_, April 2023)

All FORTRAN had been removed; and several parameters have been deprecated.
However, all previous configuration files continue working.

C++ dynamic rupture implementation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
(since 1.0.0, `#625 <https://github.com/SeisSol/SeisSol/pull/625>`_, September 2022)

While porting dynamic rupture to C++, we changed a few parameter names to make things more consistent.
The former names work again: ``0d0`` since version 1.2.0
(`#1173 <https://github.com/SeisSol/SeisSol/pull/1173>`_), and all others since version 2.0.0
(`#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_,
`#1427 <https://github.com/SeisSol/SeisSol/pull/1427>`_ and
`#1540 <https://github.com/SeisSol/SeisSol/pull/1540>`_).

The linear slip weakening friction laws FL=2 (nucleation by stress increase) and FL=16 (forced time rupture nucleation) have been merged; the new friction law is FL=16.
Because of this change, FL=16 now requires nucleation stress or tractions to be specified in the fault-specific yaml file.
Since version 2.0.0, FL=2 is accepted again. It computes what FL=16 does, which includes a ``forced_rupture_time`` in the fault-specific yaml file.

Parameter file (`parameters.par`):

+-----------------+----------------------------+
| old             | new                        |
+=================+============================+
| ``0d0``         | ``0.0``                    |
+-----------------+----------------------------+
| ``v_star``      | ``pc_vStar``               |
+-----------------+----------------------------+
| ``L``           | ``pc_prakashLength``       |
+-----------------+----------------------------+
| ``mu_w``        | ``rs_muW``                 |
+-----------------+----------------------------+
| ``alpha_th``    | ``tp_thermalDiffusivity``  |
+-----------------+----------------------------+
| ``rho_c``       | ``tp_heatCapacity``        |
+-----------------+----------------------------+
| ``tp_lambda``   | ``tp_undrainedTPResponse`` |
+-----------------+----------------------------+
| ``initemp``     | ``tp_iniTemp``             |
+-----------------+----------------------------+
| ``inipressure`` | ``tp_iniPressure``         |
+-----------------+----------------------------+

Fault-specific yaml file (`fault.yaml`):

+------------------------------+-----------------------------+
| old                          | new                         |
+==============================+=============================+
| ``RS_sl0``                   | ``rs_sl0``                  |
+------------------------------+-----------------------------+
| ``alpha_hy``                 | ``tp_hydraulicDiffusivity`` |
+------------------------------+-----------------------------+
| ``TP_half_width_shear_zone`` | ``tp_halfWidthShearZone``   |
+------------------------------+-----------------------------+
| ``Ts0``                      | ``T_s``                     |
+------------------------------+-----------------------------+
| ``Td0``                      | ``T_d``                     |
+------------------------------+-----------------------------+
| ``Pn0``                      | ``T_n``                     |
+------------------------------+-----------------------------+
| ``RS_f0``                    | ``rs_f0``                   |
+------------------------------+-----------------------------+
| ``RS_b``                     | ``rs_b``                    |
+------------------------------+-----------------------------+
| ``RS_muw``                   | ``rs_muw``                  |
+------------------------------+-----------------------------+

Energy Output
~~~~~~~~~~~~~
(since 0.9.0, `#531 <https://github.com/SeisSol/SeisSol/pull/531>`_, April 2022)

Since we merged GitHub pull request `#531 <https://github.com/SeisSol/SeisSol/pull/531>`_ (April 2022), the seismic moment time history output,
from which the moment rate can be post-processed, is integrated into the energy output (see :ref:`energy_output`).
Therefore, the parameters `magnitude_output_on`, `energy_rate_output_on` and `energy_rate_printtimeinterval` have been removed from the `DynamicRupture` namelist in the main parameter file.

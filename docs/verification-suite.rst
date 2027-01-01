..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

The verification suite
======================

``tests/verification`` runs SeisSol from end to end on small meshes that it
generates itself (``minimesh.py``), in each configuration of the executable
that ``SEISSOL_VERIFICATION_CONFIGS`` names (see :doc:`build-parameters`), and
holds the runs against exact solutions, against each other and against stored
references. This page describes how to run the suite, with the build and
without it, which runs it holds against each other, how it checks the outputs
of the wave field and of the free surface, and its cases of waves, of materials
and plasticity, and of runs that end early; :doc:`verification-exact-solutions`
describes those of dynamic rupture.

Running the suite
-----------------

The cases are tests of a build with ``TESTING=ON``, named after their
configuration, as ``verification.smoke-box48<elastic-o6-f64>``, with labels by
what they hold: ``ctest -L verification`` runs all of them, ``ctest -L dr``,
``-L exact``, ``-L identity``, ``-L output``, ``-L plasticity`` or ``-L waves`` a
part of them, and ``ctest -LE spectral`` leaves out the cases that take minutes
each. Others run for hundreds of steps, which is only long on a slow machine:
``-LE "convergence|waves|long"`` leaves them out. So does the CI for the CPUs
that it emulates, together with the cases about files, restarts and the numbering
of the cells.

A run on several ranks leaves its threads unbound, and its ranks poll for the
messages. Bound, the runs that CTest starts at the same time would share the
first cores, and take ten times as long. An environment that sets
``OMP_PROC_BIND`` or ``SEISSOL_COMMTHREAD``, as job scripts do, decides itself: it
is best left without them here. The communication thread has cases of its own
(``ctest -L commthread``).

``SEISSOL_MINITEST_TIMEOUT`` (an option of the build) is the time that CTest gives
a case. If a run hangs, set ``SEISSOL_CASE_STACKS_AFTER`` in the environment of
CTest to a number of seconds: a run that takes longer writes the stacks of all
its threads to its log (``seissol.log`` in the working directory of the case),
and goes on. This takes ``gdb``, or another command in
``SEISSOL_CASE_DEBUGGER``, e.g. ``sudo gdb`` where only the system administrator
may look into running processes.

The suite of an installation
----------------------------

An installation holds the suite of each of its executables, in
``share/seissol/verification/<executable>``: the scripts, the cases, the
snapshot references, what the configuration of the build wrote for the suite,
and ``suite.json``, what CTest knows of its tests. ``run_suite.py`` there runs
these tests against the installed executable, without the build and its
sources, in a working directory of its own, in the order that their fixtures
demand, as CTest would; e.g. on a machine with a GPU, which the build does not
need:

.. code-block:: bash

   python3 share/seissol/verification/seissol/run_suite.py \
       --binary bin/seissol --work /tmp/verification \
       --exclude-label 'spectral|snapshot' -j 4

It takes the options of CTest that choose the tests (``-R``, ``-E``, ``-L``,
``-LE``) and ``-j``, and ``--mpiexec`` for the MPI launcher of the machine;
the output of each test goes to ``logs`` in the working directory. The GPU CI
runs the suites of its builds this way, on the device, without the spectral
comparisons, which take minutes of the host and no device, and without the
snapshots, whose references hold the rounding of a CPU build.

Identities
----------

Some runs have to agree with others, up to rounding at most, as they pose the
same problem in another form:

``identity-fault48-off``, ``identity-fault48-nofault``
   A fault tag without a fault file is no fault: its faces are faces as any
   other, bit for bit. With the friction law ``FL=0`` and a fault file
   (``fault-welded.yaml``), the fault is welded, which is the absence of a
   fault as well, up to the rounding of the flux across it.

``identity-*-relabel``
   SeisSol numbers the vertices of a cell by their ids, which decide which
   face of each of its two cells a face is, and with it the variant of every
   kernel that works on the face. Of the 14 pairs of faces that this numbering
   allows on the two sides of a face, a mesh numbered along its lattice holds
   two; its copy ``*-relabel`` numbers the vertices at random, and holds up to
   all 14 (``RELABELLED`` in ``minimesh.py``). A welded fault on it is the
   absence of a fault, and with a fully symmetric quadrature rule on the faces,
   as Dunavant's, a rupture on it is the rupture on the original, up to
   rounding.

``identity-*-mirror``
   The reference point of the fault (``XRef``) on its other side turns its
   normal around, and with it its strike, but not its dip
   (:doc:`left-lateral-right-lateral-normal-reverse`). The jump across the
   fault turns around as well, so that the fault receivers report the same
   along the strike and across the fault, and the opposite along the dip and
   the normal velocity.

``identity-interaction-dirichlet-*``
   A Dirichlet condition whose state outside has the traction the other way round
   leaves none at the face: it is a free surface, here of two media with
   different quantities, whose terms one file states.

``limit-gravity-box6``
   The free surface with gravity of a fluid that attenuates, with quality factors as good
   as infinite (``material-ocean-layer.yaml``), moves as the one of a fluid without
   attenuation: a viscoelastic or a viscoacoustic configuration next to the elastic or
   the acoustic one of its order.

``bitwise-rupture-*-energy-*``
   The energy output sums over the cells and the faces of a rank and then
   over the ranks: on another number of ranks or threads, in another order,
   and yet bit for bit the same, as the sums are exact.

``bitwise-lts-partition-*``, ``bitwise-*-commthread-*``
   A graph partitioner distributes the mesh, by each kind of weights
   (``LtsWeightTypeId``) and by measured costs (``VertexWeightCycles``), and a
   communication thread advances the exchange between the ranks
   (``SEISSOL_COMMTHREAD``): bit for bit the same.

``bitwise-*-hdf5*``
   HDF5 files of the receivers hold what the text files do. ``run_case.py``
   writes the text files from them, with their headers, and these are the ones
   that SeisSol writes.

``bitwise-*-async-*``
   A thread of every rank, or ranks of their own, write the output
   (``SEISSOL_ASYNC_MODE``): the receivers in both formats and the run continued
   from a checkpoint are the same.

``identity-source-slip``, ``identity-source-opening``
   Patches of a fault that slip or open radiate the same from an NRF file as from
   an FSRM file with a point source for each of them (``sources.py``).

``identity-skew48-placed``, ``identity-skew48-mirrored``, ``bitwise-lts-placed``
   A mesh file in other units, elsewhere or mirrored, which ``displacement`` and
   ``scalingmatrixx``, ``y`` and ``z`` of ``&MeshNml`` put where another mesh is:
   the time steps, the clusters and the results are those of that mesh.

``bitwise-*-tags-*``, ``-facemap``, ``-plain``, ``-cells``, ``-identify``
   A mesh is the same in each format of its file, with the attributes that name
   the format and without: the boundary conditions with 8, 16 or 32 bits for a
   face, also translated by a face map (:doc:`fault-tagging`), and the period by
   the vertices that are the same or by the cells.

``bitwise-*-restart``, ``bitwise-interaction-restart-*``
   A run continued from a checkpoint is the run without it, bit for bit, with
   a fault and without one; with rate and state and thermal pressurization, the
   checkpoint carries the state of the diffusion across the shear zone as well.
   So is a run whose cells compute in two configurations, continued on two ranks.
   The on-fault receivers start new files at the checkpoint. Their first sample
   evaluates its wave field, for which the run without a restart has the
   prediction of the step before: these two agree up to the error of the method,
   and all later samples are the same.

``bitwise-skew48-mixed-*``, ``bitwise-*-facemap-mpi4``
   The mixed numerical flux with the parts of another flux is that flux, and a
   face map that gives every regular face a flux, those away from the fault by
   their tags and those near it by the groups of their cells, does what the
   parameter file does (:doc:`numerical-flux`).

``bitwise-rupture-lsw-edges-mpi4``, ``bitwise-rupture-lsw-parallel-mpi4``
   A receiver on the fault belongs to one face, the closest one, on four ranks as
   on one: at the vertices and on the edges of the faces, and with two parallel
   faults, where each receiver lies over or under a face of the other fault.

The differences of the receivers are relative to the largest value of their
column, as a value that passes through zero, as the shear stress of a wave
does, would magnify a difference by rounding beyond any bound. Where a column
holds nothing but rounding, as those of the shear stresses in a fluid, it is
the largest value of the whole vector or tensor (``SCALE vector``).

The outputs of the wave field and of the free surface
-----------------------------------------------------

The cases ``output-box48``, ``output-box48-mpi2``, ``output-box48-restart``,
``output-box48-lts`` and ``output-box48-async-*`` (written off the path of the
computation) write both outputs as values per cell, and those with
``-vtkhdf`` at the end of the name as nodal values of the degree 8
(``WaveFieldVtkOrder``, ``SurfaceVtkOrder``), with everything the material has
for them: the unknowns, their time integrals (``int-*``), the integrated strain
rate (``eps*``), the rotation (``rot*``) and, on the surface, the displacements;
the integrals and the displacements continue from a checkpoint. Volume receivers
record the same quantities at points of these outputs, one inside every cell and
one inside every face of the free surface, eight times in each time step, and
``run_case.py outputs`` holds one against the other. The unknowns and the
rotation are read off directly. The time integrals add up the values at the end
of every time step times its width, and so does the comparison; the
displacements integrate the velocities of the predictor, a polynomial in time
that the eight samples of a time step integrate exactly. All of them agree to
rounding, but for the poroelastic material: its predictor meets the unknowns at
the start of a time step only weakly, and the receivers sample the predictor.
With local time stepping, a cell adds up its own, wider time steps, so the time
integrals agree to the first order in the time step only. A quantity that the
receivers record and no output holds is an error as well.

Waves
-----

A run that starts from a wave with an exact solution (:doc:`initial-condition`)
reports its errors at the end, over the whole volume. The convergence cases, on
periodic meshes, and the following ones hold them to thresholds. For the planar
wave, the pulses and the ocean, ``run_case.py wave`` computes the solution on its
own as well, and holds the receivers against it all along, with the rotation and
the strain rate, and the energy output (``verification.exact.wave-*``):

``wave-planar``
   A planar wave oblique to a periodic mesh.

``wave-travelling``, ``wave-travelling-acoustic``
   Pulses of a P and of an S wave, which enter and leave the mesh through sides
   with the analytical boundary condition (:doc:`boundary-conditions`).

``wave-ocean0``, ``wave-ocean1``, ``wave-ocean2``
   The modes of an ocean over a rigid bottom, with gravity at its surface: the
   gravity wave, whose energy lies in the surface it lifts, and two modes of
   sound.

``wave-scholte``, ``wave-snell``
   The wave along the interface of a solid and a fluid, and the one that meets
   such an interface at an angle, with all that it sends out.

``lts-*``, ``wave-ocean0-lts``
   A planar wave through a box with thin and thick layers of cells, with the
   exact solution at its sides: with each of the parameters that shape the
   clusters of local time stepping (:doc:`local-timestepping`), it is as close to
   the solution as with one cluster (``lts-none``), and the clusters save the
   updates of cells that they should. The gravity wave of the ocean steps in
   clusters as well.

The thresholds, in ``tests/verification/cases/thresholds-waves.json``, are 1.5
times the largest error measured, rounded up to two digits, and wider in single
precision, where rounding sets the error.

Materials and plasticity
------------------------

The convergence cases start a planar wave (:doc:`initial-condition`) on
periodic meshes and hold the solution against the exact one, to the
thresholds of ``tests/verification/cases/thresholds.json``. A viscoelastic
build takes ``material-viscoelastic.yaml``, with strong attenuation
(:math:`Q_p = 40`, :math:`Q_s = 20`) and the band of frequencies of its
mechanisms about those of the waves (``SEISSOL_ANELASTIC_CENTRAL`` and
``SEISSOL_ANELASTIC_RATIO``), and a viscoacoustic one
``material-viscoacoustic.yaml`` (:math:`Q_p = 10`); a poroelastic build takes
``material-poroelastic.yaml``. The exact solution is made of the eigenmodes of
the plane-wave operator of the material, which the planar wave takes as well;
so the unit tests of ``tests/WavePropagation/Physics/PlaneWaveDispersion.t.h`` hold the
frequencies of that operator against the theory of the material: the phase
velocity and the quality factor of the P and the S waves of a viscoelastic
material, and the roots of Biot's dispersion relation for the fast and the slow
P wave and the S wave of a poroelastic one, below and above Biot's frequency.

``plasticity-relaxation`` starts from a uniform stress beyond the yield of a
Drucker-Prager material (``plasticity-overstress.yaml``) on a periodic mesh,
where nothing sends out a wave: the stress relaxes towards the yield, by
:math:`\exp(-\Delta t / T_v)` in each step, as ``run_case.py plastic``
computes in closed form, to rounding; ``plasticity-relaxation-instant``
relaxes within a step. The stress the relaxation releases, over :math:`2\mu`,
is the plastic strain, whose accumulated measure :math:`\eta` the plastic
moment of the energy output integrates; it, the strain energy, and the plastic
strain that the wave field output writes (``ep_*`` and ``eta``) hold to rounding
as well.

``plasticity-wave`` sends the planar wave through Drucker-Prager parameters
without cohesion, friction and initial stress (``plasticity-maxwell.yaml``):
their yield is zero, every deviatoric stress relaxes towards zero, and the
solid is a Maxwell body in shear, whose wave stays linear. SeisSol takes each
step as an elastic step followed by the relaxation, and so does the exact
solution of ``run_case.py plastic``, a single Fourier mode, which holds the
receivers, the kinetic and the strain energy and the plastic moment to the
thresholds of ``tests/verification/cases/thresholds-plasticity.json``. The
split itself leaves the stresses of the Maxwell body by about
:math:`\Delta t / (2 T_v)`, 0.3 per cent in the case, which the comparison
reports.

The stress in balance with the weight
-------------------------------------

The cases ``equilibrium-*`` start a pre-run (:ref:`initial-stress`) from a stress that does not
carry the weight of the rock, and a short run that takes the stress it finds, in which nothing
moves. ``run_case.py equilibrium`` holds this stress against the exact one, in every cell.
``tests/verification/equilibrium.py`` knows the exact one in closed form:

- in three flat layers on rollers, the vertical stress is the weight of all above, and the
  horizontal ones grow with :math:`\nu / (1 - \nu)` of what the vertical one lacked; the same with a
  thin layer that takes small time steps, with pressure in the pores, with cells that SeisSol
  makes beside or below the mesh, in anisotropic rock, and with water;
- on a slope of 20\ :math:`^\circ`, and in rock that moves sideways as it settles, the bottom holds a
  shear stress as well;
- under a mountain with plane flanks, every column carries its own weight;
- a vertical stress of 1 MPa that changes sideways as a cosine, half a wave over the width of the
  model, leaves the field of an Airy function. No polynomial meets it, so the pre-run has to come as
  near to it as the best polynomials of the cells do, up to a factor of 2. That is 1.4 to 1.7
  times their distance: 23 %, 6 %, 1.1 % and 0.014 % of the largest stress with the orders 2, 3, 4
  and 6.

For all of them, the check of the run has to find the forces in balance at the nodes of the mesh,
which it computes in another way. ``identity-equilibrium-rupture*`` compares a rupture in rock that
yields, with the stress of a pre-run, with one whose files give the exact stress; and
``bitwise-equilibrium-*`` the same on one and on four ranks.

Runs that end early
-------------------

``refused-mesh-*`` have a mesh that SeisSol has to refuse, and look for the reason
in the log: a side without a boundary condition, or with one that SeisSol does not
know, a period between sides that have a boundary condition, and boundary
conditions of another length than the one SeisSol takes them for.
``refused-fsg-solid`` has the free surface with gravity on a solid. On
``rupture-abort-*``, the slip of the fault ends, and with it the run, by the
criteria of ``&AbortCriteria`` for the slip rate or for the rate of the seismic
moment, at the time they say; up to then, it writes what it writes without them.

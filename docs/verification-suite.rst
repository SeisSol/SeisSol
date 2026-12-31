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
of the wave field and of the free surface, and its cases of waves, of orders of
convergence, of materials and plasticity, and of runs that end early;
:doc:`verification-exact-solutions` describes those of dynamic rupture.

Running the suite
-----------------

The cases are tests of a build with ``TESTING=ON``, named after their
configuration, as ``verification.smoke-box48<elastic-o6-f64>``, with labels by
what they hold: ``ctest -L verification`` runs all of them, ``ctest -L dr``,
``-L exact``, ``-L identity``, ``-L output``, ``-L plasticity`` or ``-L waves`` a
part of them, and ``ctest -LE spectral`` leaves out the cases that take minutes
each.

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

``identity-rupture-*-energy-*``
   The energy output sums over the cells and the faces of a rank and then
   over the ranks: on another number of ranks or threads, in another order.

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

``identity-material-grid``, ``identity-material-grid-uneven``
   A material that changes linearly in space is the same from a grid, which ASAGI
   reads (``grids.py``), as from a formula; the points of the grid have the same
   or different distances. ``bitwise-material-grid-windows-mpi4`` shares the grid
   among the ranks (``SEISSOL_ASAGI_MPI_MODE``). These cases run in builds with
   ``ASAGI=ON`` only, and those with different distances only if that ASAGI
   supports them.

``identity-skew48-placed``, ``identity-skew48-mirrored``, ``bitwise-lts-placed``
   A mesh file in other units, elsewhere or mirrored, which ``displacement`` and
   ``scalingmatrixx``, ``y`` and ``z`` of ``&MeshNml`` put where another mesh is:
   the time steps, the clusters and the results are those of that mesh.

``bitwise-*-tags-*``, ``-facemap``, ``-plain``, ``-cells``, ``-identify``
   A mesh is the same in each format of its file, with the attributes that name
   the format and without: the boundary conditions with 8, 16 or 32 bits for a
   face, also translated by a face map (:doc:`fault-tagging`), and the period by
   the vertices that are the same or by the cells.

``bitwise-*-restart``
   A run continued from a checkpoint is the run without it, bit for bit, with
   a fault and without one; with rate and state and thermal pressurization, the
   checkpoint carries the state of the diffusion across the shear zone as well.
   The on-fault receivers start new files at the checkpoint. Their first sample
   evaluates its wave field, for which the run without a restart has the
   prediction of the step before: these two agree up to the error of the method,
   and all later samples are the same.

``bitwise-rupture-lsw-edges-mpi4``, ``bitwise-rupture-lsw-parallel-mpi4``
   A receiver on the fault belongs to one face, the closest one, on four ranks as
   on one: at the vertices and on the edges of the faces, and with two parallel
   faults, where each receiver lies over or under a face of the other fault.

``bitwise-skew48-mixed-*``, ``bitwise-*-facemap-mpi4``
   The mixed numerical flux with the parts of another flux is that flux, and a
   face map that gives every regular face a flux, those away from the fault by
   their tags and those near it by the groups of their cells, does what the
   parameter file does (:doc:`numerical-flux`).

The differences of the receivers are relative to the largest value of their
column, as a value that passes through zero, as the shear stress of a wave
does, would magnify a difference by rounding beyond any bound.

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

Orders of convergence
---------------------

A threshold lets an error of a low order pass that is still small on the mesh of its
case. The order at which the errors fall as the cells shrink does not, so that some
waves run on two meshes: as ``*-coarse``, and as ``*-fine`` in cells half as long,
with half the time step. ``verification.order.*`` (``run_case.py order``) holds each
error of the one against that of the other. It has to fall with the order of the
configuration, less 0.75, as a wavelength is only three to eight cells long, or less 1
in order 2. It may not fall much faster either, by more than 1.5 above the order: then
the run on the coarse mesh has gone wrong, for example with waves that grow from step to
step. The runs take double precision, as rounding sets the errors of the high orders in
single precision.

``wave-periodic``, ``wave-periodic-lts``
   A planar wave oblique to a periodic mesh whose vertices are moved out of their
   lattice, so that no cell is like another one: with the same time step for all cells,
   and on layers of thin and of thick cells, in clusters of different time steps. All
   materials run it, the anisotropic one with axes tilted against those of the mesh. The
   errors are those that SeisSol reports at the end of the run, of each quantity by
   itself, as a norm over all of them would hide the one that lags behind.

``fault-modes-*``
   Waves with a fault that slips, in elastic, in attenuating and in porous rock, see
   :doc:`verification-exact-solutions`.

In a porous material, the pore fluid follows the rock within the time
:math:`\rho_f T \kappa / (\phi \nu)` of its density, the tortuosity, the permeability,
the porosity and the viscosity. In the sandstone of ``material-poroelastic.yaml``, these
are 9 microseconds, less than a time step; the error of the velocity of the fluid
relative to the rock then grows with the time step, is the largest of all, and falls more
slowly than the order says. So the porous case takes the permeability of gravel
(``material-poroelastic-permeable.yaml``), where all of its quantities converge with the
order.

From one order to the next one, the errors have to fall on the same mesh, too. Where a
build holds configurations that differ in their order alone, e.g.
``-DCONFIGS="elastic-o3-f64;elastic-o4-f64;elastic-o5-f64"``, ``verification.orders.*``
(``run_case.py orders``) holds the errors of their fine runs against each other: from
each order to the next one, all of them have to fall by a factor of four at least; most
fall by about ten. For the materials that a build holds in one order only,
``verification.orders.thresholds`` does so with the tables of the thresholds, as the
errors of every build stay below these.

Materials and plasticity
------------------------

The convergence cases start a planar wave (:doc:`initial-condition`) on
periodic meshes and hold the solution against the exact one, to the
thresholds of ``tests/verification/cases/thresholds.json``. A viscoelastic
build takes ``material-viscoelastic.yaml``, with strong attenuation
(:math:`Q_p = 40`, :math:`Q_s = 20`) and the band of frequencies of its
mechanisms about those of the waves (``SEISSOL_ANELASTIC_CENTRAL`` and
``SEISSOL_ANELASTIC_RATIO``), a viscoacoustic one ``material-viscoacoustic.yaml``,
water with :math:`Q_p = 40`; a poroelastic build takes ``material-poroelastic.yaml``.
The exact solution is made of the eigenmodes of
the plane-wave operator of the material, which the planar wave takes as well;
so the unit tests of ``tests/Model/PlaneWaveDispersion.t.h`` hold the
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

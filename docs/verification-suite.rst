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
of the wave field and of the free surface, and its cases of waves, of several
configurations, of materials and plasticity, and of runs that end early;
:doc:`verification-exact-solutions` describes those of dynamic rupture.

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

``identity-skew48-placed``, ``identity-skew48-mirrored``, ``bitwise-lts-placed``, ``bitwise-mat48-bent-mirrored``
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
   So is a run whose cells compute in two configurations, continued on two ranks,
   also with a fault between the two, and one with a fault that computes partly in
   a companion of its configuration.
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

The outputs of the wave field, of the free surface and of the fault
-------------------------------------------------------------------

The cases ``output-box48``, ``output-box48-mpi2``, ``output-box48-restart``,
``output-box48-lts`` and ``output-box48-async-*`` (written off the path of the
computation) write each of the two outputs twice, as values per cell of the
legacy output and as nodal values of the degree 8 (``OutputVolume1``,
``OutputSurface1``), with everything the material has for them: the unknowns,
their time integrals (``int-*``), the integrated strain rate (``eps*``), the
rotation (``rot*``) and, on the surface, the displacements; the integrals and
the displacements continue from a checkpoint. Volume receivers record the same
quantities at points of these outputs, one inside every cell and one inside
every face of the free surface, eight times in each time step, and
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

``output-mat48-bent`` does the same on curved cells between curved free surfaces, for the
nodal values: the receivers are at the points that the map of a cell gives the nodes. So
the case holds the search for the cell of a receiver, the place of the points of the
outputs and the values there against each other. ``patchwork-outputs-*`` do it in runs in
several configurations (see :ref:`patchworks`): a cell writes what its material has, and
NaN for the quantities of the others.

``output-matfault48``, ``output-matfault48-restart`` and ``output-matfault48-bent-mpi3`` hold the
output of the whole fault (``Elementwise``), as nodal values of the degree 8, against on-fault
receivers at all nodes inside the faces of the fault while it ruptures (``run_case.py
fault-outputs``); the last one on a curved fault, for whose receivers three ranks look for the
face. What the friction law keeps agrees to rounding. As to what takes the wave field, as the
tractions do, the output evaluates the unknowns at the end of a time step, and a receiver the
prediction of the step that ends there: these agree up to the error of the method, and to rounding
at the start of the run and at the checkpoint that it went on from, where the receivers evaluate
the unknowns too (but for poroelastic cells, whose predictor meets them only weakly, and for damaged
ones, up to the error of the expansion in time that their stress has over a step).
``patchwork-fault-outputs-*`` do it for a fault between several configurations.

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

Several configurations in one run
---------------------------------

A build that holds several configurations whose cells can be face neighbors, as
those of the set ``ci-interaction`` (see :ref:`several_configurations`), runs the
cases ``interaction-*``: the two halves of a mesh are in different
configurations, so that the material, the order and the precision change across
the plane between them.

``matched-gts-*`` and ``matched-lts-*`` hold the receivers of such a run against an
exact solution (``run_case.py two-waves``). The two halves have the same velocity of
the P waves and the same impedance, so that a P wave crosses the plane as if it
was none. The initial state splits into two such waves, one in either direction,
which are cubic polynomials in space and time: every configuration of the order
4 or above holds them and advances them without an error (a pair with a lower order
has no such case). What is left is the rounding, for which the cases allow :math:`10^{-10}`, or :math:`10^{-5}` with one
of the halves in single precision. The cells of the near half are thin, which
puts the two halves into different clusters under the local time stepping of
``matched-lts-*``. These cases synchronize halfway as well, which cuts off the
last step of the slower clusters there; what a cell takes from a neighbor in such
a step shows at the receivers only in the steps after it. The ends of the mesh are
open, and the solution does not hold there; but a step carries what happens at an
end across one cell only, which keeps it away from the receivers for the six steps
of the cases.

The pairs that meet are those of ``SEISSOL_INTERACTION_PAIRS``, a list of
``<near>:<far>:<media>``, each in the suite of its near configuration; ``media`` names
the two materials (``material-interaction-<media>.yaml``). The list holds the pairs of
the sets ``ci-interaction`` and ``ci-companions``, in either of which each medium meets
every other one, and in the latter a solid a fluid with fused simulations as well;
another list, for other configurations, is an option of cmake. A pair with a damaged half
starts ``interaction-*`` from a state of its own, in which every quantity varies
(``inicondition-interaction.yaml``): a damaged solid has no planar wave.

``damage-rest-beside-*`` is a pre-stressed damaged solid at rest beside each of the other
media, on a periodic box: the damaged half transports its total stress, the other one a
perturbation, and a face between them has to take the background stress off (see
:doc:`interface-flux`). The moduli of the solid vary inside its cells, in ``-graded`` its
background stress does too, along the plane between the halves, and in ``-bent`` that
plane is curved. The velocities stay below :math:`10^{-12}` m/s.

Between two solids, the plane is a fault in further cases
(:ref:`fault_between_configurations`):

``interaction-fault-*``
   A fault without a friction law is none, so the receivers are those of the run without
   it, up to rounding (``identity-interaction-fault-*``).

``matched-fault-gts-*`` and ``matched-fault-lts-*``
   The waves of ``matched-*`` through such a fault, and shear waves of both polarizations
   with them.

``fault1d-lsw-between-*``
   A rupture against its exact solution, with the radiation damping of the medium of
   either side (:doc:`verification-exact-solutions`).

``rupture-lsw-between-*``
   A rupture on four ranks has the bits of the one on one; with the plus and the minus
   side exchanged, it is the same up to rounding.

``damage-rest-fault-*``
   The media of ``damage-rest-beside-*``, with such a fault between them.

``damage-fault-beside-*``
   A rupture between a damaged solid and another one, whose background stress comes from the
   fault file (``-file``), or from the initial strain of the damaged solid, which the fault
   then takes for its initial stress, with the boundaries that hold the background
   (``-held``) and without (``-total``): the three are the same up to rounding, along a plane
   fault and along a curved one (``-bent``).

``reject-fault-*``
   A run with a fault that no friction law holds for ends with a message.

Companions
----------

Where the build has the companions of its configurations (``MATERIAL_NODAL``,
``CURVILINEAR``), as that of the set ``ci-companions`` in the CI (the preset of this name in
``scripts/compile/compile-variants.yaml``), every pair runs in them as well, although its
material is constant in
every cell and its cells are straight (:doc:`interface-flux`). A companion then computes
what its configuration does:

``interaction-<near>-<variant>-<far>`` and ``interaction-<near>-<variant>-<far>-<variant>``
   One half or both of them in the companion ``nodal`` or ``curved``. The receivers are
   those of the pair of the configurations, up to rounding
   (``identity-interaction-*``).

``matched-gts-<variant>-*`` and ``matched-lts-<variant>-*``
   The waves of the previous section between the two companions, against their exact
   solution.

``interaction-gradient-*``
   An isotropic solid that stiffens along the plane between the halves, so that its
   material varies in the cells and along the faces. The same solid is a stiffness tensor
   to an anisotropic configuration: with one half or both of them anisotropic, the runs
   are the one without (``identity-interaction-gradient-*``). On four ranks, the run
   has the bits of the one on one.

``rupture-gradient-*``
   A rupture along the plane between the halves of that solid, whose points each take the
   impedances of both sides there: with one half anisotropic, it is the rupture in the
   isotropic solid, and with the halves in two orders, four ranks compute the bits of one.

``sheared-gradient``
   Two walls shear a solid at a constant rate. Inside its cells, its moduli change by up to
   28 % and its quality factors by up to a factor of two, and in a porous one the permeability
   by a factor of up to four. In every plane along the motion, the stress is the one of the
   material there: it grows with the relaxed modulus, and the mechanisms relax by their share
   of it.
   ``run_case.py sheared`` holds the receivers and the energies to that (``sheared.py``), with
   the thresholds of ``tests/verification/cases/thresholds-sheared.json``: to rounding in the
   solids that do not attenuate. With one material for each cell, the stress would be off by
   3 %.

``graded-layer``
   A layer between two free surfaces swings along and across itself. All of its moduli fall
   towards the surfaces with the square of the height, to 41 % of those in its middle and by a
   factor of more than two inside the outer cells, while its density, its quality factors and
   its permeability stay the same. The motion that a Legendre polynomial of the fifth degree gives
   keeps its shape then, in a solid, a fluid and a porous solid, with attenuation and without
   (``graded.py``), and ``run_case.py graded`` holds the receivers and the energies to it, with the
   thresholds of ``tests/verification/cases/thresholds-graded.json``. The mesh is only three cells
   high: at order 4, the receivers are off by 2 %, and at order 6 by 0.01 %. With one material for
   each cell, the stress would be off by 10 % at any order (see :doc:`physical-models`). Every cell
   is weight-adjusted in ``graded-layer-weighted``, and in ``graded-layer-bent``, the cells between
   the two surfaces are curved.

``seepage-gradient``
   A fluid seeps at its steady rate through a porous solid of which only the permeability
   changes inside the cells (:ref:`drag_in_a_porous_cell`). Nothing changes but by what the
   predictor leaves of the velocity of the fluid.

Curved cells
------------

``minimesh.py`` bends a mesh where its specification says so (``Spec.bend``, ``--bend``):
it moves the mesh by a smooth map and writes the cells with the midpoints of their edges as
cells of order two, as PUMGen does. The surfaces inside the mesh and its free surfaces bend;
the open ends stay planes, and so do the outer planes of an axis that ``--flat`` names, and a
fault, but in ``matfault48-bent``, ``periodic216-fault-bent`` and
``periodic324-lts-fault-bent``. The two ends of a period bend alike. The meshes are those
with ``-bent`` in their name; on them, a run takes the curved companions by itself. On
``fault1d-curved`` and ``fault1d-periodic-curved``, the plane of the fault and the open ends
bend too (``Spec.bend_faults``, ``Spec.bend_planes``).

Polynomials on a straight-sided cell are none on a curved one, so few states are exact
there. Two are steady in any medium, and in two of them that meet along a curved face,
fluids and porous solids among them:

``moving-*``
   A uniform pressure in a body that moves as a whole, on a periodic mesh.

``turning-*``
   A rigid rotation without stress inside free surfaces, from order 3 on: its velocity is
   linear in space.

A damaged solid takes the strain of the pressure as its state. The receivers may change by
:math:`10^{-10}` of the largest stress, strain or velocity
(``run_case.py steady``); :math:`10^{-14}` is what they do. A damaged solid holds the
rotation to that only from order 5 on (:doc:`damage`); at order 3 it may change by
:math:`10^{-3}`, at order 4 by :math:`10^{-5}`. An error in the normal, in
the Jacobian determinant of a point or in what one medium makes of the other gives a
wave at the first step. ``moving-fault-*`` and ``turning-fault-*`` have a curved fault
without a friction law between two solids. In ``moving-dirichlet-*``, the body ends at
curved surfaces, which a Dirichlet condition moves along with it.

Waves that cross such a face have an exact solution in a ring:

``ring-*``
   The free oscillation of a closed ring of two layers, each a solid or a fluid without
   pores, which meet along a cylinder (``ring432``). It moves in the plane of the ring and,
   where it is solid, along its axis, and starts unstrained, with a velocity alone. ``ring.py``
   computes it from the eigenfunctions of the equations along the radius, apart from
   SeisSol, and ``run_case.py ring`` holds the receivers against it over an eighth to a
   third of a period, to the thresholds of ``thresholds-ring.json``. In ``ring-fault-*``,
   the face between two solids is a fault without a friction law. With one, the layers of
   the ring slide past each other in ``ring-slip-*``, which have an exact solution as well
   (:doc:`verification-exact-solutions`).
   A damaged solid is one of the solids in its elastic limit, with a damage of zero that
   does not grow; there, the receivers hold the strain.

With cells of half the width, the errors of these cases fall to between a seventh and a
thirtieth. That is the order of the scheme, 8 times for order 3 and 16 times for order 4; at
order 6, what is left is the error of the faces, whose shape is a polynomial of degree two.

``convergence-periodic162-bent`` starts the planar wave on a bent periodic mesh and holds
it to the thresholds of ``thresholds-bent.json``; ``interaction-bent-gradient-mpi4`` holds
the bits of a run on four ranks, with curved faces between them, against one on one rank;
``fault1d-lsw-bent`` is a rupture on a plane fault between curved cells, against its exact
solution (:doc:`verification-exact-solutions`).

.. _patchworks:

Patchworks
----------

The cases above have two configurations in a run, and one surface between them. A
*patchwork* has all configurations of the build at once that fuse the same number of
simulations. Each of them has two groups of cells, of two media
(``material-patchwork.yaml``), and every cell of the mesh is in one of these groups on its
own (``minimesh.py --patches``): the neighbors of a cell compute in several
configurations, and so do the cells around an edge or a vertex. The cases are in the suite
of the first of these configurations. Those with ``-double`` in their name take the ones in
double precision alone, which leave less room for an error than all of them (``-all``) do.

``patchwork-waves-solids-*``, ``patchwork-waves-fluids-*`` and ``patchwork-waves-fault-*``
   The waves of ``matched-*``, in media that match, through all solids and through all
   fluids of an order that holds them, and through a fault without a friction law between
   two layers of solids; with global and with local time stepping.

``patchwork-moving-*`` and ``patchwork-turning-*``
   The bodies of ``moving-*`` and ``turning-*``, of media that do not match. Where the build
   has curved cells, a part of the mesh is bent (``Spec.straight``), so that curved cells,
   which compute in the curved companions, have straight ones next to them, which compute in
   whatever their groups name. Where it has nodal companions, there is each of these cases
   once more (``-varying-``) in media that change along an oblique direction in a part of the
   mesh (``material-patchwork-varying.yaml``), inside the cells and from one to the next,
   and are uniform in the other: a body that moves or turns as a whole stays as it is in
   these as well.

``patchwork-balance-*``
   A state without any symmetry moves on in a periodic mesh, for which there is no exact
   solution. But whatever it does, it keeps its momentum, since the two cells of a face hand
   each other what they get, and the energy that the media store never grows
   (``run_case.py balance``, which reads the energy output). On three ranks, a run has the
   bits of the one on one. On curved faces between two orders, in cells whose material
   varies inside them, and between damaged cells with different steps (see :doc:`damage`),
   the momentum is kept up to an error of the method, which is larger than that of
   rounding.

``patchwork-sources-*``
   The same with a point source in every cell but the porous ones (``run_case.py run
   --sources``), each a force and a moment of a size of its own, anywhere in its cell: the
   momentum grows by the impulse of the forces, and by nothing else, whether the cell is
   curved and however its material varies inside it.

``patchwork-outputs-*``
   The outputs of the wave field and of the free surface of that state between free
   surfaces, against receivers at their points, as in ``output-box48``: from one run,
   continued from a checkpoint (``-restart``), and on curved cells and three ranks
   (``-bent-mpi3``).

``patchwork-fault-outputs-*``
   A fault between solids of all configurations that ruptures in that state: its output as a
   whole against on-fault receivers, as in ``output-matfault48``, from one run, continued from a
   checkpoint (``-restart``), and on three ranks with curved cells (``-bent-mpi3``) and with
   media that vary inside the cells (``-varying-mpi3``).

``patchwork-alone`` and ``patchwork-companions``
   The same state in every configuration by itself, held to the same balances, which so hold
   at the faces between its two media, those of the porous solids with a skin among them; and
   in a configuration and its companions, which compute what it does where the cells are
   straight and each has one material: that run is the one of the configuration by itself, up
   to rounding.

Boundary conditions
-------------------

The conditions that give a state outside of the cells (:doc:`boundary-conditions`) have
cases of their own:

``dirichlet-box48``
   A wave in a box with a Dirichlet condition in the global coordinates: the velocity
   along the first axis turns around at the outer faces, plus a constant one.

``symmetric-*`` and ``antisymmetric-*``
   A plane of symmetry: a box by itself (``*-half``), and with its mirror image behind that
   plane (``*-whole``), from a state that is its own image, and from one that is the opposite of
   its image. ``minimesh.py`` mirrors the box cell by cell (``Spec.mirrored``), so that the box is
   the half of the whole up to rounding (``identity-symmetric*``, ``identity-antisymmetric*``),
   also where its cells are curved, and where the motion damages the solid. An anisotropic
   material of the suite has neither symmetry.

``walls-damage``
   The six outer faces of a box hold a damaged solid or let it move freely, along their normal
   and in their plane, in all four combinations. While its strain is too small to damage it, it
   does what the elastic solid does (``identity-walls-damage-elastic``), whose condition is
   stated with the stress.

``gravity-layer192``
   A layer of a fluid under its surface with gravity, between rigid walls, which are a
   Dirichlet condition in the coordinates of the faces. Gravity is so strong that the
   surface moves as fast as sound crosses the depth of the layer.

``ocean-sphere``
   That layer bent into a sector of a spherical shell, with a surface that is a part of a
   sphere, and the free oscillation of an ocean there as the initial condition
   (``Ocean_sphere``, see :doc:`initial-condition`). ``run_case.py ocean`` holds the
   receivers and the energies, that of the displaced surface among them, against the
   exact solution over two fifths of a period; ``ocean.py`` computes it, as the
   eigenfunction of the equations along the radius, apart from SeisSol. The error of the
   whole field at the end is held to a threshold as well
   (``tests/verification/cases/thresholds-ocean.json``). On four ranks, the run has the bits
   of the one on one.

``convergence-box162-analytical`` and ``convergence-box162-analytical-bent``
   The planar wave of ``convergence-periodic162`` and of ``convergence-periodic162-bent``
   in the same cells, whose outer faces take the solution itself, not that of the opposite
   side.

Where the build has the companions, ``dirichlet-box48``, ``gravity-layer192`` and
``convergence-box162-analytical`` run in them too (``*-nodal``, ``*-curved``), and are the
runs of the configurations up to rounding (``identity-*``). Only the solution at the outer
faces enters cells that may be curved at other points than straight ones, so that the last
of these cases has the threshold of the error alone there.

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
in every kind of solid, where nothing sends out a wave: the stress relaxes
towards the yield, by :math:`\exp(-\Delta t / T_v)` in each step, as
``run_case.py plastic`` computes it, to rounding;
``plasticity-relaxation-instant`` relaxes within a step. The stress the
relaxation releases turns into plastic strain, whose accumulated measure
:math:`\eta` the plastic moment of the energy output integrates; it, the
strain energy, and the plastic strain that the wave field output writes
(``ep_*`` and ``eta``) hold to rounding as well. Three more cases do so where
the solid matters (see :ref:`off-fault-plasticity`):

- ``plasticity-relaxation-anisotropic`` in a solid without any symmetry, in
  which the released shear stress turns into plastic strain of all components;
- ``plasticity-relaxation-pressurized`` with a pressure of 4 MPa in the pores of
  a poroelastic solid, which lowers the yield;
- ``plasticity-relaxation-attenuated`` with ``AttenuationStrain = 'elastic'``
  in a viscoelastic solid, whose mechanisms then follow the strain that is not
  plastic, and give back a part of the stress.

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

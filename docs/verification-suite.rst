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
without it, which runs it holds against each other, and its cases of materials
and plasticity; :doc:`verification-exact-solutions` describes those of dynamic
rupture.

Running the suite
-----------------

The cases are tests of a build with ``TESTING=ON``, named after their
configuration, as ``verification.smoke-box48<elastic-o6-f64>``, with labels by
what they hold: ``ctest -L verification`` runs all of them, ``ctest -L dr``,
``-L exact``, ``-L identity`` or ``-L plasticity`` a part of them, and
``ctest -LE spectral`` leaves out the cases that take minutes each.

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

``identity-rupture-*-energy-*``
   The energy output sums over the cells and the faces of a rank and then
   over the ranks: on another number of ranks or threads, in another order.

``bitwise-rupture-lsw-edges-mpi4``
   Receivers at the vertices and on the edges of the faces of a fault belong to the same
   faces on four ranks as on one, although several ranks hold faces there.

``bitwise-*-restart``, ``bitwise-interaction-restart-*``
   A run continued from a checkpoint is the run without it, bit for bit, with
   a fault and without one; with rate and state and thermal pressurization, the
   checkpoint carries the state of the diffusion across the shear zone as well.
   So is a run whose cells compute in two configurations, continued on two ranks.
   The on-fault receivers start new files at the checkpoint. Their first sample
   evaluates its wave field, for which the run without a restart has the
   prediction of the step before: these two agree up to the error of the method,
   and all later samples are the same.

The differences of the receivers are relative to the largest value of their
column, as a value that passes through zero, as the shear stress of a wave
does, would magnify a difference by rounding beyond any bound. Where a column
holds nothing but rounding, as those of the shear stresses in a fluid, it is
the largest value of the whole vector or tensor (``SCALE vector``).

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
moment of the energy output integrates; it and the strain energy hold to
rounding as well.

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

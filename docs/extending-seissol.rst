..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Extending SeisSol
=================

This page lists what a new material, a new solver, a new feature and a new boundary condition have
to add, and where; :doc:`architecture` describes the parts they plug into. The build checks much of
it: every configuration is checked against the concepts of a material and of a solver
(``WavePropagation/Solver/Concepts.h``, in ``Simulation/BuiltConfigs.cpp``), and the layering of the
includes against the rules of ``scripts/ci/layering.py``. ``scripts/ci/documented.py`` looks whether
this documentation names every parameter, environment variable and build option.
``scripts/ci/doxygen.py`` checks the comments in the code (it needs Doxygen): every type of a header has
a description, and no comment contradicts the code, e.g. by a parameter that a function does not have.
A description says in a sentence or two what the type is for and what its name does not tell, e.g. who
makes it, who owns its memory, its units, or on which thread it lives. A function needs one only where
a caller would have to read its body otherwise. ``scripts/ci/doxygen.py --html DIR`` writes the pages
made from the comments. In Python, every module, class and public function has a docstring, except for
methods that override another one, and the tests (pylint checks that in the pre-commit hooks).

A material
----------

A material (an equation, e.g. ``viscoelastic``) has a folder of its own,
``src/WavePropagation/Physics/<material>/``, named as the material:

``Datastructures.h``
   The material: a ``model::Material`` (or another material it extends) with the static properties
   of the concept ``MaterialC``: its quantities and their groups at a face, its parameters, the
   material its Riemann problem is posed in (``RiemannMaterial``), the quantities of the tractions
   and the velocities at a free surface if they differ from those of a solid
   (``FreeSurfaceTractions``, ``FreeSurfaceVelocities``), and whether it supports the dynamic
   rupture, the plasticity, the local time stepping and the energy output. Its kind is
   ``model::MaterialType::<Material>`` (the name, capitalized), and it says so next to the struct by
   specializing ``model::MaterialTypeSelector`` for its kind.

``Setup.h``
   The matrices of its cells and faces: the star matrices, the Godunov states, the free surface.

``Energy.h``
   Its energies, for the energy output.

Besides, it needs its kernels (``codegen/kernels/equations/<material>.py``) and its Riemann material
in ``codegen/kernels/configboundary.py``, and its name in the list of the materials with the solvers
it can be advanced with (``SEISSOL_MATERIALS`` and ``SOLVERS_<material>`` in
``cmake/confignames.cmake``). The build generates its kind of material and its name, and gathers its
three headers (``src/configprint.cmake``). Where it applies, it may add the averaging of its
parameters over a cell (a static ``averaged`` in its ``Datastructures.h``, from the samples at the
quadrature points of the cell; without it, a cell takes the material at its barycenter), its
impedances for the dynamic rupture (``WavePropagation/Physics/Impedance.h``), and the scenarios of
the initial conditions it supports (``Features/InitialConditions``).

A solver
--------

A solver (a scheme that advances the cells in time, e.g. ``linearckanelastic``) has a folder of its
own, ``src/WavePropagation/Solver/<kind of solver>/``, named after its kind (e.g.
``LinearCKAnelastic``), with its code in the namespace ``seissol::kernels::solver::<solver>``:

``Solver.h``
   The solver for a configuration, ``Solver<Cfg>``, with its kernels and the properties of its data
   (the concept ``SolverC``).

``Setup.h``
   What its setup adds to that of the materials, among it the pair of flux solvers of a face: from a
   Godunov state where its flux is the flux of its state (``assembleGodunovFaceFlux``, which the
   linear solvers take from ``WavePropagation/Solver/GodunovFaceFlux.h``), or from a table of its
   own (``FluxSolverFromTable`` in ``Solver.h``; ``assembleTabulatedFaceFlux`` of NonLinearCK).

``Storage.h`` (if it keeps variables of its own)
   ``addStorage``, which adds its variables to the storage of the cells, and ``setScratchpadSizes``,
   which sizes its scratchpads on a device.

``Recording.h`` (if its batches on a device take more than those of the other solvers)
   A specialization of ``recording::SolverBatches`` for its kind
   (``WavePropagation/Solver/SolverBatches.h``): what its time and volume integrals, the fluxes into
   its cells and the analytical boundary take besides.

Which tensors a generated kernel asks for depends on the material, the order, and on how a cell
carries its material. So a kernel lists its operands itself, and the solver only says where they are
(``Core/Kernels/Operands.h``):

.. code-block:: cpp

   kernels::bindOperands<Cfg>(krnl,
                              kernels::operand<tensor::Q>(data.template get<LTS::Dofs>()),
                              kernels::operand<tensor::I>(timeIntegrated),
                              kernels::heldBy(data.template get<LTS::LocalIntegration>()));

A record of a storage has a function ``at`` for every tensor it holds (e.g. ``LocalIntegrationData``
in ``WavePropagation/Solver/CellData.h``), so a new term of a kernel needs its data in the record and
an ``at`` next to it, but no change where the kernel runs. An operand that no source has does not
compile, and a source may have more than a kernel asks for.

On a device, a kernel takes a batch of cells: ``kernels::bindOperandsBatched`` takes the variables of
the batch in the place of the addresses, and ``kernels::runBatched`` runs the kernel. A kernel finds
the data of a cell through tables of pointers. One that runs over all cells of a layer, in the order
of the layer, needs none for what a cell holds itself: its operands can be stated by the number of
the cell (``overLayer`` in ``codegen/kernels/aderdg/aderdg.py``), which the generator does where the
device code generator can (TensorForge from version 8 of the interface of yateto on). The binder
hands a kernel whichever of the two it takes.

Its sources go into ``WavePropagation/CMakeLists.txt``, with a compile definition
``SEISSOL_KERNELS_<SOLVER>``, and its generated kernels into ``codegen``; its name and kind go into
the list of the solvers (``SEISSOL_SOLVERS`` and ``SEISSOL_SOLVER_TYPE_<solver>`` in
``cmake/confignames.cmake``), and into ``SOLVERS_<material>`` of the materials it can advance. The
build generates its kind of solver, its name, the selection of the solver of a configuration, and
the lists of the configurations of every solver (``SEISSOL_FOR_EACH_CONFIG_<SOLVER>``), with which
the kernels of the solver instantiate themselves.

A build may hold the configurations of any one solver alone, and the setups of only the solvers it
holds. So the code that all configurations share names the kernels and tensors of some solvers only
where every build declares them (``declarationsKernels`` and ``optionalTensors`` in
``codegen/generate.py``), and runs them through what the solvers keep in their own files; the
sanitizer CI builds the damaged material alone for that.

A feature
---------

A feature (e.g. the plasticity) has a folder of its own, ``src/Features/<Feature>/``, with
``Physics``, ``Solver``, ``Setup`` and ``Output`` as it needs them, and an object library of CMake in
its ``CMakeLists.txt`` that links ``seissol-wavepropagation`` and the external libraries it uses,
added to ``src/Features/CMakeLists.txt`` and linked by ``seissol-simulation``. Its hooks into a run
are a ``solver::Feature`` (``Core/TimeStepping/Feature.h``, see :doc:`architecture`): its variables in the
storage of the cells, what it notes on the cells once they are laid out, the faces of a storage of
its own, its clusters of faces, its stages on the clusters of the cells, what it takes from the model
(e.g. the parameters of its cells from its easi files), its side conditions, its scratchpads,
batches and copies on a device, and its checkpoint; it keeps its own state (e.g. the dynamic rupture
its faces, its friction law and its outputs). The composition makes it in
``Simulation/InitProcedure/Features.cpp``, at the place in the order of the features its work needs.

Its parameters are a struct in the feature (e.g. ``Features/Plasticity/PlasticityParameters.h``),
which the feature reads from its sections of the parameter file itself
(``Features/<Feature>/Setup/ReadParameters``, with the ``ParameterReader`` of ``Core/Data``); the
composition calls the reader and keeps the struct in ``SeisSolParameters``
(``Simulation/Parameters``). The preflight check may check its files (``Simulation/Preflight.cpp``).
Its outputs are hooks of the feature as well (``initOutputs``, ``startOutputs``), and its energies
for the energy output come from it as a ``writer::EnergyContribution``
(``WavePropagation/Output/Energies.h``). What a feature adds to the outputs of the wave field (e.g.
the plastic strain of the plasticity) the composition still sets up itself
(``Simulation/InitProcedure/InitIO.cpp``).

A boundary condition
--------------------

A boundary condition is a face type (``FaceType`` in ``Core/Common/BasicTypedefs.h``, with its name,
which the boundary tags of the mesh map onto, see :doc:`boundary-conditions`), and:

- what it needs from the setup, as a specialization of ``BoundarySetup``
  (``WavePropagation/Setup/BoundarySetup.h``): whether it enforces the Godunov flux, needs data at
  its faces, builds a state at the nodes of a face during a step, and holds or passes energy;
- if it needs data at its faces, the struct of that data (``WavePropagation/Solver/CellData.h``) and
  a storage of its faces in ``Boundary`` (``WavePropagation/Solver/BoundaryStorage.h``): its type
  among ``Boundary::Types``, its variable, and its pointer in ``BoundaryFacesOfLayer``. A face of
  the type then has its index there (``LTS::BoundarySlots``), and the setup fills its data
  (``WavePropagation/Setup/BoundaryMappings.cpp``);
- if the local integral computes it, its kernels in ``LocalBoundary``
  (``WavePropagation/Solver/LocalBoundary.h``): on the host, on a device (applying its batches), the
  recording of its batches (``recordBatches``), and its FLOPs; a condition that only changes the
  Godunov state or the flux solver needs no kernels of its own;
- which solvers support it (``implementsFaceType`` of their ``Solver.h``).

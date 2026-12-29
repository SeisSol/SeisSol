..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Architecture
============

This page describes how the sources of SeisSol fit together: the layers of ``src/``, the
configurations a build computes in, the storage of the cells and faces, the time stepping, the
features, and the composition of a run. :doc:`extending-seissol` describes what a new material, solver,
feature or boundary condition has to add; :doc:`basic-code-structure` lists the folders.

Layers
------

The sources are layered; a layer may include the layers below it, never one above or beside it.

``Core``
   What runs a simulation, whatever its physics: the configurations, the storage of the cells and
   faces, the clustering and the local time stepping, the halo exchange, the parallelization, the
   IO and the monitoring. Its units are ordered as well (``CORE_ORDER`` in
   ``scripts/ci/layering.py``): ``Core/Common`` at the bottom, the time stepping near the top.

``WavePropagation``
   The discontinuous Galerkin scheme that propagates the waves; it is part of every simulation.
   ``Physics`` holds the materials (one folder each), ``Solver`` the schemes that advance the cells
   in time (one folder each) and the clusters of the cells, ``Setup`` the setup of the cells (the
   materials from easi, the matrices, the boundary conditions, the buckets of the halo) and the
   engine that puts a simulation together, and ``Output`` its outputs (receivers, free surface,
   checkpoints).

``Features``
   What a simulation may have besides: the dynamic rupture, the plasticity, the point and kinematic
   sources, the initial conditions and the instantaneous time mirror. A feature uses the wave
   propagation, never another feature, and a simulation runs without it. Each splits into
   ``Physics``, ``Solver``, ``Setup`` and ``Output`` like the wave propagation.

``Simulation``
   The composition of a run: the parameter file, the initialization, the simulator, and the proxy
   and Mini SeisSol.

Within the wave propagation and every feature, the physics includes no solver, setup, MPI, file
format or device library, and the solver includes no setup. ``scripts/ci/layering.py`` checks these
rules in the pre-commit hooks and in the CI, and every layer links on its own (the executables
``seissol-core-link``, ``seissol-wavepropagation-link`` and ``seissol-<feature>-link`` of
``tests/CMakeLists.txt``). An external library is an interface target of its own
(``seissol-dep-<name>``), which a unit links where it includes the library.

The core and the wave propagation run a simulation on their own, without the features and the
composition of a run (see `The engine`_).

Configurations
--------------

A build computes in one or several configurations (``CONFIGS``, see :doc:`build-parameters`): a
material, an order, a number of relaxation mechanisms, a precision and a number of fused
simulations. The build generates a type for each (``Config.h``); every templated part of SeisSol
takes such a type, usually as ``Cfg``. ``model::MaterialOf<Cfg>`` is the material of a configuration,
``kernels::SolverOf<Cfg>`` the scheme that advances its cells, and ``Real<Cfg>`` its precision.

Code that only knows a configuration at run time, by its ``ConfigId``, dispatches to the type with
``dispatchConfig`` (``Core/Common/ConfigDispatch.h``); code that is compiled once per configuration
instantiates itself with ``SEISSOL_FOR_EACH_CONFIG``. The cells of a mesh group compute in the
configuration the parameter file gives it, so one run can mix materials, orders and precisions; the
faces between configurations convert their time integrals (``WavePropagation/Solver/ConfigBoundary``).

The build generates the vocabulary of the configurations from its lists in
``cmake/confignames.cmake``: the kinds of material (``SEISSOL_MATERIALS``) and of solver
(``SEISSOL_SOLVERS``), their names, and the headers that gather all materials and solvers
(``src/configprint.cmake``).

Storage
-------

The data of the cells lives in a storage (``Core/Memory/Tree``): a tree of layers, one for every
combination of a halo type (ghost, copy or interior), a time cluster and a configuration, in which
every variable of the storage has an array over the cells of the layer. A part of SeisSol declares
its variables in a descriptor (e.g. ``LTS`` in ``Core/Memory/Descriptor/LTS.h`` and
``WavePropagation/Solver/Storage.h``) and registers them before the storage gets allocated, with
where they live (host, device or both) and in which layers; a variable may differ by configuration
(``VariantVariable``), and a scratchpad holds data that only lives during a step on a device. A
cell is found by its ``StoragePosition`` (layer and index), from its mesh element by the backmap.

Faces that the wave propagation or a feature keeps data on have a storage of their own with the
layers of the cells (``Core/Memory/Descriptor/Faces.h``): each face is a side of a cell of the
storage of the cells, and ``layoutFaces`` lays them out, the faces of one cell (boundary conditions,
free surface) in the layer of their cell, those between two cells (faults) in the layer their owner
gives them. The checkpoints identify faces by the global id of their cell, their side and their
copy (``faceIdentifiers``).

Time stepping
-------------

The cells are clustered by their time steps (``Core/TimeStepping/Clustering``), and the clusters are
laid out into the layers of the storage (``Core/TimeStepping/Layout``). The time manager
(``Core/TimeStepping/TimeManager``) makes a cluster of each layer: a cluster of cells for each copy
and interior layer of the cells, from a factory of the wave propagation
(``WavePropagation/Solver/WaveClusterFactory``), a cluster of faces for each layer of a face storage,
from the factories of the features (e.g. the faults), and the ghost clusters that exchange the halo
with the other ranks. The clusters are actors that advance in local time steps and synchronize at
the synchronization points; a cluster runs stages, the wave propagation its prediction and
correction, and the features add theirs (e.g. the plasticity after the correction, the point
sources after the prediction).

Features
--------

A feature implements ``solver::Feature`` (``Core/TimeStepping/Feature.h``); the composition makes the
features of a run in one place (``Simulation/InitProcedure/Features.cpp``) and calls the hooks of all
of them in their order:

- ``addStorage``: its variables in the storage of the cells, before the storage is allocated;
- ``layoutCells``: what it notes on the cells once they are laid out (e.g. which cells may yield);
- ``layoutFaces``: the faces of a storage of its own, once the cells are laid out (e.g. the faults);
- ``faceClusters``: the factory of its clusters of faces, if it has faces;
- ``addStages``: its stages on the clusters of the cells, once they exist;
- ``initModel``: what it takes from the model once the cells have their materials and matrices,
  e.g. the matrices and the initial state of the faults, or the parameters of the plasticity of the
  cells;
- ``initSideConditions``: what it sets up once the cells have their materials, e.g. the point sources;
- ``sizeScratchpads``, ``recordBatches`` and ``synchronizeTo``: its scratchpads, the batches of its
  work and the copies of its storages on a device;
- ``initOutputs`` and ``startOutputs``: its outputs (e.g. those on the faults), and what they keep
  of the state when the simulation starts;
- ``registerCheckpoint``: what the checkpoints hold of it.

A feature that adds energies to the energy output is a ``writer::EnergyContribution``
(``WavePropagation/Output/Energies.h``) as well: it registers its energies, computes them on each
rank, prints them, and may stop the run (the dynamic rupture once its faults are at rest).

A feature decides by its parameters whether it does anything in a run, and keeps what it needs
itself: the dynamic rupture (``Features/DynamicRupture/Setup/DynamicRuptureFeature``) keeps the
storage of the faces of the faults, the friction law and the outputs on the faults. It reads its
parameters from its sections of the parameter file itself (``Setup/ReadParameters``, with the
``ParameterReader`` of ``Core/Data``); the composition reads the parameter file with the readers of
all parts into ``SeisSolParameters`` (``Simulation/Parameters``), before the features exist.

The engine
----------

``solver::Engine`` (``WavePropagation/Setup/Engine``) is what computes a simulation: the storages of
the cells, of the faces of their boundary conditions and of the surface, the global data of the
kernels, the initial conditions, the features, and the time manager with its clusters. Whoever
composes a simulation hands it the features (``addFeature``), and then calls, on all ranks:

#. ``layOut``, with the mesh, the configurations, the time clusters and the parameters of the wave
   propagation: lays the cells out in their layers and the faces of the features in theirs, sets up
   the halo exchange, and makes the clusters;
#. ``initModel``, once the cells have their materials: sets up the faces of the boundary conditions
   and of the surface, the matrices of the cells and what the features take from the model, and, on
   a device, the scratchpads and the batches;
#. ``synchronizeTo``, once the cells have their unknowns: copies everything to the device.

Then its time manager advances the simulation. There are two compositions: a run of SeisSol (see
below), and ``solver::BoxSimulation`` (``WavePropagation/Setup/BoxSimulation``), a periodic box in
memory (``Core/Geometry/BoxMesh``) without features, a parameter file or a mesh file. ``tests/Engine``
runs the box on two ranks, with the local time stepping and the halo exchange, on the host or, in a
GPU build, on the device; the proxy runs it as ``--mode engine``.

Composition of a run
--------------------

``Simulation/SeisSol`` holds the parts of a run: its parameters, the mesh, the engine, the simulator
and the outputs. ``Simulation/InitProcedure/Init.cpp`` initializes it in stages, each of which hooks
the modules of the run (``Core/Modules``) as well:

#. ``initMesh``: reads the mesh (PUML, or a box of the cube generator) and partitions it;
#. ``initLayout``: clusters the cells, makes the features, and lets the engine lay out the cells;
#. ``initModel``: reads the materials of the cells and the boundary conditions, and lets the engine
   set up what it takes from them;
#. ``initSideConditions``: projects the initial conditions and sets up what the features add, e.g.
   the point sources and the time mirror;
#. ``initIO``: sets up the outputs and the checkpoints, and loads a checkpoint.

The simulator (``Simulation/Simulator``) then advances the time manager from synchronization point to
synchronization point, at which the outputs (modules running on a thread of their own) write.

Tests
-----

The unit tests in ``tests/`` mirror ``src/``, one executable per layer (see
:doc:`basic-code-structure`); the verification suite (:doc:`verification-suite`) runs whole
simulations against exact solutions and reference results.

..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Basic code structure
====================

In general, apply the following rules (later rules supersede earlier rules) when naming files and folders:

- use ``kebab-case`` (i.e. all lowercase; use hyphens to separate words)
- for Python files and directories containing them (e.g. ``codegen/kernels``), use ``snake_case`` (again, all lowercase; but underscores to separate words). That's needed to use these files/folders as modules.
- in C++ source code directories (``src``, ``app``, ``tests``), use ``PascalCase`` (each word starts with a capital letter; but no characters to separate words). That is done due to historic reasons (that is, SeisSol was completely written in FORTRAN in the very beginning).
- if build systems/conventions demand other styles, prefer those. (e.g. ``CMakeLists.txt`` or the ``FindXYZ`` files in the ``cmake`` folder etc.)

src/
----

Keep all folders in ``PascalCase`` here.
:doc:`architecture` describes how the parts fit together, and :doc:`extending-seissol` what a new material, solver, feature or boundary condition adds.
The sources are layered: the core at the bottom, the wave propagation on top of it, the features on top of that, and the composition of a run on top of all.
A layer includes only the layers below it, a feature no other feature, and the physics of the wave propagation or of a feature no solver, setup or library of the runtime; ``scripts/ci/layering.py`` checks that (in the pre-commit hooks and in the CI), and every layer links on its own (``seissol-core-link`` etc. in ``tests/CMakeLists.txt``).

=========================== =============
Folder                      Description
=========================== =============
Core                        What runs a simulation, whatever its physics: the storage of the cells and faces, the local time stepping, the parallelization and the IO. The core and the wave propagation run a simulation on their own (see ``tests/Engine``).
Core/Common                 Routines and types that the whole code uses, e.g. the configurations built into the executable.
Core/Data                   The interface of the readers of data (e.g. of easi) to the setup, and the reader of the parameter file, with which the composition and the features read their sections.
Core/Geometry               Meshes (the reader of PUML meshes, a box mesh in memory), the geometry of cells and faces, the mapping of points to cells.
Core/IO                     Asynchronous output, the writers and readers of files (HDF5, binary), checkpoints, and the bridge to easi and ASAGI.
Core/Kernels                Infrastructure of the kernels: the global data, the batch recorders of the device.
Core/Memory                 The storage of the cells and the faces (layers, variables, buckets), and the allocation of memory.
Core/Modules                The modules, which run code at pre-defined hooks of a run.
Core/Monitoring             Statistics of a run: FLOPs, loop and device times, the watchdog.
Core/Numerical              Helpers for numerics, e.g. quadrature rules and basis functions.
Core/Parallel               MPI, threads and pinning, the host and device runtimes.
Core/Run                    The context of a run: the services that all of its parts share.
Core/TimeStepping           The clustering of the cells by their time steps, the layout of the cells in the layers, the clusters (actors), the halo exchange, and the time manager.
WavePropagation             The discontinuous Galerkin scheme that propagates the waves: always part of a simulation, as one of its equations and schemes per configuration. ``Physics`` holds the equations (one folder each), ``Solver`` the schemes (LinearCK, LinearCKAnelastic, STP) and the clusters of the cells, ``Setup`` the setup of the cells (materials, matrices, boundary conditions, buckets), ``Output`` its outputs (receivers, free surface, checkpoints).
Features                    What a simulation may have besides: ``DynamicRupture``, ``InitialConditions``, ``Plasticity``, ``SourceTerm`` (point and kinematic sources), ``Sponge``, ``TimeMirror``. Each splits into ``Physics``, ``Solver``, ``Setup`` and ``Output`` like the wave propagation.
Simulation                  The composition of a run: the parameter file (``Parameters``: the parameters of the run, which it reads there, and those of the features with their readers, ``Setup/ReadParameters``), the initialization (``InitProcedure``), the simulator, and the proxy and Mini SeisSol (``Bench``).
=========================== =============

codegen/
--------

============= =============
Folder        Description
============= =============
config        Sparsity configurations for SeisSol.
kernels       Kernel definitions for Yateto-generated kernels in SeisSol.
matrices      Hard-coded matrix definitions for the Yateto-generated kernels in SeisSol.
============= =============

app/
----

Keep all folders in ``PascalCase`` here.

============= =============
Folder        Description
============= =============
Proxy         Code for the SeisSol Proxy executable. Compiled when compiling SeisSol.
Main          Code for the main SeisSol executable.
============= =============

tests/
------

Keep all folders in ``PascalCase`` here.

The unit tests mirror ``src/``: a test lies in the folder of what it tests, e.g. ``tests/Core/Geometry`` for ``src/Core/Geometry`` or ``tests/Features/DynamicRupture/Physics`` for ``src/Features/DynamicRupture/Physics``.
A test is a header ``<Name>.t.h``, which the file ``Test<Folder>.cpp`` of its folder includes, or another ``Test*.cpp`` there if a single file would take too much memory to compile; ``tests/CMakeLists.txt`` builds these files into one test executable per layer: ``core``, ``core-mpi`` (the tests on several ranks, which the files ``Test<Folder>MPI.cpp`` gather), ``wavepropagation``, ``features`` and ``simulation``.

================ =============
Folder           Description
================ =============
Core             The tests of the core.
Engine           SeisSol as an engine: a simulation of the core and the wave propagation alone, on two ranks (its own test executable, ``engine``).
Features         The tests of the features.
Simulation       The tests of the composition: the parameters, the preflight check, the estimator.
WavePropagation  The tests of the wave propagation: of the equations (``Physics``), the schemes (``Solver``), the setup and the outputs.
python           The tests of the Python scripts (``pytest``).
verification     The verification suite (see :doc:`verification-suite`).
================ =============

docs/
-----

Contains the documentation. Keep all files in ``kebab-case``.

============= =============
Folder        Description
============= =============
doxygen       Settings, stylesheet and start page of the pages about the code (Doxygen).
figures       Figures and graphics used in the documentation and the readme.
============= =============

preprocessing/
--------------

============= =============
Folder        Description
============= =============
science       ASAGI converter; standard rupture format converter; various scripts.
============= =============

postprocessing/
---------------

============= =============
Folder        Description
============= =============
science       Various scripts processing simulation output.
validation    Cube mesh validation.
visualization Receiver viewer; scripts.
============= =============

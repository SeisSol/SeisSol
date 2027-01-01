..
  SPDX-FileCopyrightText: 2024 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _build_parameters:

Build parameter reference
=========================

**For Developers:** if you add a CMake parameter, make sure to document it here; ``scripts/ci/documented.py`` checks that (in the pre-commit hooks).

For a good overview and easy, we recommend the use of ``ccmake``. To do so, simply replace the use of ``cmake`` by ``ccmake``.
(i.e. add a "c" in front of the command)
Alternatively, you may also modify the ``CMakeCache.txt`` in your build directory directly (for it to exist, ``cmake`` needs to be run first).

Simulation- and optimization-specific parameters
------------------------------------------------

The following parameters will alter the name of the SeisSol executable.
You may explicitly compile and install multiple of these configurations at the same time—however, you will have to re-do the CMake and build process for each configuration.

- ``CMAKE_BUILD_TYPE``: Either ``Release``, ``RelWithDebInfo``, or ``Debug``

    * ``Release``: default value; usually optimizes with ``-O3``.
    * ``RelWithDebInfo``: optimizes a bit less than ``Release`` (usually ``-O2``), but offers more debug information.
    * ``Debug``: Also enables assertions. Note that more bugs can appear here than when running with the release options.
- ``EQUATIONS``: the equation system to compile for

    * ``elastic``: isotropic elastic
    * ``acoustic``: acoustic
    * ``viscoelastic``: isotropic viscoelastic. Requires a positive number of relaxation mechanisms (``NUMBER_OF_MECHANISMS``). ``viscoelastic2`` is accepted as an alias.
    * ``viscoacoustic``: viscoacoustic. Requires a positive number of relaxation mechanisms (``NUMBER_OF_MECHANISMS``).
    * ``anisotropic``: anisotropic elastic; essentially uses the same kernels as the ``elastic`` mode, but with more general matrices
    * ``poroelastic``: isotropic poroelastic

- ``SOLVER`` (advanced): the scheme which advances the cells in time. It holds for every configuration of the executable whose material can be advanced with it; the others, and all with the default ``auto``, take the first scheme their equation system supports. So all configurations of one material in an executable share their scheme, and a configuration name does not carry it.

    * ``linearck``: the Cauchy-Kovalevskaya procedure for linear equations. The only choice for ``elastic``, ``acoustic`` and ``anisotropic``. For ``viscoelastic`` and ``viscoacoustic``, it carries the memory variables as additional quantities; this replaces ``VISCO_MODE=extend``.
    * ``linearckanelastic``: the Cauchy-Kovalevskaya procedure with the memory variables kept separately, which is faster. The default for ``viscoelastic`` and ``viscoacoustic``; this replaces ``VISCO_MODE=split``.
    * ``stp``: the space-time predictor, which treats stiff source terms implicitly. The only choice for ``poroelastic``. It does not support free surfaces with gravity; SeisSol stops during the initialization if the mesh has any.

- ``NUMBER_OF_MECHANISMS``: the number of mechanisms for viscoelastic and viscoacoustic simulations. For all other equations, this parameter is required to be 0.
- ``ORDER``: the expected convergence order. It corresponds to the polynomial degree plus 1. The order is used for both space and time integration. For example, if you specify order 4, you will be using polynomials of degree 3 in space and time. Note that a higher order can impact the performance greatly. Orders 7 and 8 also need a smaller ``CFL`` in the parameter file than the usual 0.5, about 0.25: with one time step for all cells, the largest stable one was 0.40 at order 7, and 0.30 to 0.42 at order 8, depending on the mesh.
- ``PRECISION``:

    * ``single``: use single precision. Recommended in general for faster simulations. But especially for consumer GPUs (i.e. Nvidia GeForce, AMD Radeon, Intel ARC etc.), since these have usually a high performance difference between single and double precision. At order 8, the time derivatives of the highest order overflow where the time step is small: a rupture under 120 MPa ended with Inf/NaN in cells of 1 m (a time step of 1.9e-6 s), and ran in cells of 1.4 m. At order 6, it still ran in cells of 3 cm.
    * ``double``: use double precision. Recommended, if your simulation fails with Inf/NaN errors in single precision builds. See also https://github.com/SeisSol/SeisSol/issues/200 .

  The energies, the off-fault receivers, the fault output and the comparison with an analytical solution are computed in double precision in either case, from the unknowns in the precision chosen here.

- ``NUMBER_OF_FUSED_SIMULATIONS``: the number of simulations run simultaneously. A run can compute another number of simulations with ``SimCount`` in the ``equations`` section of the parameter file: with ``N`` fused simulations, ``ceil(SimCount/N)`` copies of the cells hold them. The outputs are the same as if all simulations were fused; the files of the parameters per simulation (``ModelFileName<i>``, ``PlasticityFileName<i>``, ``MaterialFileName<i>``, ``BoundaryFileName<i>``, the ``filename<i>`` of the initial condition) and the point sources (dealt out to the simulations in turn) count the simulations of the run. The simulations fused into a cell share its material, so that ``MaterialFileName<i>`` can differ between the copies of the cells only, and the map of its Dirichlet faces, so that the conditions of ``BoundaryFileName<i>`` can differ there in their constant terms only.
- ``EXTRA_CONFIGS``: further configurations to build into the same executable, next to the one the parameters above describe, as a list of their names or of named sets of them (see ``CONFIGS``), e.g. ``elastic-o4-f32``. A name reads ``<material>[-m<mechanisms>]-o<order>-<f32|f64>[-s<fused simulations>]``, e.g. ``viscoelastic-m3-o6-f64`` or ``elastic-o3-f32-s8``; the mechanisms are left out when there are none, the fused simulations when there is only one. The scheme that advances a material (``SOLVER``) and the quadrature rule of the dynamic rupture faces (``DR_QUAD_RULE``) are the same for all configurations of an executable, so a name carries neither. A run chooses its configuration with ``Configuration`` in the ``equations`` section of the parameter file, or else with the environment variable ``SEISSOL_CONFIGURATION`` (see :ref:`env_vars`), and takes the first one otherwise; with ``ConfigMap``, mesh groups compute in configurations of their own (see :ref:`several_configurations`). All configurations share the alignment and the vector size of the host architecture.
- ``CONFIGS``: the configurations to build into the executable, as a list of their names, of named sets of them, or both, e.g. ``elastic-o4-f64;elastic-o4-f32`` or ``o4``. The named sets are in ``cmake/confignames.cmake``: ``o2`` to ``o8`` hold one order each, with the six materials in single and double precision, viscoelastic and viscoacoustic with 3 mechanisms; ``all`` holds these sets together (84 configurations), order 6 first; ``ci-cpu`` and ``ci-gpu`` hold the configurations the CPU and the GPU CI build, ``ci-nvhpc`` the part of ``ci-cpu`` that the CPU CI builds with NVHPC, ``ci-sanitize`` those the sanitizer CI builds (the double precision half of ``ci-cpu``), ``ci-interaction`` configurations of several orders and both precisions whose cells can be face neighbors (see :ref:`several_configurations`), and ``ci-companions`` those the CPU CI builds with their companions (``MATERIAL_NODAL``, ``CURVILINEAR``), the six materials in low orders. The first configuration is the one a run takes if neither its parameter file nor ``SEISSOL_CONFIGURATION`` names one. If given, it replaces ``EQUATIONS``, ``NUMBER_OF_MECHANISMS``, ``ORDER``, ``PRECISION``, ``NUMBER_OF_FUSED_SIMULATIONS`` and ``EXTRA_CONFIGS``. A build with ``CONFIGS`` or ``EXTRA_CONFIGS`` names its executables without a configuration (with ``NEW_BINARY_NAMING``): ``seissol``, ``proxyseissol`` and ``testseissol-<module>``, followed by ``-<CUSTOM_BINARY_SUFFIX>`` if that is set. A build of a single configuration names them after it, e.g. ``seissol-viscoelastic-m3-o6-f64``.
- ``NEW_BINARY_NAMING``: (default on) use an updated binary naming scheme which uses lower-case letters and a shorter notation

Besides these, the host or, if enabled, the device architecture and backend are also encoded in the name of the executable.

.. _several_configurations:

Several configurations in one run
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

(NOTE: this feature is still considered highly experimental; its interface may change without notice)

The cells of a mesh group can compute in another configuration built into the executable than the rest of the mesh. ``ConfigMap`` in the ``equations`` section assigns them, e.g.

.. code-block:: Fortran

  &equations
  Configuration = 'elastic-o4-f64'
  ConfigMap = '2,3:viscoelastic-m3-o4-f64; 4:elastic-o5-f64'
  /

computes the groups 2 and 3 viscoelastically, the group 4 with order 5, and all other groups in the configuration of the run.

- The material file is queried for the cells of each configuration separately, with the material of that configuration. A group only has to define the parameters of the material it computes with.
- At a face between cells of different configurations, each cell reads the time integral of its neighbor converted into its own configuration: quantities with the same name are taken over, all others are zero; the precision is converted; a neighbor of a lower order is padded with zeros, and the trace of a neighbor of a higher order is projected to the face basis of the cell. So both cells see the exact traces of each other. The neighbor enters the Riemann problem with the parameters it is posed with. The materials of different families (see below) pose the Riemann problem in different quantities; there, the conversion gives the part of the neighbor in the state on the face, in the quantities of the cell, with a matrix per face that the initialization sets up from the impedances of both sides. A cell of a companion (``<name>-nodal``, ``<name>-curved``, see ``MATERIAL_NODAL`` and ``CURVILINEAR``) takes the materials of both cells at the points of such a face instead (see :doc:`interface-flux`).
- Such faces are possible between any two configurations that fuse the same number of simulations. The materials whose Riemann problems have the same quantities form a family: the solids (elastic, viscoelastic and anisotropic), the fluids (acoustic and viscoacoustic) and the poroelastic solids. Between an anisotropic and an isotropic solid, the Riemann problem is posed in the anisotropic material, into which the isotropic one converts exactly (a viscoelastic one with the elastic part it poses its Riemann problem with). At a face between different families, both sides meet in the traction on the face, the pore pressure, the velocity and the filtration through the face, with the impedance of each side (of an anisotropic solid, from its Christoffel matrix for the normal of the face). A fluid has none against shear, so that the shear traction on the face vanishes, and its pressure meets the normal stress of a solid as the normal traction; that is the same face as one between an isotropic solid and a fluid with zero shear modulus within the elastic equations. A solid without pores seals the face to a poroelastic solid. A fluid takes the pore pressure of a poroelastic solid as its pressure and moves with the solid plus the filtration through the face, unless a skin of the poroelastic solid holds the pores back (see :ref:`poroelastic`). All configurations of a run have to fuse the same number of simulations. On GPUs, such faces need TensorForge as the device code generator (``DEVICE_CODEGEN``). A fault can lie between two solids in different configurations as well (see :ref:`fault_between_configurations`). A run in several configurations writes checkpoints and restarts from them as any other (see :doc:`checkpointing`).
- A cell weighs in the partitioning and the LTS clustering with the cost of its configuration relative to the configuration of the run, as Mini SeisSol measures it (see :ref:`env_vars`).
- The initial condition is set up for each configuration. Configurations with the same material set it up alike, from the material of the same cell. A planar wave is therefore an exact solution across configurations of the same material only.
- The wave field and the free surface are written into one output for all configurations. A quantity is written once for the cells of all configurations that have it, and as NaN for the others; one that none of the written cells has is left out (e.g. the stress of the solids in an output restricted to the groups of a fluid); the cell data ``config`` gives the position of the configuration of a cell in the list of the run: 0 for ``Configuration``, then the ones of ``ConfigMap`` in the order of the build, then the lower orders of these (see :ref:`lower_orders`). The masks over the quantities (``iOutputMask``, ``IntegrationMask``, ``SurfaceOutputMask``) apply to each configuration by position: it takes their first entries, as many as its material has quantities, so a mask written for the material with the most quantities serves all; without ``SurfaceOutputMask``, the free surface writes the velocities of every configuration. The log lists the configurations of the run. The analysis output writes one file per configuration.

.. _lower_orders:

Lower orders by frequency
~~~~~~~~~~~~~~~~~~~~~~~~~

(NOTE: this feature is still considered highly experimental; its interface may change without notice)

A mesh often has cells far smaller than the waves in them ask for, e.g. where it grades towards a fault, a coast or a layer. Such cells can compute in a lower order without a loss, at a lower cost per cell and with a larger time step. A run finds them itself, given the orders that its cells may lower theirs to and the frequency they still have to resolve:

.. code-block:: Fortran

  &equations
  Configuration = 'elastic-o6-f32'
  LowerOrders = 4 3
  LowerOrderFrequency = 2.0
  /

- ``LowerOrders``: the orders, separated by spaces. The executable needs the configurations of the run in these orders as well, here ``elastic-o4-f32`` and ``elastic-o3-f32`` (see ``EXTRA_CONFIGS``). The cells of a configuration that is not built in one of them do not take it.
- ``LowerOrderFrequency``: the frequency in Hz (for a mesh in meters); required with ``LowerOrders``. Every cell computes in the lowest of the orders below that of its mesh group that resolves waves of this frequency in it, or else in the order of its mesh group. An order counts as resolving a wave which loses at most 5 % of its amplitude over 50 wavelengths: the longest edge of the cell (averaged over the cell and its neighbors, so that the orders do not alternate from cell to cell) may then be up to 0.05, 0.22, 0.47, 0.76, 1.06 and 1.37 wavelengths of its slowest waves long in the orders 2 to 7.
- ``LowerOrderFaultWavelengths``: how far the cells next to a fault keep the order of their mesh group, in wavelengths of the slowest waves at that frequency in the cell (default: 1.5). A rupture has scales shorter than these waves, and the waves around it have higher frequencies. The cells at the fault itself keep their order in any case.

Up to the given frequency, the wave field changes little; the waves above it lose more of their amplitude than before. So the frequency is the highest one that the results are used for, and the mesh should resolve it everywhere in the orders of the mesh groups. For that, every run (also one without ``LowerOrders``) logs the frequencies that the cells of each configuration resolve: all of them, and those that make up 99 %, 90 % and half of their volume. With ``LowerOrders``, the log also says how many cells of each configuration compute in which order. With ``ConfigMap``, the cells of each mesh group lower the order of its configuration.

Generic parameters
------------------

- ``LOG_LEVEL_MASTER``: determines the minimum relevance level of log messages that are printed. Possible values are ``error``, ``warning``, ``info``, and ``debug``.
- ``ASAGI``: enable or disable ASAGI as input for fault and material information. Note that easi will need to be built with ASAGI support if you select this option.
- ``COVERAGE``: determine the code coverage (currently only relevant for the CI).
- ``DR_QUAD_RULE``: the quadrature rule used for the Dynamic Rupture, the same for all configurations of the executable; the help of the executable states it (``seissol --help``). Currently permits either ``dunavant`` (the default) or ``stroud``, referring to the respective quadrature scheme names. ``dunavant`` uses Dunavant's symmetric rules exact up to degree 2 · order, with 6, 12, 16, 25, 33, 42 and 61 points for the orders 2 to 8 (degree 17 for order 8, since the rule of degree 16 has points outside the triangle); ``stroud`` is the conical product rule with (order + 1)² points, exact up to degree 2 · order + 1, whose points crowd towards one corner of the face. Both integrate the product of two basis functions of a face exactly; with its fewer points, ``dunavant`` takes about 30 % less work per fault face at order 6.
- ``BASIS``: the basis of the polynomials of a cell and of a face, the same for all configurations of the executable; the help of the executable states it (``seissol --help``), as it does the quadrature rule of the faults, and the name of the executable does not carry it.

    * ``dubiner``: (default) the Dubiner basis, orthogonal and ordered by degree, with diagonal mass matrices.
    * ``dubiner-normalized``: the Dubiner functions scaled to unit norm, so that the mass matrices are identities.
    * ``bernstein``: the Bernstein polynomials of the degree of the scheme, ordered by grade. The mass matrices are dense; a derivative has two entries per row, which the time derivatives of the predictor take through the basis of one degree less, and an NVIDIA GPU lifts the flux of a face through sparse matrices (:doc:`face-traces`).

  The matrices of the Dubiner basis lie in ``codegen/matrices``, the ones of every other basis in a directory of its name there, as written by SeisSol/matrices (``generate.py seissol --basis <name> --reference-dir codegen/matrices``, compressed with ``xz``). A checkpoint can only be read by a build of the basis it was written in.
- ``FACTORED_STAR``: how a cell stores its operator, chosen per configuration as the solver is. Either as its star matrices, assembled once (the coefficient matrices of its material times the rows of its Jacobian), or factored: as the coefficients of its material together with the rows of its Jacobian, which the kernels fold together where they apply the operator. A material that varies inside a cell needs the factored form, since what varies are the coefficients.

    * ``auto``: (default) factored exactly in the configurations that need it (``MATERIAL_NODAL``, ``CURVILINEAR``), assembled in the others. Where the material is constant in a cell, the assembled form is the faster one on a CPU: factored, a step of a cell takes about 1 to 8 % more time for the elastic, anisotropic, acoustic and viscoelastic materials and about 30 % more for the poroelastic one, mostly in the predictor, and saves 2 to 7 % of the memory.
    * ``on``: factored in every configuration whose solver declares the decomposition.
    * ``off``: assembled everywhere; ``MATERIAL_NODAL`` and ``CURVILINEAR`` are not available then.

- ``MATERIAL_NODAL``: builds, for every configuration, a companion configuration ``<name>-nodal`` whose cells sample their material at the points of ``MATERIAL_POINTS`` and form their operator there, and whose faces carry their flux at the points it is integrated at (see :doc:`weight-adjusted-cells`). A run names the configurations as before. A cell whose material varies inside it computes in the companion, and so do its neighbors across a regular face and the cell on the other side of a fault face, so that a face between them carries the flux at its points on both sides; every other cell computes in its configuration, as in a build without the option. Where the orders of the two cells of a face differ, so do its points, and each side takes the material of both cells at its own points. A mesh group can name the companion itself (``<name>-nodal``), to have all of its cells compute in it, and those of the configuration across a fault from them. A cell of a companion meets a cell of any other medium, with the materials of both at the points of the face (see :doc:`interface-flux`). A step of a cell takes 2 to 7 times as long in the companion, for a poroelastic medium 5 times at order 4 and 22 times at order 6 (the numbers are in :doc:`weight-adjusted-cells`).
- ``CURVILINEAR``: builds, for every configuration, a companion configuration ``<name>-curved`` whose cells may be curved (see :doc:`curvilinear-elements`). A curved cell of the mesh computes in it, and so does the cell on the other side of a fault face; every other cell computes in its configuration, or in its ``-nodal`` companion where it needs that one. A curved face can lie between any two media. A step of a cell takes 3 to 8 times as long in the companion, for a poroelastic medium 6 times at order 4 and 29 times at order 6.

- ``PLASTICITY_METHOD``: the points at which the plastic correction is computed, and with them the plasticity matrices to be used. Options are

    * ``sq``: symmetric quadrature (the default), the points of a quadrature rule that integrates the product of two basis functions exactly, is invariant under all permutations of the vertices and has all points inside the cell (4, 14, 24, 46, 79, 124 and 181 points for the orders 2 to 8). Converting back to the basis is the L2 projection with that rule.
    * ``nb``: nodal basis, the warp & blend nodes of the basis: one point per basis function, some of them on the boundary of the cell. Converting back to the basis interpolates.
    * ``ip``: interpolation points, the conical-product (Stroud) quadrature rule with (order + 1)^3 points. Converting back to the basis is the L2 projection with that rule.
- ``PROXY_PYBINDING``: compile Python bindings for the SeisSol proxy
- ``TESTING``: compile unit tests for SeisSol
- ``TESTING_GENERATED``: compile unit tests for code-generated kernels. Useful for either developing a code generator, or when figuring out why a simulation runs into Inf/NaN or invalid results. Without it, the code generator writes no unit tests either.
- ``TESTING_PYTHON``: run additional code generator Python unit tests (those can also be run separately using ``pytest`` directly)
- ``TESTING_COMMAND``: the command to put in front of the unit tests, e.g. ``srun -n 1`` where the machine that builds cannot run them. The build uses it as well, to ask the tests for their cases. Empty by default.
- ``TESTING_COMMAND_MPI``: the same for the unit tests on several ranks; ``-n <ranks>`` is added to it. ``mpirun`` by default (``mpiexec`` on Windows).
- ``TESTING_BUILD_ONLY``: build the unit tests without asking them for their cases, for a build that cannot run them; ``ctest`` does not know them then
- ``WARNINGS_AS_ERRORS``: treat the compiler warnings in the code of SeisSol as errors, as the CI does; not those in the generated code and in the code for GPUs
- ``LIKWID``: mark the kernels as regions for `LIKWID <https://github.com/RRZE-HPC/likwid>`_, whose ``likwid-perfctr -m`` then counts for each of them, e.g. the FLOP; mostly for the proxy
- ``VERIFICATION_TESTS``: (default on) with ``TESTING``, let ``ctest`` run the verification cases as well, see :doc:`verification-suite`
- ``SEISSOL_VERIFICATION_CONFIGS``: the configurations of the executable that the verification cases of the tests (``tests/verification``, end-to-end runs on generated mini meshes) run in: ``all`` of them (default), ``first``, or a list of their names. A case of a configuration is named after it, e.g. ``verification.smoke-box48<elastic-o6-f64>``.
- ``SANITIZERS``: instrument the C and C++ code of the build (SeisSol, its submodules, the generated kernels and the tests; not the device code) with the given sanitizers, as a list of ``address``, ``undefined``, ``leak``, ``thread`` and ``memory``, e.g. ``address;undefined``. ``thread`` needs Clang with the OpenMP runtime of LLVM, ``memory`` Clang and dependencies built with it as well. The tests fail on any report of a sanitizer, except for races in the memory of the OpenMP runtime itself, which the thread sanitizer reports by mistake now and then; ``scripts/ci/sanitizers/environment.sh`` sets the runtime options the CI runs them with. Combine it with ``CMAKE_BUILD_TYPE=Debug`` and ``-O1 -g1`` as ``CMAKE_C_FLAGS_DEBUG`` and ``CMAKE_CXX_FLAGS_DEBUG``, which keeps the assertions and the line numbers of the reports (with full debug information, GCC compiles the generated kernels many times as long), and with ``GEMM_TOOLS_LIST=none``, since no sanitizer sees into the kernels of PSpaMM or LIBXSMM.
- ``LTO``: enable link-time optimization
- ``GRAPH_PARTITIONING_LIBS``: compile for the given graph partitioning libraries. Allowed options are:

    * ``parmetis``: repository: https://github.com/KarypisLab/ParMETIS
    * ``PTScotch``: repository: https://www.labri.fr/perso/pelegrin/scotch/
    * ``ParHIP``: repository: https://github.com/KaHIP/KaHIP
    * ``none``: do not require a graph partitioning library. Recommended only for single-node/proxy builds.
- ``BUILD_DOCS``: build the (sphinx) documentation as HTML
- ``BUILD_MAN``: build the :ref:`man pages<command-line>` with Sphinx, and install them with SeisSol
- ``BUILD_DOXYGEN``: write the pages about the code with Doxygen, to ``docs/doxygen/html`` in the build directory. Without a build, ``python3 scripts/ci/doxygen.py --html DIR`` does the same.

CPU-specific parameters
-----------------------

- ``HOST_ARCH``: the parameter to tune the architecture for. See build-archs for an overview. Applies both compiler options and GEMM generation. If you get an illegal instruction error, check this variable first. Since there are many options, we have an own page for them. In short, use ``hsw`` when using a Linux/Windows PC or an older Mac. Use ``apple-m1`` or ``apple-m2`` on the latest Mac computers.
- ``MEMKIND``: enables HBM support.
- ``NUMA_AWARE_PINNING``: pin the free CPUs (those used for the communication and IO threads) according to the given NUMA domains.
- ``MEMORY_LAYOUT``: the sparsity patterns to apply. If set to ``auto``, code generation chooses
  a layout from the target-specific config folder (``codegen/config/cpu`` or
  ``codegen/config/gpu``). Passing a filename such as ``dense.xml`` or ``ms32.xml`` resolves it
  from that same target-specific folder automatically. A file whose name has a basis among its
  tokens (e.g. ``pspamm_bernstein.xml``) is taken for that basis alone, and over every file that names
  none, since the sparsity of a matrix depends on the basis.
- ``OVERRIDE_VECTORSIZE``: the size of the vectors in bytes, to which the generated code pads the columns of its matrices; ``0`` (the default) takes the one of the architecture. It also holds for the GPU in a build for one.
- ``OVERRIDE_ALIGNMENT``: the alignment of the matrices in memory, in bytes; ``0`` (the default) takes the one of the architecture
- ``GEMM_TOOLS_LIST``: the list for CPU GEMM generators that are used. Note that SeisSol benefits from code generation specifically for small matrices. Currently supports combinations of the following:

    * ``auto``: automatically selects the installed and usable GEMM generators out of ``LIBXSMM_JIT``, ``LIBXSMM`` and ``PSpaMM`` (in this order).
    * ``LIBXSMM_JIT``: libxsmm, in JIT mode
    * ``LIBXSMM``: libxsmm, in code generation mode
    * ``PSpaMM``: PSpaMM (may support more matrix types and offers higher-performance sparsity compared to libxsmm, slightly slower for dense matrices at the time being).
    * ``MKL``: Intel MKL
    * ``OpenBlas``: OpenBLAS

GPU-specific parameters
-----------------------

- ``DEVICE_BACKEND``: enables or disables the GPU backend. The following backends are available at the moment:

    * ``none``: compile for the CPU
    * ``cuda``: Nvidia CUDA
    * ``hip``: AMD HIP, using ROCm (or CUDA)
    * ``acpp``: SYCL, more specifically AdaptiveCpp, formerly known as Open SYCL and hipSYCL. Provides support for Intel, AMD, and Nvidia GPUs. Repository: https://github.com/AdaptiveCpp/AdaptiveCpp
    * ``oneapi``: SYCL, more specifically Intel Data Parallel C++ (DPC++). Provides support for Intel, AMD, and Nvidia GPUs. The open source variant is located under https://github.com/intel/llvm
- ``DEVICE_ARCH``: the parameter to tune and compile the kernels for. See build-archs for an overview. With ``auto`` (the default),
  CMake takes the architecture of the first GPU of the system: from ``nvptx-arch`` or ``nvidia-smi`` for CUDA (see there for the
  arch-specific targets it may take), from ``amdgpu-arch`` or ``rocm_agent_enumerator`` for HIP, and from ``sycl-ls`` for
  oneAPI (the IP version of the GPU, e.g. ``12_60_7``).
- ``DEVICE_CODEGEN``: the GPU code generator to use. Unlike the CPU code generator list, you may only choose a single code generator here.

    * ``gemmforge-chainforge``: Gemmforge and chainforge (auto-enabled if the latter is found)
    * ``tensorforge``: TensorForge. A version that names the feature ``staged_writes`` generates the plastic correction as one
      kernel, which leaves out the nodes of the cells that are far from yielding; the other generators, and older versions,
      give a chain of three kernels, which goes over the nodes of all cells.
    * ``tinytc``: Tiny Tensor Compiler (for Intel)
- ``DEVICE_CODEGEN_SHARDS``: the number of files the generated GPU routines are spread over, so that they compile at the same time; ``0`` (the default) takes four per configuration. The routines are spread by size, so the files take about the same time.
- ``DEVICE_LAYOUT_RULE``: pad and align the tensors as the kernels of the GPU need it, instead of by the vector size of the
  architecture; ``OFF`` by default. TensorForge asks for columns that start on 16 bytes and for tensors that start on 64 bytes, while the
  vector size pads every column to 64 bytes (NVIDIA) or 128 bytes (AMD). The degrees of freedom of a cell shrink by a ninth in
  single precision at order 6, for instance, and their higher time derivatives by up to two thirds. One layout holds for the
  host and the GPU: the kernels of the host load unaligned columns then. Needs ``DEVICE_CODEGEN=tensorforge`` with a
  TensorForge that states such a rule, and excludes ``OVERRIDE_VECTORSIZE`` and ``OVERRIDE_ALIGNMENT``. Checkpoints can be read
  only by builds with the same setting.
- ``FACTORED_FLUX``: whether the kernels of the GPU take the flux of a face from a few numbers instead of from a matrix. In an
  isotropic solid (elastic or viscoelastic, with one material per cell), the flux of a face is made of its normal, the impedances on
  both sides and the material of the cell: seven numbers per face and four per cell, where the four matrices of an elastic cell have
  324 entries. ``auto`` (the default) does so where it is faster: with a version of TensorForge that can hand each thread a row of a
  trace with all its quantities (``TF_ROW_LANES``), on the GPUs where it does so by itself, NVIDIA's Hopper and Blackwell server GPUs
  (``sm_90`` and ``sm_100``); the kernel has no exchange between threads then. ``on`` does so with any GPU, and needs
  ``DEVICE_CODEGEN=tensorforge``; ``off`` never. A cell keeps its matrices as well, for the host, and wherever they are not made of
  these numbers: with a Rusanov flux, or at a face with a Dirichlet condition. Such cells go through the kernel with the matrices,
  and the log says how many cells have the numbers. A fluid has only the matrices, which are small there. The numbers of floating
  point operations that SeisSol reports stay those of the matrices.
- ``DEVICE_SHARED``: (default on) build the libraries with the code for the GPU as shared libraries
- ``DEVICE_KERNEL_INFOPRINT``: print register/resource usage info for each compiled kernel while compiling SeisSol.
- ``DEVICE_KERNEL_SAVETEMPS``: store the temporary output (e.g. PTX, AMDGCN ISA) of the GPU compilers. Useful e.g. for kernel debugging.
- ``SYCL_USE_NVHPC``: if AdaptiveCpp is compiled with NVHPC support, and we use NVHPC
- ``USE_GRAPH_CAPTURING``: if a compute graph feature is available, then use it. This is currently the case for CUDA (since 11.0), HIP (requires ROCm 6.1 or higher), or oneAPI.
- ``ENABLE_PROFILING_MARKERS``: Currently available for CUDA and HIP

..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _build_dependencies:

Installing dependencies
=======================

For compiling SeisSol, you will need the following dependencies during build:

- A C++20-capable compiler. The following work:

  - GCC (>= 10.0; tested: 13.2)
  - ICX (tested: 2024.2)
  - Clang (tested: 18, 19)
  - NVHPC (tested: 24.09; currently still slow!)
  - Cray CE (however: no commthread support; needs ``SEISSOL_COMMTHREAD=0``)
- CMake (>= 3.20; with NVHPC: >= 3.21.2; with CUDA: >= 3.25.2)
- Python (>= 3.10)

  - numpy (>= 1.20)
  - (optional, recommended) PSpaMM

  If the Python that CMake finds lacks them, CMake installs these packages into a virtual environment
  in the build directory, for which it needs network access (cf. ``CODEGEN_PYTHON_ENV`` in
  :ref:`build_parameters`; for machines without, see :ref:`python_packages_offline`).
  They are listed in ``codegen/requirements.txt``, the code generators for GPUs in
  ``codegen/requirements-gpu.txt`` (TensorForge) and ``codegen/requirements-gemmforge.txt``
  (gemmforge and chainforge), and what the tests need in ``tests/requirements.txt``.

(the CI currently verifies the build against GCC 13.2, Clang 19, ICX 2024.2, and NVHPC 24.09)

Additionally, you need the following libraries:

- MPI (Support for MPI Standard >= 2.2)
- Eigen (>= 3.4)
- Hdf5 (>= 1.8, parallel)
- yaml-cpp (>= 0.6)
- easi: SeisSol :ref:`builds it itself <installing_easi>` if it is not installed, and needs Lua for that (>= 5.3)
- (optional, recommended) a code generator

  - libxsmm (== 1.17 if using inline-assembly (LIBXSMM); otherwise >= 1.17 (LIBXSMM_JIT))
  - PSpaMM
- (optional, recommended) a mesh partitioning library

  - ParMETIS (needs METIS and sometimes GKLib to be installed as well)
  - ParHIP
  - PT-SCOTCH
- (optional, recommended) ASAGI: SeisSol builds it itself as well if it is not installed

All dependencies can be installed automatically with spack or manually.
For the maximal performance and functionality,
we always recommend installing all optional dependencies.
(they can be skipped when pursuing a purely minimal installation)

For the GPU version, the following packages need to be installed as well:

- A GPU runtime model.

  - CUDA (>= 12.2; with TensorForge: >= 12.4) for NVIDIA GPUs
  - ROCm with HIP (>= 6.3.0) for AMD GPUs
  - SYCL: either AdaptiveCpp (>= 23.10) or DPC++; for Intel, AMD, NVIDIA, or other GPUs (note: SYCL was mandatory up to including SeisSol 1.3.0)
- gemmforge (>= 0.0.218, for NVIDIA, AMD and Intel GPUs)
- chainforge (>= 0.0.3, for NVIDIA and AMD GPUs)

.. _spack_installation:

Installation with Spack
-----------------------

The `Spack <https://github.com/spack/spack/wiki>`_ repository contains ``seissol`` as a package which automatically installs all necessary dependencies.
All relevant :ref:`build parameters <build_parameters>` are mapped to Spack variants; and architecture information is mostly inferred automatically—as known by Spack.

In case you work on a cluster with an older Spack version which does not have SeisSol as a package yet,
we also provide an out-of-tree dependency setup environment under https://github.com/SeisSol/seissol-spack-aid/tree/main/spack as ``seissol-env``.
See for reference our documentation on how to compile seissol-env on :ref:`SuperMUC-NG <compile_run_supermuc>`, :ref:`Shaheen <compile_run_shaheen>` (Cray system).
However, ``seissol-env`` is deprecated; we strongly advise switching to the upstream Spack package instead.

Manual installation
-------------------

We recommend setting up a folder on your system which will contain the build files for all dependencies.
For example, do ``mkdir ~/seissol; cd seissol``.

In _all_ cases before building something manually,
make sure to check the installed module files. That is, type ``module avail`` and look for the software you want to use.
Type ``module load NAME`` to load the respective software (with ``NAME`` being the name of the software, including the text after the slash, e.g. ``module load cmake/4.2.0``).

However, in some cases, the modules may be incomplete. Check that especially when using NVHPC, or the components for building AdaptiveCpp (LLVM, Boost).

.. _build_env:

Setting helpful environment variables
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Create a file ``setup.sh`` with the following enviroment variables. The following script assumes that you use the folder `~/seissol`
for building—adjust to your actual location.

.. code-block:: bash

  # Set your compiler, e.g., for the Intel compiler
  # source /opt/intel/oneapi/setvars.sh
  # or
  # export CC=icx
  # export CXX=icpx

  # write the path here which you created your directory in (you can figure it out via the `pwd` command)
  # here, $HOME/my-seissol-installation is used as an example; customize to your likening
  export SEISSOL_BASE=$HOME/my-seissol-installation

  export SEISSOL_PREFIX=$SEISSOL_BASE/local
  export PATH=$SEISSOL_PREFIX/bin:$PATH
  export LIBRARY_PATH=$SEISSOL_PREFIX/lib:$SEISSOL_PREFIX/lib64:$LIBRARY_PATH
  export LD_LIBRARY_PATH=$SEISSOL_PREFIX/lib:$SEISSOL_PREFIX/lib64:$LD_LIBRARY_PATH
  export PKG_CONFIG_PATH=$SEISSOL_PREFIX/lib/pkgconfig:$SEISSOL_PREFIX/lib64/pkgconfig:$PKG_CONFIG_PATH
  export CMAKE_PREFIX_PATH=$SEISSOL_PREFIX:$CMAKE_PREFIX_PATH
  export CMAKE_INSTALL_PREFIX=$SEISSOL_PREFIX
  export CPATH=$SEISSOL_PREFIX/include:$CPATH
  export C_INCLUDE_PATH=$SEISSOL_PREFIX/include:$C_INCLUDE_PATH
  export CXX_INCLUDE_PATH=$SEISSOL_PREFIX/include:$CXX_INCLUDE_PATH
  export EDITOR=nano # or e.g. vi,vim

  # run "source ~/my-seissol-installation/setup.sh" to apply environment to the current shell

Required dependencies
~~~~~~~~~~~~~~~~~~~~~

We assume that you have a compiler already installed. The same goes for a suitable Python installation.
You will also need CMake in version 3.20.0 or above. Most likely, you system will already have a
version of CMake installed; however, you may have to load a module to get a new enough version.

If you do not have CMake in a new enough version available, you may also install it manually into your folder as follows.
(NOTE: you will need to adjust the ``x86_64`` on ARM machines; as e.g. using NVIDIA Grace or Vera)

.. code-block:: bash

  (cd $(mktemp -d) && wget -qO- https://github.com/Kitware/CMake/releases/download/v4.2.0/cmake-4.2.0-Linux-x86_64.tar.gz | tar -xvz -C "." && mv "./cmake-4.2.0-linux-x86_64/*" "${SEISSOL_PREFIX}")

Note that you may now also use ``ccmake`` to get a terminal UI for configuring the following libraries.

Required libraries
~~~~~~~~~~~~~~~~~~

The following libraries need to be installed for all SeisSol CPU and GPU builds.
To get a working CPU build, installing all libraries described here is enough.
However, installing a GEMM generator and a graph partitioner is still recommended for better performance and better load balancing, respectively.

Installing HDF5
"""""""""""""""

If your system does not have it e.g. as a module file (type ``module avail | grep hdf5`` to look for it),
you may compile it manually with the following commands:

.. code-block:: bash

  wget https://support.hdfgroup.org/ftp/HDF5/releases/hdf5-1.12/hdf5-1.12.3/src/hdf5-1.12.3.tar.bz2
  tar -xaf hdf5-1.12.3.tar.bz2
  cd hdf5-1.12.3
  CPPFLAGS="-fPIC ${CPPFLAGS}" CC=mpicc CXX=mpicxx ./configure --enable-parallel --prefix=$SEISSOL_PREFIX --with-zlib --disable-shared
  make -j8
  make install
  cd ..

Make sure to use the MPI compiler wrappers here. For the Intel compilers, you may use ``CC=mpiicx CXX=mpiicpx`` instead.

HDF5 is used for both mesh input (the PUML format, default in SeisSol) and high-order mesh output, as well as for checkpointing.

Installing Eigen
""""""""""""""""

Uf you do not have Eigen installed, you may do so manually as follows:

.. code-block:: bash

   wget https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
   tar -xf eigen-3.4.0.tar.gz
   cd eigen-3.4.0
   mkdir build && cd build
   cmake .. -DCMAKE_INSTALL_PREFIX=$SEISSOL_PREFIX
   make install
   cd ../..

Eigen conveniently uses CMake as a build system for itself.
It is used in SeisSol for setting up matrices and other numerical computations, and optionally, also as code generator backend for matrix chain products.

.. _installing_easi:

easi, with yaml-cpp and Lua
"""""""""""""""""""""""""""

easi is used for setting up the model parameters.
You do not have to install it: SeisSol contains it as a submodule (``submodules/easi``), and builds it if CMake does not find an installed one.

It needs two libraries, which most systems have as packages (e.g. ``libyaml-cpp-dev`` and ``liblua5.4-dev`` on Debian and Ubuntu).
If yours does not, you may install them as follows:

.. code-block:: bash

   git clone --branch yaml-cpp-0.9.0 --depth 1 https://github.com/jbeder/yaml-cpp.git
   cmake -S yaml-cpp -B yaml-cpp/build -DCMAKE_BUILD_TYPE=Release -DYAML_CPP_BUILD_TESTS=OFF -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_INSTALL_PREFIX=$SEISSOL_PREFIX
   cmake --build yaml-cpp/build --target install -j 8

   wget https://www.lua.org/ftp/lua-5.4.8.tar.gz
   tar -xf lua-5.4.8.tar.gz
   make -C lua-5.4.8 -j 8 linux MYCFLAGS=-fPIC
   make -C lua-5.4.8 install INSTALL_TOP=$SEISSOL_PREFIX

easi uses Lua for ``!LuaMap`` and ``!FunctionMap``. If your models contain neither of them, set ``EASI_LUA=OFF`` to do without.

If CMake does find an installed easi, it takes that one. It has to be version 1.7.1 or later (versions 1.5.0 to 1.7.0 are refused, see :ref:`refused_easi`), and built with ASAGI if SeisSol is.
With ``EASI_SOURCE=submodule``, SeisSol builds its own one anyway; with ``EASI_SOURCE=system``, it only accepts an installed one.
To install easi, see `its documentation <https://easyinit.readthedocs.io/en/latest/getting_started.html>`_.

And with that, we're good to go!

... or rather, we would be for just installing it. But to make SeisSol fast, we will need some additional software packages.

Code generators for CPUs (optional, recommended)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

We suggest installing both LIBXSMM and PSpaMM for CPU code generation (or, as an alternative, only PSpaMM).
Both of the two code generators are used for different matrix multiplications; LIBXSMM by default for dense-dense matrix multiplications,
and PSpaMM for dense-sparse and sparse-dense matrix multiplications; which are used for most operations in SeisSol.
Without PSpaMM installed, those operations are converted to dense-dense matrix multiplications for LIBXSMM or Eigen instead.

In more detail, SeisSol supports the following CPU matrix code generators and libraries:

- libxsmm (``libxsmm\_gemm\_generator``) will give reasonable performance on most ``x86`` machines. Its JIT variant also supports ARM and RISC-V CPUs.

- PSpaMM (``pspamm-generator``): is the default for handling sparse matrix multiplications; and the LIBXSMM generator can come over as a bit dated in that area. It usually compares well against LIBXSMM; but is a tiny bit slower than it for dense-dense matrix multiplications.

- Eigen: should work on all available architectures, but slower. Recommended, if you have trouble with the afore-mentioned code generators. Note that using Eigen does not result in any additional dependencies, since it is needed in SeisSol anyways.

- BLAS libraries (e.g. OpenBLAS, BLIS): while they work for our case, BLAS libraries are usually rather ill-suited for the small matrix multiplications. We recommend using either LIBXSMM and/or PSpaMM instead.

Installing LIBXSMM (CPU)
""""""""""""""""""""""""

.. code-block:: bash

   git clone --depth=1 --branch 1.17 https://github.com/libxsmm/libxsmm
   cd libxsmm
   make generator
   cp bin/libxsmm_gemm_generator $SEISSOL_PREFIX/bin/
   cd ..

Note that we recommend to use version 1.17; newer versions might not work with SeisSol.

.. _installing_pspamm:

Installing PSpaMM (CPU)
"""""""""""""""""""""""

PSpaMM is a Python package. CMake installs it into the virtual environment of the build if the Python it finds lacks it;
you may also install it yourself via pip:

.. code-block:: bash

   pip3 install git+https://github.com/SeisSol/PSpaMM.git

Usually PSpaMM is fast, but a bit slower than LIBXSMM for dense-dense matrix multiplications.
However, when using sparsity (which SeisSol uses in many places), PSpaMM is usually faster.

Mesh partitioning library (optional, recommended)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a good load balance on large clusters, SeisSol utilizes a mesh partitioning library during the startup of the simulation.
Currently, the software supports the following libraries:

-  ParMETIS (compile with ``IDXTYPEWIDTH=64``)

-  SCOTCH

-  ParHIP

The partitioning of SeisSol meshes with ParMETIS was tested in large simulations and is
generally recommended for academic users.
SCOTCH and ParHIP are free and open-source alternatives to ParMETIS and should be used by
users from industry or for-profit institutions (cf. `ParMETIS license <https://github.com/KarypisLab/ParMETIS/blob/main/LICENSE>`_).
A study comparing partition quality for SeisSol meshes can be found `here <https://home.in.tum.de/~schnelle/publications/bachelorsthesis-informatics-final.pdf>`_.

ParMETIS
""""""""

ParMETIS may be installed as follows:

.. code-block:: bash

  wget https://ftp.mcs.anl.gov/pub/pdetools/spack-pkgs/parmetis-4.0.3.tar.gz
  tar -xvf parmetis-4.0.3.tar.gz
  cd parmetis-4.0.3
  sed -i 's/IDXTYPEWIDTH 32/IDXTYPEWIDTH 64/g'  ./metis/include/metis.h
  make config cc=mpicc cxx=mpicxx prefix=$SEISSOL_PREFIX
  make install
  cp build/Linux-x86_64/libmetis/libmetis.a $SEISSOL_PREFIX/lib
  cp metis/include/metis.h $SEISSOL_PREFIX/include
  cd ..

Again, make sure to use the MPI compiler wrappers here, and adjust accordingly, as with the Hdf5 installation.

Also, make sure ``$SEISSOL_PREFIX/include`` contains ``metis.h`` and ``$SEISSOL_PREFIX/lib`` contains
``libmetis.a``. Otherwise, a compile error may come up.

Other functionalities (optional, recommended)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

ASAGI
"""""

ASAGI reads model parameters from grids, see :doc:`asagi`. To use it, set ``ASAGI=ON``.
Like :ref:`easi <installing_easi>`, SeisSol contains it as a submodule (``submodules/ASAGI``), and builds it if CMake does not find an installed one; ``ASAGI_SOURCE`` chooses between the two, as ``EASI_SOURCE`` does for easi.
It then reads netCDF-4 files with HDF5 (including the high-level library of HDF5, which is part of most installations).

An installed ASAGI needs an easi that is built with it. If only one of the two is installed, SeisSol builds what is missing; an ASAGI of its own always goes with an easi of its own.

netCDF
""""""

SeisSol does not need NetCDF: it reads netCDF-4 files, also those of finite sources in the NRF format (source type 42), with HDF5.
It is needed in two cases:

- if you use an installed ASAGI that cannot read files with HDF5 yet,
- if ASAGI is to read files in the older netCDF formats (netCDF classic, 64-bit offset); set ``ASAGI_NETCDF=ON`` for it. Alternatively, convert these files with ``nccopy -k nc4 old.nc new.nc``.

NetCDF has to support parallel I/O for this. If you do not have it installed (sometimes it comes bundled with HDF5), you may do so manually.

.. code-block:: bash

  wget https://downloads.unidata.ucar.edu/netcdf-c/4.8.1/netcdf-c-4.8.1.tar.gz
  tar -xaf netcdf-4.8.1.tar.gz
  cd netcdf-4.8.1
  CFLAGS="-fPIC ${CFLAGS}" CC=h5pcc ./configure --enable-shared=no --prefix=$SEISSOL_PREFIX --disable-dap
  #NOTE: Check for this line to make sure netCDF is built with parallel I/O:
  #"checking whether parallel I/O features are to be included... yes" This line comes at the very end (last 50 lines of configure run)!
  make -j8
  make install
  cd ..

Note that for ``h5pcc`` to exist, you need to have compiled Hdf5 with MPI support. Using ``h5cc`` will most likely not work.

Additional requirements for GPUs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For GPUs, we need to install a GPU code generator, of which there is the choice of three:

- TensorForge (recommended for NVIDIA and AMD GPUs)

- Tiny Tensor Compiler (recommended for Intel GPUs)

- GemmForge, ChainForge (legacy)

Once you have at least one of these code generators installed and ready,
you are set for compiling SeisSol with GPUs.

Installing TensorForge
""""""""""""""""""""""

A new code generator is TensorForge which works on NVIDIA, AMD, and Intel GPUs.

It is a Python package. CMake installs it into the virtual environment of a GPU build if the Python it finds lacks it;
you may also install it yourself by running

.. code-block:: bash

   pip3 install git+https://github.com/SeisSol/TensorForge.git

Installing Tiny Tensor Compiler
"""""""""""""""""""""""""""""""

A code generator for Intel GPUs (as e.g. used in SuperMUC-NG Phase 2).
Written by Intel, it is the recommended code generator for them.

To install it, follow the `instructions in its documentation <https://intel.github.io/tiny-tensor-compiler/manual/build.html>`_.

Installing GemmForge, ChainForge
""""""""""""""""""""""""""""""""

.. _gemmforge_installation:

The GPU code generators are called GemmForge and ChainForge.
They are Python packages. With ``DEVICE_CODEGEN=gemmforge-chainforge``, CMake installs them into the virtual environment of the build if the Python it finds lacks them;
you may also install them yourself with the following commands.

.. code-block:: bash

   pip3 install git+https://github.com/SeisSol/gemmforge.git
   pip3 install git+https://github.com/SeisSol/chainforge.git

Note that ChainForge is optional, but highly recommended for AMD and NVIDIA GPUs.
However, it does currently not support code generation to SYCL.

Installing SYCL (optional for AMD and NVIDIA GPUs)
""""""""""""""""""""""""""""""""""""""""""""""""""

SYCL is currently necessary for non-NVIDIA and non-AMD GPUs; but already included into your oneAPI (ICX/ICPX) installation
when compiling for Intel GPUs.

You can also use AdaptiveCpp as SYCL distribution instead for all architectures; replacing CUDA, HIP, or the oneAPI SYCL distribution.

Compiling SeisSol
-----------------

And with that, we're ready to compile SeisSol itself. For that, proceed to the next page
:ref:`Compiling SeisSol <build_seissol>`.

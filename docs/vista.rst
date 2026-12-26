..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Vista (TACC)
============

Vista is a system of the Texas Advanced Computing Center (TACC). Its GPU nodes (the partitions ``gh-dev`` and ``gh``)
are each an NVIDIA GH200 Grace Hopper superchip:

- 1× NVIDIA H100 GPU (``sm_90``) with 96 GB of memory,
- 1× NVIDIA Grace CPU with 72 Arm Neoverse V2 cores and about 120 GB of memory.

We run one MPI rank per node, on all 72 cores. The architecture settings for SeisSol are ``sm_90`` for the GPU and
``sve128`` for the CPU, with ``-mcpu=neoverse-v2`` as compiler flag.

These instructions were tested in December 2026 with SeisSol master.

Environment
~~~~~~~~~~~

The default modules of Vista are the NVIDIA HPC SDK 24.7 and Open MPI 5.0.5. We take GCC 14 with CUDA 13.3, and the
Open MPI and parallel HDF5 built for them. Put the following into a file, e.g. ``$SEISSOL_PREFIX/env.sh``, and source
it for building and in the job scripts:

.. code-block:: bash

    module reset
    module load gcc/14.2.0
    module load cuda/13.3
    module load openmpi/5.0.8
    module load phdf5/2.1.1
    module load python3/3.11.8

    export SEISSOL_PREFIX=<your-install-folder>
    # where CMake installs to by default (CMake 3.29 and newer)
    export CMAKE_INSTALL_PREFIX=$SEISSOL_PREFIX
    source $SEISSOL_PREFIX/bin/activate

    export LD_LIBRARY_PATH=$SEISSOL_PREFIX/lib:$SEISSOL_PREFIX/lib64:$LD_LIBRARY_PATH
    export CMAKE_PREFIX_PATH=$SEISSOL_PREFIX:$CMAKE_PREFIX_PATH
    export PKG_CONFIG_PATH=$SEISSOL_PREFIX/lib/pkgconfig:$PKG_CONFIG_PATH
    export CC=gcc CXX=g++ FC=gfortran

Not every combination that ``module spider`` offers works (as of December 2026): there is no ``phdf5/2.1.1`` for
``gcc/13.2.0``, and the Open MPI 5.0.9 and 5.0.11 modules of GCC 14 and 15 need a ``libhcoll`` that lies on no library
path, so that no program links against them.

The Python environment (once, before the first ``source``) holds the code generators, PSpaMM and TensorForge:

.. code-block:: bash

    python3 -m venv $SEISSOL_PREFIX
    source $SEISSOL_PREFIX/bin/activate
    pip install numpy pyyaml ninja
    pip install git+https://github.com/SeisSol/PSpaMM.git git+https://github.com/SeisSol/TensorForge.git

Libraries
~~~~~~~~~

What the modules do not provide: Eigen, ParMETIS (with 64-bit indices), yaml-cpp, NetCDF and ASAGI (for material
files in the NetCDF format), and easi (with ASAGI, and with the Lua of the system, which evaluates
``!FunctionMap``). The default CMake of Vista is version 4, which refuses projects that ask for a CMake older than
3.5, as ParMETIS does; ``CMAKE_POLICY_VERSION_MINIMUM`` lets it configure them anyway.

.. code-block:: bash

    export CMAKE_POLICY_VERSION_MINIMUM=3.5

    # Eigen 5.0.0 (headers only)
    wget https://gitlab.com/libeigen/eigen/-/archive/5.0.0/eigen-5.0.0.tar.gz
    tar -xf eigen-5.0.0.tar.gz
    cmake -S eigen-5.0.0 -B eigen-5.0.0/build -GNinja
    ninja -C eigen-5.0.0/build install

    # ParMETIS 4.0.3, with 64-bit indices
    wget https://deb.debian.org/debian/pool/non-free/p/parmetis/parmetis_4.0.3.orig.tar.gz
    tar -xf parmetis_4.0.3.orig.tar.gz
    cd parmetis-4.0.3
    sed -i 's/IDXTYPEWIDTH 32/IDXTYPEWIDTH 64/g' metis/include/metis.h
    make config cc=mpicc cxx=mpicxx prefix=$SEISSOL_PREFIX
    make install
    cp build/Linux-aarch64/libmetis/libmetis.a $SEISSOL_PREFIX/lib
    cp metis/include/metis.h $SEISSOL_PREFIX/include
    cd ..

    # yaml-cpp 0.9.0
    git clone --branch yaml-cpp-0.9.0 --depth 1 https://github.com/jbeder/yaml-cpp.git
    cmake -S yaml-cpp -B yaml-cpp/build -GNinja -DCMAKE_BUILD_TYPE=Release -DYAML_CPP_BUILD_TESTS=OFF
    ninja -C yaml-cpp/build install

    # NetCDF 4.10.1, on the parallel HDF5 of the modules (which CMake finds through CMAKE_PREFIX_PATH)
    wget -O netcdf-c-4.10.1.tar.gz https://github.com/Unidata/netcdf-c/archive/refs/tags/v4.10.1.tar.gz
    tar -xf netcdf-c-4.10.1.tar.gz
    cmake -S netcdf-c-4.10.1 -B netcdf-c-4.10.1/build -GNinja -DCMAKE_BUILD_TYPE=Release \
      -DNETCDF_ENABLE_DAP=OFF -DNETCDF_ENABLE_TESTS=OFF -DNETCDF_ENABLE_EXAMPLES=OFF
    ninja -C netcdf-c-4.10.1/build install

    # ASAGI
    git clone --recursive https://github.com/TUM-I5/ASAGI.git asagi
    cmake -S asagi -B asagi/build -GNinja -DCMAKE_BUILD_TYPE=Release -DSHARED_LIB=OFF -DSTATIC_LIB=ON -DTESTS=OFF
    ninja -C asagi/build install

    # easi
    git clone --recursive https://github.com/SeisSol/easi.git
    cmake -S easi -B easi/build -GNinja -DCMAKE_BUILD_TYPE=Release -DASAGI=ON -DLUA=ON -DIMPALAJIT=OFF -DEASICUBE=OFF
    ninja -C easi/build install

The autotools build of NetCDF (``./configure``) does not find the HDF5 of the modules, which set ``INCLUDE`` and
``LD_LIBRARY_PATH`` only, not the paths the compiler reads.

Compiling SeisSol
~~~~~~~~~~~~~~~~~

Build on a compute node, e.g. in a job of one node on ``gh-dev`` (see the partitions below) with ``ninja -j 72``; a
build of one configuration takes a few minutes.

.. code-block:: bash

    git clone --recursive https://github.com/SeisSol/SeisSol.git seissol
    cmake -S seissol -B seissol/build -GNinja -DCMAKE_BUILD_TYPE=Release \
      -DDEVICE_BACKEND=cuda -DDEVICE_ARCH=sm_90 -DCMAKE_CUDA_ARCHITECTURES=90 -DHOST_ARCH=sve128 \
      -DCMAKE_C_FLAGS=-mcpu=neoverse-v2 -DCMAKE_CXX_FLAGS=-mcpu=neoverse-v2 \
      "-DCONFIGS=elastic-o6-f32" -DASAGI=ON -DNETCDF=ON -DGRAPH_PARTITIONING_LIBS=parmetis -DNEW_BINARY_NAMING=ON
    ninja -C seissol/build -j 72

The build directory then holds ``seissol`` and ``seissol-launch``. For a fully coupled model with a water layer, build
the acoustic configuration next to the elastic one (``"-DCONFIGS=elastic-o6-f32;acoustic-o6-f32"``) and give the water
its own configuration with ``ConfigMap`` (see :ref:`several_configurations`).

``sm_90`` is the plain target of the H100. For its arch-specific target, ``sm_90a`` (see :doc:`build-archs`),
TensorForge may generate code for the tensor cores (``wgmma``), if its version knows that target: as of December
2026, its branch ``dev3`` does (``pip install git+https://github.com/SeisSol/TensorForge.git@dev3``), while its master
does not and stops the build. Configure with ``-DDEVICE_ARCH=sm_90a -DCMAKE_CUDA_ARCHITECTURES=90a`` then. By
default, ``dev3`` may choose arithmetic as accurate as 3xTF32; with ``TF_ACCURACY=ffma`` in the environment of the
build, it keeps to the accuracy of FFMA. We did not test ``sm_90a`` on Vista.

Running Jobs
~~~~~~~~~~~~

A job script for one rank per node. The rank holds all 72 cores, of which 71 run the OpenMP workers, and the last is
left to the threads that advance the communication and write the outputs. Vista hands out whole nodes, and its Slurm
schedules no GPUs: ``sbatch`` refuses ``--gpus-per-node``.

.. code-block:: bash

    #!/bin/bash
    #SBATCH -J seissol
    #SBATCH -A <your-project>
    #SBATCH -p gh
    #SBATCH -N <number-of-nodes>
    #SBATCH --ntasks-per-node=1
    #SBATCH -t 01:00:00

    source <your-install-folder>/env.sh

    export OMP_NUM_THREADS=71 OMP_PLACES="cores(71)" OMP_PROC_BIND=close
    # new requests for every halo exchange instead of persistent ones, for Open MPI (see the known issues)
    export SEISSOL_MPI_PERSISTENT=0

    # srun does not take the CPUs per task from the job script
    srun --ntasks-per-node=1 --cpus-per-task=72 ./seissol-launch ./seissol parameters.par

The partitions of the GH200 nodes, as of December 2026 (``sacctmgr show qos`` lists the limits of their QOS):

- ``gh-dev``: up to 8 nodes, 2 hours, one job per user; for tests and builds.
- ``gh``: up to 64 nodes per job.

``scripts/benchmark/machines/vista.yaml`` is the machine profile of the strong-scaling scripts
(:ref:`strong-scaling`) for Vista; it picks the partition by the size of a job.

Known issues
~~~~~~~~~~~~

- Open MPI 5.0 with UCX can lose the completion of a persistent request when another thread of the rank drives MPI
  at the same time, e.g. the thread of the asynchronous output (``SEISSOL_ASYNC_MODE=THREAD`` or ``NODE``) while it
  writes with MPI-IO; we found that on Horizon (see :doc:`horizon`), with Open MPI 5.0.11. The halo exchange then waits
  for that request forever, until the timeout of its clusters ends the run. ``SEISSOL_MPI_PERSISTENT=0`` (as in the
  job script above) makes SeisSol take new requests for every exchange instead.
- On several nodes of the partition ``gg`` (two Grace CPUs per node, no GPU), some of our runs with Open MPI 5.0.8 ended
  at a synchronization point, where all ranks exchange the degrees of freedom of their ghost cells at once, with
  ``Local length error`` from UCX. With ``export UCX_RNDV_SCHEME=put_zcopy`` in the job script, none did.
- TACC's ``sbatch`` checks the allocation before it submits: a project whose balance is negative cannot submit jobs.
  ``/usr/local/etc/taccinfo`` shows the balance.

..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Horizon (TACC)
==============

Horizon is a GPU system of the Texas Advanced Computing Center (TACC). Its GPU nodes consist of:

- 4× NVIDIA B200 GPUs (``sm_100``),
- 2× NVIDIA Grace CPUs with 72 Arm Neoverse V2 cores each, and about 950 GB of memory.

We run one MPI rank per GPU, i.e. four per node, each with 36 of the 144 cores. The architecture settings for
SeisSol are ``sm_100`` for the GPU and ``sve128`` for the CPU, with ``-mcpu=grace`` as compiler flag.

These instructions were tested in December 2026 with SeisSol master.

Environment
~~~~~~~~~~~

The login nodes give a user only one core: build in a job (see below).
The default modules of Horizon are the NVIDIA HPC SDK 26.9 with CUDA 13.3 and Open MPI 5.0.11. We take GCC 16 with
the parallel HDF5 and the Open MPI of its modules, which brings the CUDA 13.3 of the HPC SDK along, and compile SeisSol
and all libraries below with it. The ``nvcc`` of CUDA 13.3 takes host compilers up to GCC 15 only; the flag
``-allow-unsupported-compiler`` lifts that check, and ``NVCC_APPEND_FLAGS`` adds it to every call of ``nvcc``. Put the
following into a file, e.g. ``$SEISSOL_PREFIX/env.sh``, and source it for building and in the job scripts:

.. code-block:: bash

    module reset
    # in this order: the GCC module replaces the HPC SDK, and loads HDF5 and Open MPI again for GCC 16
    module load phdf5/2.1.1
    module load nvidia/26.9
    module load gcc/16.2

    export SEISSOL_PREFIX=<your-install-folder>
    # where CMake installs to by default (CMake 3.29 and newer)
    export CMAKE_INSTALL_PREFIX=$SEISSOL_PREFIX
    source $SEISSOL_PREFIX/bin/activate

    export LD_LIBRARY_PATH=$SEISSOL_PREFIX/lib:$SEISSOL_PREFIX/lib64:$LD_LIBRARY_PATH
    export CMAKE_PREFIX_PATH=$SEISSOL_PREFIX:$CMAKE_PREFIX_PATH
    export PKG_CONFIG_PATH=$SEISSOL_PREFIX/lib/pkgconfig:$PKG_CONFIG_PATH
    export CC=gcc CXX=g++ FC=gfortran
    # nvcc 13.3 checks for a GCC of version 15 or older
    export NVCC_APPEND_FLAGS=-allow-unsupported-compiler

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
``!FunctionMap``). The default CMake of Horizon is version 4, which refuses projects that ask for a CMake older than
3.5, as ParMETIS does; ``CMAKE_POLICY_VERSION_MINIMUM`` lets it configure them anyway. yaml-cpp needs to be 0.9.0 or
newer: 0.8.0 lacks an include that GCC 16 requires.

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

Compiling SeisSol
~~~~~~~~~~~~~~~~~

Build on a compute node, e.g. in a job of one node on ``gpu-dev`` (see the partitions below) with ``ninja -j 120``; a
build of two configurations takes about 15 minutes.

.. code-block:: bash

    git clone --recursive https://github.com/SeisSol/SeisSol.git seissol
    cmake -S seissol -B seissol/build -GNinja -DCMAKE_BUILD_TYPE=Release \
      -DDEVICE_BACKEND=cuda -DDEVICE_ARCH=sm_100 -DCMAKE_CUDA_ARCHITECTURES=100 -DHOST_ARCH=sve128 \
      -DCMAKE_C_FLAGS=-mcpu=grace -DCMAKE_CXX_FLAGS=-mcpu=grace -DCMAKE_CUDA_FLAGS=-mcpu=grace \
      "-DCONFIGS=elastic-o6-f32" -DASAGI=ON -DNETCDF=ON -DGRAPH_PARTITIONING_LIBS=parmetis -DNEW_BINARY_NAMING=ON
    ninja -C seissol/build -j 120

The build directory then holds ``seissol`` and ``seissol-launch``. For a fully coupled model with a water layer, build
the acoustic configuration next to the elastic one (``"-DCONFIGS=elastic-o6-f32;acoustic-o6-f32"``) and give the water
its own configuration with ``ConfigMap`` (see :ref:`several_configurations`).

``sm_100`` is the plain target of the B200. For its arch-specific target, ``sm_100a`` (see :doc:`build-archs`),
TensorForge may generate code for the tensor cores (``tcgen05``), if its version knows that target: as of December
2026, its branch ``dev3`` does (``pip install git+https://github.com/SeisSol/TensorForge.git@dev3``), while its master
does not and stops the build. Configure with ``-DDEVICE_ARCH=sm_100a -DCMAKE_CUDA_ARCHITECTURES=100a`` then. By
default, ``dev3`` may choose arithmetic as accurate as 3xTF32; with ``TF_ACCURACY=ffma`` in the environment of the
build, it keeps to the accuracy of FFMA, with which we verified it.

The HPC SDK also brings NCCL and NVSHMEM, for the transfer modes of the halo exchange other than the default (see
:ref:`gpu-env`): add ``-DCCL=ON -DSHMEM=ON`` with
``-DNCCL_INCLUDE_DIRS=$NV/comm_libs/13.3/nccl/include -DNCCL_LIBRARIES=$NV/comm_libs/13.3/nccl/lib/libnccl.so``
and ``-DNVSHMEM_DIR=$NV/comm_libs/13.3/nvshmem/lib/cmake/nvshmem``, where ``NV=/home1/apps/nvidia/Linux_aarch64/26.9``.

Running Jobs
~~~~~~~~~~~~

A job script for four ranks per node, one per GPU. ``seissol-launch`` gives each rank the GPU of its local rank; each
rank holds 36 cores, of which 35 run the OpenMP workers, and the last is left to the threads that advance the
communication and write the outputs.

.. code-block:: bash

    #!/bin/bash
    #SBATCH -J seissol
    #SBATCH -A <your-project>
    #SBATCH -p gpu
    #SBATCH -N <number-of-nodes>
    #SBATCH --ntasks-per-node=4
    #SBATCH --cpus-per-task=36
    #SBATCH --gpus-per-node=4
    #SBATCH --exclusive
    #SBATCH -t 01:00:00

    source <your-install-folder>/env.sh

    export OMP_NUM_THREADS=35 OMP_PLACES="cores(35)" OMP_PROC_BIND=close
    # new requests for every halo exchange instead of persistent ones, for Open MPI (see the known issues)
    export SEISSOL_MPI_PERSISTENT=0

    # srun does not take the CPUs per task from the job script
    srun --ntasks-per-node=4 --cpus-per-task=36 ./seissol-launch ./seissol parameters.par

With ``mpirun`` instead of ``srun``, the wrapper takes the local rank from Open MPI (``OMPI_COMM_WORLD_LOCAL_RANK``);
a wrapper of your own has to do the same, as ``SLURM_LOCALID`` then does not tell the ranks of a node apart, and all
of them would end up on the first GPU.

The partitions, as of December 2026 (``sacctmgr show qos`` lists the limits of their QOS):

- ``gpu-dev``: up to 8 nodes, 2 hours, one running job per user; for tests and builds.
- ``gpu``: up to 64 nodes per job, and 96 per user.
- ``gpu-large``: up to 256 nodes per job, one running job per user.

``scripts/benchmark/machines/horizon.yaml`` is the machine profile of the strong-scaling scripts
(:ref:`strong-scaling`) for Horizon; it picks the partition by the size of a job.

Output
~~~~~~

``/scratch`` is a network file system (NFS). Write the wavefield and surface outputs in the binary format
(``xdmfWriterBackend = 'posix'``) rather than in HDF5, which waits in collective operations for every dataset and
flushes the file after every step: with its surface output, a run of 100 nodes (518 million cells) took about twice
as long in HDF5 as in the binary format. With ``SEISSOL_ASYNC_MODE=NODE``, one rank of every node writes the output of
its node while the time stepping goes on (see :ref:`asynchronous-output`).

TACC's Open MPI module sets ``OMPI_MCA_io=^ompio``: MPI-IO goes through ROMIO, so settings of Open MPI's own MPI-IO
(ompio, e.g. ``OMPI_MCA_fcoll``) have no effect.

Known issues
~~~~~~~~~~~~

- Open MPI 5.0 with UCX (Open MPI 5.0.11 and UCX 1.22, as of December 2026) can lose the completion of a persistent
  request when another thread of the rank drives MPI at the same time, e.g. the thread of the asynchronous output
  (``SEISSOL_ASYNC_MODE=THREAD`` or ``NODE``) while it writes with MPI-IO. The halo exchange then waits for that
  request forever, until the timeout of its clusters ends the run. ``SEISSOL_MPI_PERSISTENT=0`` (as in the job script
  above) makes SeisSol take new requests for every exchange instead, which cost nothing measurable in our runs.

- Now and then, a run dies at its start with ``ibv_reg_mr(...) failed: Connection timed out`` from UCX, followed by
  ``ucx send failed``, on different nodes from time to time and in any transfer mode. In November 2026, this happened
  in about a third of our jobs of 128 nodes. Submit the job again.
- TACC's ``sbatch`` checks the allocation before it submits: a project whose balance is negative cannot submit jobs.
  ``/usr/local/etc/taccinfo`` shows the balance.

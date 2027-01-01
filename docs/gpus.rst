..
  SPDX-FileCopyrightText: 2021 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

SeisSol with GPUs
=======================================


General
~~~~~~~

.. _gpu_process_pinning:

The current GPU version of SeisSol targets the latest NVIDIA, AMD, and Intel graphics cards. Therefore, you
need to have at least CUDA 12.2 (with TensorForge: 12.4) or ROCm 6.3 installed in your environment. Moreover, for the best performance, make sure
that your installed MPI implementation is GPU-aware. If you are unsure, consult the documentation of the cluster you are using.

You can also utilize `UCX communication layer
<https://github.com/openucx/ucx>`_ if you need to manually configure CUDA-Aware MPI for a cluster or your local server
with an open-source MPI implementation e.g., OpenMPI.

GPU version of SeisSol follows *single rank/single GPU* strategy. Therefore,
if you want to run SeisSol on **M** nodes where each node is equipped with **N** GPUs then
make sure that you launch SeisSol with **M x N** MPI processes.

To achieve the most efficient CPU-to-GPU communication and vice versa you have
to pin your MPI processes to CPU cores which are the closest to the target
GPUs. This problem is also known as GPU affinity. Latest versions of workload
managers (e.g. SLURM) are aware of this problem and try to provide an
automatic, GPU-aware process pinning. Consider the following SLURM options:

- ``--ntasks-per-gpu``
- ``--gpu-bind``

You can also enforce good GPU affinity with rankfiles if your GPU cluster or local server
does not use a workload manager but is equipped with multiple GPUs per node.

Supported SeisSol features
~~~~~~~~~~~~~~~~~~~~~~~~~~

The SeisSol GPU version supports everything the SeisSol CPU version supports.

In some cases, the features are still considered "beta" due to limited testing so far;
see the following list:

- acoustic, elastic (isotropic, anisotropic), visco-elastic, and poroelastic wave propagation models (all stable)
- elastic-acoustic interaction (stable)
- fused simulations (beta)
- kinematic point sources (stable)
- dynamic rupture (stable; except TP in beta)
- off-fault plasticity (stable)

Time clustering
~~~~~~~~~~~~~~~

Local time-stepping poses additional challenges on GPUs compared on CPUs:
a time cluster that carries little work does not become cheap in proportion, because a launch costs
roughly the same regardless of how many elements it touches, and because a small cluster never
saturates the device. While these effects are also already visible on CPUs; they do not carry such a large effect.
The cost model that SeisSol uses to pick a clustering can be told about both effects through
*LtsCostLaunch* and *LtsCostFill*; see :ref:`the section on choosing the ladder automatically
<lts_lattice_search>`.
Both count in cells for each rank, and default to zero, which reproduces the CPU-oriented update
counting, so they have to be measured and set explicitly for the clustering to reflect GPU behavior.

Compilation
~~~~~~~~~~~

To start off, make sure that you already have GPU code generator installed on your system.
If you don't have then follow this :ref:`link <gemmforge_installation>`.

After that, get the latest version of SeisSol

.. code-block:: bash

   git clone --recurse-submodules https://github.com/SeisSol/SeisSol.git seissol-gpu

Compile SeisSol with (e.g.)

.. code-block:: bash

    mkdir -p seissol-gpu/build && cd seissol-gpu/build
    cmake -DDEVICE_BACKEND=cuda -DDEVICE_ARCH=sm_70 -DHOST_ARCH=skx \
    -DCMAKE_BUILD_TYPE=Release -DPRECISION=double ..
    make -j

The following CMake option can be useful to improve performance:

* ``USE_GRAPH_CAPTURING``: enables CUDA, HIP, or SYCL (oneAPI) graphs. These are used to speed up the kernel execution for wave propagation equations.

.. _gpu-env:

Execution
~~~~~~~~~

The launching process of the GPU version of SeisSol is similar as the one of the CPU version.

.. code-block:: bash

    mpirun -n <M x N> ./SeisSol_dsm70_cuda_* ./parameters.par

The following device-specific environment variable is supported right now:

- ``SEISSOL_USM``

- ``SEISSOL_USM_MPI``

- ``SEISSOL_L2_COMPRESS``

- ``SEISSOL_TRANSFER_MODE``

- ``SEISSOL_DEVICE_LOOP_STATISTICS``

- ``SEISSOL_KEEP_DERIVATIVES``

- ``SEISSOL_NEIGHBOR_INTEGRALS``

``SEISSOL_USM`` specifies if the data buffers are allocated using unified/managed (i.e. CPU-accessible) memory,
or GPU memory. It is off by default, also on systems whose GPU shares its memory with the CPU,
like the Grace Hopper and Grace Blackwell Superchips, or APUs like the MI300A:
the host then keeps a copy of the data, into which the outputs copy what they read, while the GPU works on its own.
On an APU, these copies take memory from the same pool as the GPU; ``SEISSOL_USM=1`` saves that memory.
With the outputs on a thread of their own, the data that changes keeps a copy for the host with ``SEISSOL_USM=1``
as well (see :ref:`gpu-time-stepping`).

``SEISSOL_USM_MPI`` specifies the allocation mode for the buffers that are also used for MPI transfer; off by default as well.
These are the time integrals and derivatives of the cells at the boundary of the partition and of their copies from the
neighboring processes; those of the other cells follow ``SEISSOL_USM``.
E.g. some MPI implementations, even if GPU-aware, will treat unified/managed memory buffers are CPU buffers
otherwise.

``SEISSOL_L2_COMPRESS`` enables L2 compression on those GPUs and frameworks where it is available.
Currently, that is only CUDA; we recommend to check the respective guides for availability
(generally, Hopper or newer should always support it; and Ampere slightly restricted).
Disabled by default, and currently requires ``SEISSOL_USM=0`` and ``SEISSOL_USM_MPI=0``.

``SEISSOL_DEVICE_LOOP_STATISTICS`` decides which work enqueued on the GPU gets timed: the loops of the clusters
for the loop statistics of the run summary (see :ref:`run-summary`), and the replays of super-timesteps, all for
the activity of the device (see :ref:`activity`). A pair of events goes around each piece of work on its stream (with
CUDA and HIP, but with HSA queues only with ``DEVICE_HSA_QUEUE_TIMING=1``, see :ref:`gpu-time-stepping`; with SYCL, by global timestamps of the device where SYCL runs on Level Zero and the Device library has
found Level Zero at build time, else where it is built with ``ENABLE_PROFILING_MARKERS=ON`` or the device has
profiling tags, as Intel GPUs with oneAPI; otherwise, the time of the kernels is not known, and the summary says so).
The two events around a loop take the GPU a few microseconds, as long as some of the loops of small clusters themselves.
Where a cluster with few cells and a small time step holds up the others, timing all loops makes the run slower. So there are three settings:

* ``sample``, the default: the GPU times the loops that take 500 µs or more on average, and those of the clusters with a time step of at
  least 16 steps of the smallest time cluster. It times the others only in windows of 16 such steps, one window out of 16 (or of
  fewer in short epochs), and at the start and the end of an epoch. The loops outside of the windows count for the statistics with the
  mean time of those inside, and the activity of the device is estimated from the windows. The run summary says which share of the
  loops got timed.
* ``all``: the GPU times each loop. It does so as well while a trace gets recorded (see :ref:`trace`), and next to recorded
  super-timesteps (``SEISSOL_SUPERSTEP_GRAPHS``, see :ref:`gpu-time-stepping`).
* ``0``: it times nothing, and the work on the GPU is left out of the statistics.

``SEISSOL_KEEP_DERIVATIVES`` decides which cells write out the time derivatives that the predictor computes. Few of these
derivatives are read afterwards: those of the cells with a neighbor of a smaller time step, at a fault, or at a free surface
with gravity (see :ref:`face-traces`). The kernel can keep those of the other cells for itself, which spares the memory
their traffic; where a layer has cells of both kinds, that takes a launch of its own. The setting is the number of such cells
of a layer from which on they get it: a number for all configurations, by default ``0``, i.e. in all layers; ``off`` for never,
so that all cells write their derivatives; or ``auto`` for a measurement before the mesh is read. There, the proxy times the
local kernels (the predictor, the volume and the local flux) of 32768 cells for each configuration, once with all of them
writing their derivatives and once with all of them keeping them, and those of 64 cells for the time of a launch; the median
over the ranks counts. The cells get a launch if they save four times what it takes; and no layer keeps derivatives if the
kernel that does is not the faster one. The log reports the outcome. The two kernels may round differently. With ``0`` and with
``off``, the choice for a cell is the same on any number of processes (unlike that of ``SEISSOL_NEIGHBOR_INTEGRALS`` below); with
other numbers, it depends on the size of its layer, so the results may change by rounding with the number of processes. A small
layer in which cells keep their derivatives takes a kernel for each output of its faces, instead of one for all of them (see
:ref:`face-traces`).

What there is to gain depends on the bandwidth of the memory. In single precision, an earthquake on a vertical fault (TPV104,
in eight time clusters) took 5 percent less time than with ``off`` on an RTX A5000, 5 percent (order 6) and 8 percent
(order 4) less on a Data Center GPU Max 1550 of Intel, 11 and 8 percent less on an RTX 5070 Laptop GPU, and 14 and 24 percent
less on a GH200. A part of the bay of Palu with its ocean (5.6 million cells in several orders) took 11 percent less on a
GH200, and about as much less on four B200. Without the launches for less than 4096 cells, the four B200 took another 0.5 to
0.8 percent less time; in the earthquake, that made no difference. Nobody has measured it on GPUs of AMD yet. It needs
TensorForge, and the elastic, the acoustic, or the anisotropic medium.

``SEISSOL_NEIGHBOR_INTEGRALS`` decides which cells take the traces of their faces from the time integrals of the cell and of
its neighbors, instead of from what the neighbors wrote for that (see :ref:`face-traces`). A cell can do so if each of its
faces has a neighbor of the same configuration on the same process, which takes at most four steps of the cell at once, or is
free or absorbs the waves; so not at a fault or at a surface with gravity. And a cell whose neighbors all do so need not write
its traces. Where the time step changes, the cells keep their time integral summed over the steps of one neighbor, or over
each of the steps of another one, as well, in the memory of the GPU. The setting is the number of such cells of a layer from
which on they do: a number, ``off`` for never, or ``auto`` (the default) for more than 16384 of them on the GPUs where this
kernel is known to be faster, and never on others. These are NVIDIA's Hopper and Blackwell server GPUs (``sm_90`` and
``sm_100``), and Intel's Data Center GPU Max (``pvc``) for up to order 4 in single precision. A layer with fewer cells than
that leaves nothing for neighbors with another time step, which then read traces. It needs TensorForge, the Bernstein basis
(``BASIS=bernstein``), a medium other than the poroelastic one, with one material per cell, at least order 3, a single
simulation (no fused ones), and scratch memory for each layer, as concurrent clusters have it (see
:ref:`gpu-time-stepping`); and it excludes ``SEISSOL_JOIN_STEPS``.
The log says how many cells take part. The results change by rounding, and then also with the number of processes.

``SEISSOL_TRANSFER_MODE`` (or its alias ``SEISSOL_PREFERRED_MPI_DATA_TRANSFER_MODE``)
specifies how to exchange GPU buffers between processes.
The default value is ``direct`` which copies the data out of the GPU buffers directly.
In contrast, the ``host`` value means that the data will be copied to/from the host memory
before/after each send/receive operation.
That is especially useful, since some MPI implementations are not GPU-aware and do not support direct point-to-point
communication on device buffers.
As a (subpar) alternative, you can also try using ``SEISSOL_USM_MPI=1`` and ``direct`` to utilize unified/managed memory.

See :ref:`gpu-time-stepping` for the other ways of running the time stepping on GPUs.

.. figure:: figures/gpu-comm-layer-data-flow.png
   :alt: Data Flow Diagram
   :width: 10.0cm
   :align: center

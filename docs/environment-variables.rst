..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _env_vars:

Environment variables
=====================

SeisSol can be tuned with several environment variables.

Configuration
-------------

An executable can hold several configurations (see ``EXTRA_CONFIGS`` in the build parameters). ``SEISSOL_CONFIGURATION`` chooses the one a run computes in, by its name, e.g. ``SEISSOL_CONFIGURATION=elastic-o4-f32``, for a parameter file that does not name one with ``Configuration`` in its ``equations`` section; a configuration named there takes precedence. Without either, a run takes the first configuration built. So a parameter file written for an executable of a single configuration runs unchanged in an executable of several. The proxy takes the configuration of ``SEISSOL_CONFIGURATION`` as well, unless ``--config`` gives one.

Run ID
------

Every run has an ID, a UUID, which the log prints at the start (``Run ID: ...``) and which every
file the run writes carries: the CSV tables in a ``runId`` column, the HDF5 files as an attribute
``runId`` of their root group, and the text files of the receivers and fault receivers in a line
``# run-id`` of their header. By default, a run takes a new random one. ``SEISSOL_RUN_ID`` gives
one instead, so that whoever starts a run, e.g. a script running a series of them, knows its ID
beforehand; the value has to be a UUID in its canonical form, e.g.
``SEISSOL_RUN_ID=123e4567-e89b-42d3-a456-426614174000``.

Communication thread
--------------------

By default, any SeisSol run with more than one MPI rank will use a communication thread to advance the MPI progress engine,
except in builds for GPUs with the host actor (on by default, see :ref:`gpu-time-stepping`): there, the thread that enqueues
the work of the GPU tests the exchanges as it goes along, which was faster.
For the communication thread, it is required to leave at least one thread vacant in your OpenMP thread placing map, cf. the SuperMUC-NG example below.

If you do not want to use a communication thread, you may set ``SEISSOL_COMMTHREAD=0`` to make SeisSol poll the progress from time to time;
``SEISSOL_COMMTHREAD=1`` starts one also in builds for GPUs with the host actor.

Task graph on the host
----------------------

By default, every loop over the cells or faces of a cluster is a parallel region of its own, split
among the OpenMP threads evenly; the clusters take their steps one after the other, and all threads
wait at the end of each loop. With ``SEISSOL_HOST_TASK_GRAPH=1``, the main thread decides the steps
of the clusters up to the next synchronization point instead, in one parallel region, and turns the
work of each step into a task, which runs as soon as the work it depends on is done: so the steps of
different clusters run at the same time, and the threads that are done with one loop go on with the
next one. The loops become tasks of ``SEISSOL_HOST_TASK_SIZE`` cells or faces each (32 by default).
The main thread stays at most ``SEISSOL_HOST_ACTION_LIMIT`` steps of the clusters ahead of their work
(256 by default; 0 for no limit): meanwhile, it takes tasks itself. Without a limit, it would decide
all steps up to the next synchronization point first, which costs memory and time with long
intervals between synchronization points.
The halo exchange becomes part of the task graph as well: a send starts once the copy layer is
complete, and the work that reads the ghost layer waits for the data, without the main thread waiting
for either. That pays off the more, the more threads a rank has and the more unevenly they are fast
(e.g. on processors with cores of different kinds); with few threads per rank, it changes little.

The task graph needs tasks with dependencies on lists of a length known at run time, detached tasks,
``taskloop`` and ``masked`` (OpenMP 5.1), which the build tests the compiler for: e.g. GCC 13, Clang
19 and ICX have them, NVHPC does not. It is not available in builds for a device. With it, a
communication thread (see above) starts and tests the exchanges in the task graph; with
``SEISSOL_COMMTHREAD=0``, the main thread does so between the tasks it takes, which may be faster
where the communication thread shares its core or cache with the workers. That works with the OpenMP
runtimes of LLVM and Intel only: others (e.g. that of GCC) may wait for a task of an exchange where
the main thread creates it, so a thread of its own polls the exchanges there in any case. With a
single thread per rank, the OpenMP runtimes of LLVM and Intel lose count of the tasks of the halo
exchange (LLVM 23 as well), and a run could abort or hang: SeisSol keeps the static schedule there.
The times of the loops in the summary of the run overlap each other in a task graph. The watchdog
(see below) also watches the work done of each cluster then, and at a stall reports the exchanges of
the task graph in flight.

Watchdog
--------

A thread of its own watches the progress of a run, also where the main thread cannot report any
more, e.g. when it waits for the GPU while the GPU waits for work that never comes. If none of the clusters makes progress for
``SEISSOL_WATCHDOG_TIMEOUT`` seconds while the run takes its steps (900 by default), it reports the
phase of the run, the times of the clusters (also those the GPU has reached), and the clusters
report their state from the threads they act on, the halo clusters with the messages in flight
(with MPI, the rank, the tag and the size of each). Then the run aborts, unless
``SEISSOL_WATCHDOG_ABORT=0``. If anything else takes that long, e.g. the outputs at a
synchronization point (a large checkpoint, or the last writes at the end), it reports that as well,
but the run goes on: writing much data may well take that long. The clusters themselves report after
the same time without progress.
``SEISSOL_WATCHDOG=0`` turns it off.

.. _floating-point-exceptions:

Floating-point exceptions
-------------------------

``SEISSOL_FLOATING_POINT_EXCEPTION=1`` stops a run on the CPU at the first operation that is invalid (e.g. 0/0), divides by
zero, overflows or underflows, so that a debugger or the core dump shows where a NaN or an infinity comes from (see also :ref:`inf-nan`). It takes the
GNU C library and a CPU that can trap on such operations: those with x86 can, many with ARM and those with RISC-V cannot.

Test of the halo exchange
-------------------------

Before the time stepping, SeisSol tests the halo exchange, through the transfer mode of the run
(see ``SEISSOL_TRANSFER_MODE`` in :ref:`gpu-env`): each copy region gets values that tell the
sending rank, the tag of the region and the position in it, one exchange in each direction moves
them, and each ghost region then has to hold the values of its sender. If a ghost region received
wrong data, each rank concerned names its first such region and position, and the run aborts. A
crash in the library of the exchange, e.g. of an MPI that cannot read device memory, comes right
after the line that announces the test, instead of somewhere in the time stepping. If the exchange
does not complete within ``SEISSOL_WATCHDOG_TIMEOUT`` seconds (and the watchdog is on), the ranks
report the messages still in flight, and the run aborts, unless ``SEISSOL_WATCHDOG_ABORT=0``.
Afterwards, the halo regions are zero again, as before the test. The test costs about one exchange of
the halo, on GPUs plus a few copies of it between the host and the device; ``SEISSOL_HALO_CHECK=0``
turns it off.

Load balancing
--------------

When running with multiple ranks, SeisSol will estimate the node-level performance, enabling better load balancing.
For that, it runs the so-called "Mini SeisSol" benchmark. As its name already hints, it simulates a small test workload on each node;
thus estimating the performance of all nodes relative to each other. The number of elements per node assigned during the partitioning will be resized according to these values.
On GPUs, it runs the kernels for half a second before it times 100 steps of them: a GPU that has been idle raises its clocks only under load, within some hundred milliseconds, and a few steps measure how fast it does that rather than how fast it computes.
There, it takes as many of its 50000 cells as fit into an eighth of the memory of the GPU, as do the other measurements below: several ranks may share a GPU.

As a result, the partitioning of runs may become non-deterministic, and the initialization procedure may take a little longer, especially when running only on a single node with multiple ranks.
To disable it, set ``SEISSOL_MINISEISSOL=0``.

In a run with several configurations (see :ref:`several_configurations`), a cell costs according to its configuration. With multiple ranks, Mini SeisSol then also times the time, local and neighbor kernels of each configuration of the run on every rank, and takes the median of the ranks for the cost of a cell of each configuration relative to one of the configuration of the run. The partitioning and the LTS clustering weight each cell with it. Without the measurement (on a single rank, or with ``SEISSOL_MINISEISSOL=0``), the relative cost comes from the hardware FLOPs of the kernels, weighted with the size of a real (4 bytes in single precision, 8 in double precision); that estimate sees nothing of the machine.

With ``SEISSOL_MINISEISSOL_DR=1``, Mini SeisSol also determines what a face of dynamic rupture costs the two cells at it, in place of ``vertexWeightDynamicRupture``: each cell carries half of the loop of the fault faces with the friction law of the run (the space-time interpolation, the friction law and what follows it) and what the face adds to its own correction, relative to a cell of the configuration of the run, for each configuration with dynamic rupture. It times these loops on as many faces as a large cluster has, so that the weight is the cost per face; the log also reports what a step of a small cluster of faces costs on top of that, which no weight per face can carry. Measured on every rank, the median of the ranks counts, even with a single rank; with ``SEISSOL_MINISEISSOL=0``, the weight comes from the FLOPs of the kernels, which leave out the friction law. Friction laws without a benchmark in the proxy (see :ref:`proxy-friction-laws` in the documentation of the proxy) keep ``vertexWeightDynamicRupture``.

The two measurements can be switched one by one; each follows ``SEISSOL_MINISEISSOL`` unless set itself. ``SEISSOL_MINISEISSOL_NODES=0`` gives all ranks the same weight in the partitioning, and ``SEISSOL_MINISEISSOL_CONFIGS=0`` takes the relative cost of the configurations from the FLOPs. The measurement of the configurations times the time, local and neighbor kernels only, without plasticity and dynamic rupture; where those add to the cells of one configuration more than to those of another (e.g. plasticity in elastic cells next to acoustic water), the estimate from the FLOPs may balance the ranks better.

.. _partition-steps:

Steps of small time clusters
----------------------------

The partitioning weighs the cells by what they compute, and with that, it counts how often each time
cluster steps. Every step of a layer of a time cluster costs a rank a fixed time on top of that,
though, however few cells it has there (see `Copy and interior layers`_). In a run with local time
stepping, the smallest time cluster often holds a few thousand cells only, but takes the most steps.
The partitioner spreads these cells over all ranks around them: each of these ranks then pays for all
steps of the smallest cluster, and exchanges data with its neighbors in every one of them. With many
ranks on GPUs, this chain of small steps can take longer than all the work on the other cells. Two
settings change the partition accordingly:

- ``SEISSOL_SMALLEST_CLUSTER_RANKS=<n>`` reserves ``n`` ranks for the smallest time cluster: they
  compute its cells and the ones around them, and nothing else, while the partitioner divides all
  other cells among the other ranks. The smallest cluster then never waits for the cells of another
  rank. The cells of the smallest cluster that touch each other always go to the same rank, those with
  faces of dynamic rupture to as few ranks as possible. With ``auto``, SeisSol estimates for each
  number of ranks up to a quarter of all how long the slowest rank takes, and reserves as few as
  possible without that becoming more than 5 % longer than at best; none at all, if even a quarter of
  the ranks had more cells to compute than the others. By default (``0``), no rank is reserved.
- ``SEISSOL_PARTITION_LEVELING=<n>`` moves layers of cells between neighboring ranks after the
  partitioning, in up to ``n`` rounds, until all ranks have about the same to compute, including the
  fixed costs of their steps. Cells only move to a rank that has others of their time cluster and
  configuration already. The default is ``20`` with reserved ranks, and ``0`` (off) otherwise.

Both need to know what a step of a layer costs besides its cells. With several ranks, SeisSol measures
it before the partitioning, with the proxy, for the configuration of the run. On GPUs, it takes a bit
more than a quarter of that, as several layers compute at the same time in a simulation.
``SEISSOL_PARTITION_STEP_COST=<c>`` sets it instead, as the number of cells of the configuration of
the run that take as long as the fixed part (on a B200 GPU, about 1100 cells of order 6 in single
precision). The log reports the reserved ranks, and how much more than the mean the rank with the
most work has before and after each round.

The settings pay off with local time stepping on many GPUs, where the smallest cluster has only a
small part of all updates; the fewer cells a rank has, the more. On CPUs, the fixed cost of a step is
small, and so is the gain. They have no effect on a single rank, and none next to costs that were
measured in a previous run. Reserving a rank too many leaves it partly idle; too few of them
become the slowest ranks of the run.

Copy and interior layers
------------------------

Each time cluster of a rank keeps its cells in two layers, which step as clusters of their own (see
:ref:`gpu-time-stepping`): the copy layer, whose cells other ranks need, and the interior layer.
The copy layer predicts first, so that its halo goes out early; its correction then waits for the
halo of the other ranks. The interior layer needs no cells of other ranks: it predicts and corrects
while the halo travels (on GPUs, the work of the two layers may also run side by side). Every layer
costs a fixed amount per step, though, on top of its cells: on GPUs, its kernel launches, and the
part of the device that a layer of few cells leaves idle; on CPUs, the start of its parallel loops,
and the threads that a layer of few cells leaves idle. Where a cluster holds few cells on a rank,
that fixed part can outweigh what the overlap gains.

``SEISSOL_ICCOMBINE=<n>`` moves the interior cells of each cluster into its copy layer where the two
layers hold fewer than ``n`` cells together: the cluster then computes all its cells in one go, and
its interior no longer overlaps the halo exchange. A number applies to the layers of all
configurations. By default (``0``), nothing is combined. The log reports how many clusters were
combined.

``SEISSOL_ICCOMBINE=auto`` decides cluster by cluster, from what a layer and the halo exchange take
on the machine. With :math:`T(n)` the time of a step of a layer of :math:`n` cells, :math:`c` and
:math:`i` the cells of the copy and the interior layer, and :math:`t_h` the time the halo takes to
arrive, a step of a cluster takes about :math:`T(c) + \max(t_h, T(i))` with two layers, and
:math:`T(c + i) + t_h` with one. So a cluster combines its layers where

.. math::

   T(c) + T(i) - T(c + i) > t_h + 0.05 \, T(c + i),

where one layer saves more per step than the halo takes; never where its interior layer takes less
time than the halo, which it then hides behind anyway. The margin of 5 % of a step keeps the choice
from following the noise of the measurements: the time of a size varies by a few percent from one
measurement to the next, and the saving is the difference of three such times, which matters for
large layers. Both sides are measured before the time stepping:

- :math:`T`: the proxy times a step of the time, local and neighbor kernels of a layer with 8 cells
  and twice as many each time, up to 16384 (on GPUs, as many of them as fit into an eighth of the
  memory) or until a step takes longer than 20 ms, for each configuration of the run on its own (a
  cell of a lower order costs less). Every rank measures on its device, or with its threads in
  builds without one; the median over the ranks counts, linear between the sizes and beyond them.
  That takes a few seconds per configuration.
- :math:`t_h`: each rank sends a small and a large message (8 bytes and 1 MiB, in host memory) to all
  the ranks it shares a halo with, at once, which gives the latency and the bandwidth from each of
  them. The halo of a cluster takes as long as its slowest neighbor rank needs for the ghost cells
  it sends to the cluster, with the trace of their time integral on one face (some send the traces on
  several faces, or those of the derivatives, which are larger).

The rule looks at each cluster on its own. While a cluster waits for its halo, the other clusters of
the rank can compute, which makes the overlap worth less than the rule assumes; on GPUs whose runtime
runs the clusters concurrently (``SEISSOL_CONCURRENT_CLUSTERS``, on by default), the fixed parts of
small layers partly overlap, which makes combining gain less. Each rank decides for its own clusters;
the halo stays the same either way. On CPUs, the fixed part of a layer is small, the more so the
fewer threads a rank has, and a cell of a large layer can cost more than one of a small layer (its
data no longer fits into the caches): there, ``auto`` combines small clusters at most. With a task
graph on the host (``SEISSOL_HOST_TASK_GRAPH=1``), ``auto`` combines nothing: the steps of the
layers overlap there anyway, and their loops do not wait for each other.

The log reports per time cluster on how many ranks its layers were combined, of those where its
interior layer has cells; the run summary (see :ref:`run-summary`) has the same under ``layers``,
with ``auto`` also the measured times of a layer and the times of the halo.

The fault faces of a cluster are combined the other way round: the faces of the copy layer, which
read ghost cells, join those of the interior layer, which then wait for the halo as well. By default,
they follow the cells: the faces of a cluster are combined exactly where its cells are, since then the
interior cells wait for the halo anyway. ``SEISSOL_ICCOMBINE_DR=<n>`` instead combines the faces of
each cluster that holds fewer than ``n`` fault faces in its two layers, independent of the cells
(``0`` combines none). Combining the faces alone makes the interior cells wait for the halo through
the faces they share with the copy faces, so it rarely pays off.

Energy
------

SeisSol counts the energy of the nodes of a run where they have sensors that can be read (see :ref:`run-energy`). With
``SEISSOL_ENERGY=0``, it does not look for them, and loads none of the management libraries of the GPU vendors.

Persistent MPI operations
-------------------------

Since SeisSol has a static communication pattern which means, we issue the same MPI transfer requests.
Thus, we use persistent MPI communication which may reduce communication latency.

To disable persistent communication, set ``SEISSOL_MPI_PERSISTENT=0``. Then, SeisSol will use ``MPI_Isend`` and ``MPI_Irecv`` instead. To explicitly enable the persistent communication, set ``SEISSOL_MPI_PERSISTENT=1``. Right now, it is enabled by default.

Cell order
----------

By default, the cells of every interior layer of a rank are stored along a Morton curve of their centroids, so that the neighbors of a cell lie close to it in memory; the kernels that read the neighbors' data then reuse more of their caches. The copy and ghost layers of the halo exchange keep their order. With ``SEISSOL_CELL_ORDER=file``, the interior layers keep the mesh's order as well, which is the order of the mesh file within a partition. Every cell computes the same in either order; only sums over cells, such as the energy output, may differ in their last digits.

GPU-Specific Environment Variables
----------------------------------

GPU-specific environment variables are listed on its :ref:`own page <gpu-env>`.

Output
------

* ``SEISSOL_IO_VERTEXFILTER``: whether the coinciding points of an order 0
  output (that is, one written without ``wavefieldvtkorder``, ``surfacevtkorder``
  or ``vtkorder``) are merged into one. On by default; the merging happens
  within a rank, so points on a partition boundary stay duplicated. Also
  accepted under its previous name ``SEISSOL_VERTEXFILTER``.
* ``SEISSOL_IO_META_BLOCK_SIZE``: the size, in bytes, of the blocks the metadata
  of an HDF5 output file is gathered into. Unset, HDF5 keeps its own small
  default. A large value, e.g. ``1048576`` as the previous writer had, keeps the
  many small metadata writes of a file together on a parallel file system, but
  every file then holds at least one such block in full, used or not -- most of
  a file of a few receivers.
* ``SEISSOL_IO_FLUSH``: whether an output file written at every step (a time
  series, the data of an Xdmf output) is flushed after each step. On by default,
  so that the output up to the last step is complete on disk should a run end
  early. A flush syncs the file on every rank, which a parallel file system may
  take its time over with thousands of ranks; turned off, the file is complete
  once the simulation ends.
* ``SEISSOL_IO_BINARY_COLLECTIVE``: whether the ranks write the data of a binary
  output file (the data of an Xdmf output in binary format, a CSV table)
  together, with collective MPI-IO (``on``), or every rank its part by itself
  (``off``). Together, MPI-IO may gather the data of many ranks into few large
  writes, which a parallel file system with stripes rewards; but every write
  waits for the slowest rank then, and while a slow or unevenly loaded file
  system such as NFS takes its time, that slows down a run whose time steps wait
  for one another across the ranks. ``auto``, the default, writes every part by
  itself where the output lies on NFS (as Linux tells by the file system of its
  directory) and together elsewhere; the log says which. Either way, the data of
  an Xdmf output keeps its place in the file from one step to the next, so the
  ranks agree on where it goes once, at the start of the first step, before
  they write any of it, and keep its files open until the end; written part by
  part, the later steps take no collective operation at all.

Two further variables are, for historic reasons, named ``XDMFWRITER``; they are
also accepted with a ``SEISSOL_IO_`` prefix, which is the name to use:

* ``XDMFWRITER_ALIGNMENT``: how far the bulk data of an output is aligned in an
  HDF5 file (in the flat binary files of an Xdmf output, the steps follow each
  other without gaps). A bulk
  write straddling a stripe boundary makes more than one storage
  target take part in a single write, which serializes them; what the right
  value is depends on the file system, so there is no default.
* ``XDMFWRITER_BLOCK_SIZE``: no longer read. The previous writer gathered the data
  of an output into blocks of this size before writing them; the MPI-IO hints for
  collective buffering below (``cb_nodes``, ``cb_buffer_size``) take its place.

The MPI-IO hints the output passes through are read the same way, under the
names ROMIO understands and with an ``MPIO_`` in front, so
``SEISSOL_IO_MPIO_ROMIO_DS_WRITE`` sets ``romio_ds_write``. Recognized are
``ind_rd_buffer_size``, ``ind_wr_buffer_size``, ``romio_ds_read``,
``romio_ds_write``, ``cb_buffer_size``, ``cb_nodes``, ``romio_cb_read``,
``romio_cb_write``, ``striping_factor`` and ``striping_unit``. Which of them
help is again a property of the file system. The log lists the ones that are
set at the start of the run.

.. _asynchronous-output:

Asynchronous output
~~~~~~~~~~~~~~~~~~~

The output is written by the `ASYNC <https://github.com/TUM-I5/ASYNC>`__
library, which takes it off the path of the computation. Its settings are read
with a ``SEISSOL_ASYNC_`` prefix; the plain ``ASYNC_`` names are still read as
well, but deprecated. The log says at the start which mode a run uses.

* ``SEISSOL_ASYNC_MODE``: how the output is written.

  * ``SYNC`` (the default): right away, on the rank that computes.
  * ``THREAD``: by a thread of every rank, on the CPUs its OpenMP workers leave
    free.
  * ``NODE``: by one rank of every node, which collects the output of all ranks
    of its node and writes it for them. That rank computes as well; its threads
    for the output go to the CPUs its OpenMP workers leave free. The ranks of a
    node hand their output over in shared memory, so it costs them a single
    copy, and the files see one writer per node rather than one per rank. The
    ranks of a node have to be numbered one after another, which a block-wise
    placement of the ranks does. ``MPI`` is accepted as a deprecated name for it.
  * ``AUTO``: ``SYNC`` unless every rank leaves CPUs free for the threads of the
    output, as it does for a communication thread; otherwise ``NODE`` where
    several ranks share a node and are numbered one after another, and
    ``THREAD`` where not.

* ``SEISSOL_ASYNC_EXECUTORS_PER_NODE``: in ``NODE`` mode, how many ranks of a
  node collect its output, each for a part of its ranks (default 1).
* ``SEISSOL_ASYNC_GROUP_NODES``: in ``NODE`` mode, how many whole nodes share
  the ranks that collect their output (default 1); the other nodes send it to
  them, one rank each.
* ``SEISSOL_ASYNC_MAX_GROUP_RANKS``: in ``NODE`` mode, the most ranks one rank
  collects the output of (default: no limit).
* ``SEISSOL_ASYNC_BUFFER_ALIGNMENT``: the alignment of the buffers the output is
  collected in, in bytes, e.g. the stripe size of the file system.

The `README <https://github.com/TUM-I5/ASYNC>`__ of ASYNC describes the rest of
its settings.

.. _optimal_environment_variables_on_supermuc_ng:

Optimal environment variables on SuperMUC-NG
--------------------------------------------

On SuperMUC-NG, we recommend using SeisSol with async output in thread mode.
Also, we recommend using hyperthreading capabilities (that is, using 96 CPUs instead of 48. 2 threads out of 96 are used as communication threads).
Here are some proposed environment variables to be added before invoking SeisSol in your batch file:

.. code:: bash

   export MP_SINGLE_THREAD=no
   unset KMP_AFFINITY
   export OMP_NUM_THREADS=94
   export OMP_PLACES="cores(47)"

   export XDMFWRITER_ALIGNMENT=8388608
   export XDMFWRITER_BLOCK_SIZE=8388608
   export SC_CHECKPOINT_ALIGNMENT=8388608
   export SEISSOL_CHECKPOINT_ALIGNMENT=8388608
   export SEISSOL_CHECKPOINT_DIRECT=1

   export SEISSOL_ASYNC_MODE=THREAD
   export SEISSOL_ASYNC_BUFFER_ALIGNMENT=8388608

A complete batch script for SuperMUC-NG can be found in the chapter about :ref:`SuperMUC-NG <running_seissol_on_supermuc>`.

In previous versions of SeisSol, you had to explicitly compile the software with ``-DCOMMTHREAD=ON``. That is not necessary anymore, as
any configuration with more than one MPI rank uses the communication thread by default.

..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Performance measurement
=======================

Simulation time
---------------

At the end of the simulation, SeisSol prints its time in the lines starting with "Simulation time (total):",
"Simulation time (compute):" and "Simulation time (blocking IO):", each as the mean over the ranks with their range;
the line "Time spent in simulation:", just before "Simulation done.", gives nearly the same total once more.
The compute time is the time spent advancing the clusters, waiting for other ranks included; the blocking IO time is
the time the output took on the main thread.

The "total time spent in compute kernels" denotes the time in which all CPUs execute some function to advance the computation of the solution.
In particular, it excludes the time spent with MPI communication.
On GPUs, it is the time in which the GPU executes the loops of the clusters, timed by events on their streams
(see ``SEISSOL_DEVICE_LOOP_STATISTICS`` in :ref:`gpu-env`). The loops of clusters that run concurrently overlap in it,
as do those of a task graph on the CPU; the steps replayed from a recording of super-timesteps do not count.
Where the device does not time its work (HSA queues without ``DEVICE_HSA_QUEUE_TIMING=1``, see
:ref:`gpu-time-stepping`), or its loops are not timed (``SEISSOL_DEVICE_LOOP_STATISTICS=0``), the
time of the kernels is not known: SeisSol says so instead of printing it, and the run summary leaves out the kernel times, the load
imbalance and the compute time outside of the kernels.

.. _run-summary:

Run summary
-----------

What the log says about a run, its performance included, SeisSol also writes for programs to read, next to the
output (``OutputFile`` is the prefix):

* ``<prefix>-summary.json``, the run summary.
* ``<prefix>-epochs.csv``, a row per simulation epoch, i.e. per stretch of simulated time between two synchronization
  points (the times outputs are written at): its simulated time span, its wall time (minimum, mean and maximum over the
  ranks), its compute and blocking IO time (mean and maximum), then, for every counter of the run (see
  :ref:`run-counters`), first its rate in the epoch (e.g. ``hardwareFlopPerSecond``), then what it counted in the epoch
  (e.g. ``hardwareFlop``), both summed over the ranks (a counter that counted nothing in an epoch has ``nan`` there),
  and how busy the threads and the device were (see :ref:`activity`): the share of the time the threads spent in
  loops (``threadLoopsMean``, ``threadLoopsMin``), and on GPUs the shares of the time of the device in which it
  computed (``deviceComputingMean``, ``deviceComputingMin``), exchanged the halo (``deviceExchangesMean``) and was idle
  (``deviceIdleMean``, ``deviceIdleMax``); ``nan`` without times of the device.
* ``<prefix>-ranks.csv``, a row per rank, written at the end of the run: the values of the rank that the summary gives
  the statistics of over the ranks (see below).
* ``<prefix>-log.jsonl``, the log of rank 0 as JSON Lines, an object per message, appended to: its ``time`` (ISO 8601,
  UTC), ``level``, ``rank`` and the ``run`` ID; the ``message``; its ``template``, the message with each value
  replaced by ``{}``, which is the same for every message of a kind; its ``arguments``, the values in the order of the
  ``{}``; ``fields``, the values the code gives a name; and the ``source`` in the code (``file``, ``line``,
  ``function``). The messages from before the file is opened, those on the parameters among them, come first; a fatal
  error or a crash is the last line.
* ``<prefix>-rank<N>-failure.json``, written only by a rank other than 0 that a fatal error or a crash ends, since such
  a rank does not reach the summary: its ``schema`` (``seissol-rank-failure/1``), ``rank``, the ``runId``, the
  ``stage`` and the ``error``, as in the summary. A request to stop writes none: it reaches every rank, at the time
  limit of a job as after a failure on another rank (with Open MPI's ``mpirun``), so the files name only the ranks
  where a failure started. Rank 0 writes none either; its failure is in the summary. A reader matches the ``runId``
  against the summary's, as a file from an earlier run of the same prefix is not removed.
* ``<prefix>-trace.json``, with ``SEISSOL_TRACE=1``: a timeline of the time stepping (see :ref:`trace`).

An epoch ends at every synchronization point, i.e. wherever an output is due. A run without outputs, such as a
benchmark, has a single epoch, and reports how fast it goes at its end only. ``EpochInterval`` in the ``output``
section adds synchronization points that write nothing, at its multiples: then an epoch is that long at most, and the
log, the summary and the epoch table follow the run as it goes; the first epochs, which include the warm-up, can be
told from the rest. Each synchronization point waits for all clusters to reach it, and copies the solution to the
host in GPU builds, so that it should not come more often than needed.

Rank 0 writes the summary when the run starts, at every stage of the initialization, every ten seconds or so during
the simulation, and at its end, each time replacing the file at once, so that a reader always finds a complete file.
``status`` is ``completed`` once the run has ended as planned, and ``failed`` once a fatal error or a crash on rank 0
has ended it: then ``error`` gives the ``message`` and the ``time``, for an error its ``source`` in the code
(``file``, ``line``, ``function``), for a crash the ``signal`` (``SIGSEGV``, ``SIGBUS``, ``SIGFPE``, ``SIGILL`` or
``SIGABRT``) and the ``address`` of the fault or the ``sender``, the process that sent the signal, if there is one. It
is ``terminated`` once a request to stop (``SIGTERM`` from a job scheduler at the time limit or on cancellation,
``SIGINT`` on Ctrl-C, ``SIGHUP`` when the terminal closes) has reached rank 0: then ``terminatedBy`` gives the same,
with the ``signal``. A run that ended without a signal that rank 0 can catch, e.g. by ``SIGKILL`` from the
out-of-memory killer or by the loss of its node, leaves ``running``. In each case, ``stage`` says how far it got
(``init``, ``init.mesh``, ``init.layout``, ``init.model``, ``init.sideConditions``, ``init.io``, ``simulation``;
``finished`` at the end).

A crash, i.e. one of these signals or an exception that nothing caught, is reported as a fatal error is: on the console
of its rank, with the backtrace, and on rank 0 in the log; then it ends all ranks, as a fatal error does. A request to
stop is reported as a warning, without a backtrace, on the console of rank 0 and in the log, and ends each rank it
reaches. Note that with Open MPI's ``mpirun``, a rank that ends because another rank failed receives ``SIGTERM`` as
well, the same as from a scheduler, so ``terminated`` on rank 0 can also stand for a failure on another rank; the exit
code of the launcher tells the two apart. On Windows, SeisSol catches none of these signals: there, a crash or a request
to stop leaves ``running``, while a fatal error and an exception that nothing caught end the run as ``failed``, as
elsewhere.

Times are in seconds, timesteps and simulated times in simulated seconds. Where a value differs between the ranks, the
summary gives its statistics over them, an object with ``min``, ``max``, ``mean``, ``median``, ``std`` and ``sum``. The
members of the summary are:

.. list-table::
   :header-rows: 1

   * - Member
     - Content
   * - ``schema``
     - the format, ``seissol-run-summary/1``
   * - ``runId``, ``status``, ``stage``, ``started``, ``updated``
     - the ID of the run (see :ref:`env_vars`), how far it got, and when (UTC)
   * - ``error``
     - what ended a failed run (see above)
   * - ``build``
     - version, commit, host and device architecture, compiler, build type and the configurations built
   * - ``parallel``
     - ranks, nodes, ranks per node, threads per rank, the MPI library, whether a communication thread runs, the
       ASYNC mode
   * - ``environment``
     - the environment variables of SeisSol, OpenMP, MPI, ASYNC, the device runtimes and the job scheduler
   * - ``invocation``
     - executable, parameter file, working directory, the ``--set`` overrides and the checkpoint the run started from
   * - ``configurations``
     - the configurations the run computes in
   * - ``simulations``
     - the simulations of the run (``count``), the simulations a cell fuses (``fused``), and the copies of the cells
       that hold them (``copies``); every copy of a cell counts as a cell of its own in the layers, the clusters and
       the cell updates
   * - ``mesh``
     - cells, copy cells, ghost cells, fault faces and neighbor ranks (the ranks it exchanges cells with) per rank; a
       fault face between two ranks counts on both, which both compute it
   * - ``lts``
     - the clusters: timestep, update factor, cells and dynamic rupture faces each, and, at the end, the updates of
       their cells (``cellUpdates``), of the further copies of their copy cells (``duplicateCellUpdates``) and of
       their dynamic rupture faces (``dynamicRuptureFaceUpdates``); the smallest
       cell timestep before and after the wiggle factor; and how many times fewer cell updates elementwise and
       clustered LTS take in theory than global time stepping does (``theoreticalSpeedup``)
   * - ``layers``
     - the copy and interior layers (see :ref:`env_vars`): the setting of ``SEISSOL_ICCOMBINE`` (``combine``)
       and, where it combines, per time cluster the copy layers of all ranks whose interior layer has cells
       (``withInterior``) and how many of them took these (``combined``); with ``auto``, also the times of a
       step of a layer per configuration (``layerCost``: ``cells`` and ``time`` per size), and per rank the
       latency of its slowest neighbor rank (``neighborLatency``) and the longest halo of its clusters
       (``haloTime``)
   * - ``time``
     - ``init``: reading the mesh (``meshRead``), setting it up (``mesh``, which includes reading it), laying out the
       cells (``layout``), setting up the model (``model``), the side conditions (``sideConditions``) and the output
       (``io``), and the whole initialization (``total``); ``simulation``: the initial output (``initialIo``), the time
       up to the last epoch (``elapsed``), ``total``, ``compute`` and ``io`` as in the log, and the compute time outside
       of the compute kernels (``outsideKernels``): the waiting for other clusters and ranks, and the communication
       and scheduling on the main thread
   * - ``simulation``
     - start and end time, the time reached, the share of the simulation done, the number of epochs, whether it
       was aborted (e.g. by an energy criterion), and the cell updates, duplicate cell updates and dynamic rupture
       face updates of the whole run
   * - ``faults``
     - with dynamic rupture: per simulation, the width of the cohesive zone (``cohesiveZone``: ``width`` in m and in
       ``faces`` of the faults, each its ``median`` and the ``narrow`` one that 5 % of the ruptured ``area`` do not
       exceed, the area of the faces that are too large for it (``coarseArea``), and the size of those that would do on
       95 % of the area (``sufficientSize``)), and the same for the zone that SeisSol has expected at the start of the
       run, over the area that can rupture (``expectedCohesiveZone``), see :ref:`cohesive-zone`; and with a
       rate-and-state law, how often the friction solve has not converged (``unconverged``: for the ``slipRates`` and
       the ``states``, and at how many ``points`` of how many ``faces``)
   * - ``kernels``
     - the time in the compute kernels per rank (``total``), the load imbalance (one minus mean over maximum), per
       region its time per rank, iterations, samples, the ``regression`` of the time of its loops over their
       iterations (what a loop takes at all (``constant``) and what per iteration (``perElement``), each with its
       standard error (``constantError``, ``perElementError``); only where the loops differ in their size) and its
       throughput while it runs (``throughput``: hardware FLOP/s and kernel bytes/s per rank), and how busy the
       threads and the device were over the run (``activity``, see :ref:`activity`)
   * - ``performance``
     - hardware and non-zero FLOP and kernel bytes, in total, per second and per category, and the cell updates per
       second (``cellUpdatesPerSecond``); where all nodes measure the energy, the energy of the epochs (``energy``),
       which counters it is (``energyBasis``: ``nodeEnergy`` where all nodes count it, else the sum of what all of
       them count of their CPUs, memory and GPUs, such as ``cpuEnergy+deviceEnergy``, see :ref:`run-energy`), and the
       cell updates and FLOP per joule (``cellUpdatesPerJoule``, ``hardwareFlopPerJoule``, ``nonzeroFlopPerJoule``)
   * - ``energy``
     - whether the energy is measured (``enabled``), and for each part of a node that is (``parts``: ``node``,
       ``cpu``, ``memory``, ``accelerators``, ``devices``) its counter, its sources, the number of nodes that measure
       it and their sensors per node, and for the GPUs the sum of their power limits per node; the power cap of the
       nodes (``nodePowerCap``); and what the energy counters counted over the whole run (``run``), see
       :ref:`run-energy`
   * - ``stages``
     - per stage of the run (``init``, ``init.mesh``, ..., ``simulation``): its wall time on rank 0 (``wallTime``),
       and the energy the nodes took in it and its mean power, under the names of the energy counters and of their
       rates
   * - ``memory``
     - per rank, in bytes: the peak of the host memory (``hostPeak``) and, in GPU builds, the device memory occupied,
       the unified memory occupied and the device capacity (``device``); once after the initialization
       (``afterInit``) and once at the end (``atEnd``)
   * - ``files``
     - the files that the run has written so far, each with its ``path``, the ``output`` it belongs to and its
       ``format``, see :ref:`run_files`

The table of the ranks has a column ``rank``, its ``host`` and its rank on the node (``localRank``), and then, in the
order the run gets them: ``initMeshRead``, ``initMesh``, ``cells``, ``copyCells``, ``ghostCells``, ``faultFaces``,
``neighborRanks``, ``initLayout``, ``initModel``, ``initSideConditions``, ``initIo``, ``initTotal``,
``hostMemoryAfterInit``, ``simulationInitialIo``, ``simulationTotal``, ``simulationCompute``, ``simulationIo``,
``kernels`` (the time in the compute kernels), ``outsideKernels``, on GPUs with times of the device the shares of the
time of the device over the run in which it computed (``deviceComputing``) and was idle (``deviceIdle``, see
:ref:`activity`; with concurrent clusters, the kernels overlap, so these tell which ranks waited for others where
``kernels`` does not), ``cellUpdates``, ``duplicateCellUpdates``,
``dynamicRuptureFaceUpdates`` and ``hostMemoryAtEnd``; in GPU builds, ``deviceMemoryAfterInit`` and ``deviceMemoryAtEnd`` (the device memory occupied)
as well; where the energy is measured, the energy counters (``nodeEnergy``, ...) over the whole run, on the first rank
of each node, and ``nan`` on the others. ``initMeshRead`` is there for PUML meshes only. The last column is ``runId``.

.. _run-counters:

Counters
--------

The work a run does and what it costs, SeisSol counts in counters: quantities that only grow, read on every rank at
the end of every epoch, and summed over the ranks. Their names are those of the columns of the epoch table:

.. list-table::
   :header-rows: 1

   * - Counter
     - Rate
     - Content
   * - ``hardwareFlop``, ``nonzeroFlop``
     - ``hardwareFlopPerSecond``, ``nonzeroFlopPerSecond``
     - the FLOP of the kernels (see below)
   * - ``kernelBytes``
     - ``kernelBytesPerSecond``
     - the bytes the kernels read and write (see below)
   * - ``cellUpdates``, ``duplicateCellUpdates``, ``dynamicRuptureFaceUpdates``
     - ``cellUpdatesPerSecond``, ``duplicateCellUpdatesPerSecond``, ``dynamicRuptureFaceUpdatesPerSecond``
     - the updates of the cells, of the further copies of copy cells and of the dynamic rupture faces (see
       :ref:`cell-updates`)
   * - ``nodeEnergy``, ``cpuEnergy``, ``memoryEnergy``, ``acceleratorEnergy``, ``deviceEnergy``
     - ``nodePower``, ``cpuPower``, ``memoryPower``, ``acceleratorPower``, ``devicePower``
     - the energy of the nodes and of their parts, in joules, and its power, in watts, where the nodes measure it
       (see :ref:`run-energy`)

The rate of a counter is, on every rank, what it counted over the time it took the rank, summed over the ranks: the
sum of what the ranks achieved at once. A counter of a node is read by one rank of the node, and is summed over the
nodes.

.. _activity:

Activity of the threads and the device
--------------------------------------

At the end of each epoch and of the run, SeisSol prints how busy the threads and the device were. The threads count the
time they spend in the loops over the cells or faces (on GPUs, the log gives it only where they ran any loops); the rest
of their time, they do other work, e.g. the main thread drives the clusters, or they wait, e.g. at the end of a loop for
the slowest thread, or for the halo exchange. A task graph on the host (``SEISSOL_HOST_TASK_GRAPH``, see
:ref:`env_vars`) fills that time with the work of other clusters.

On GPUs, the loops of the clusters and the replays of recorded super-timesteps get timed by events, from where each
can start to where it has run. So the device time of the epoch splits into the time the device computed (in loops or
replays) and was idle, e.g. waiting for the host to enqueue its work, or for other processes. See ``SEISSOL_DEVICE_LOOP_STATISTICS`` in :ref:`gpu-env` for the timing on the device.

The log at the end of the run also gives the device time of the replays, and the throughput of each
loop while it runs: its hardware FLOP/s and kernel bytes/s, from the counted FLOP over its time. The throughput is not
known where some steps ran in replays of super-timesteps.

.. _trace:

Timeline of the run
-------------------

With ``SEISSOL_TRACE=1``, SeisSol records what each rank does during the time stepping, and writes it at the end into
``<prefix>-trace.json``, in the trace event format of Chrome, which e.g. Perfetto (https://ui.perfetto.dev) and
``chrome://tracing`` show. Each rank is a process there, with tracks of its own:

* the host threads: the predictions and corrections of the clusters (e.g. ``compute-copy-2: predict``) on the thread
  that decides them, and the ranges of the loops over the cells or faces (e.g. ``computeLocalIntegration``) on the
  threads that run them; with a task graph on the host, also the work of each step as a task (``...: work``);
* on GPUs, a track per device stream with the loops of its clusters, and the replays of super-timesteps, from where
  each could start to where it has run (with
  ``SEISSOL_DEVICE_LOOP_STATISTICS``, see :ref:`gpu-env`; CUDA and HIP);
* the sends and receives of the halo exchange, from their start to their completion, a track for each direction of each
  pair of clusters; also each message on a track of its own
  (``mpi receive from rank <peer> tag <tag>``, ``mpi send to rank ...``), until the rank saw it complete, which tells
  the peer whose message came last;
* ``time stepping``, with the epochs.

The ranks share the origin of the time up to the skew of a barrier; the times of the device are those of its events,
placed by an event at the start of each epoch. A trace grows quickly: ``SEISSOL_TRACE_START`` and
``SEISSOL_TRACE_DURATION`` choose a window, in seconds since the start of the time stepping (by default, all of it), and
a rank records at most ``SEISSOL_TRACE_SPANS`` spans (a million by default, about 100 MB of the file), and warns at the
end if it reached that. On many ranks, ``SEISSOL_TRACE_RANKS`` chooses the ranks that record, as a list of ranks,
ranges and strides, e.g. ``0,17,100-103,%256`` (every 256th rank from 0 on); the others only name themselves in the
file. Recording costs two readings of the clock per span; without ``SEISSOL_TRACE``, nothing but a
check.

With ``SEISSOL_TRACE_KERNELS=1`` as well, the device puts each of its kernels and waits into the trace, on a track for
each of its queues (``device queue <n>``), from when it started to when it ended; only HIP with HSA queues
(``SEISSOL_HSA_QUEUES``, see :ref:`gpu-time-stepping`) can do that so far. It gives each kernel and wait a signal that
takes its times, which costs the device a little for each kernel.
With ``DEVICE_HSA_QUEUE_DAG_LOG=<prefix>`` too, the Device library writes what the streams do while the kernels get
traced into ``<prefix>-<rank>.txt`` (the rank from ``SLURM_PROCID``, ``PMI_RANK`` or ``OMPI_COMM_WORLD_RANK``): the work
of each stream (kernels, graphs with the level of each kernel, copies, host functions), when the host enqueued it, the
events the streams record and wait for, and when each kernel ran, with the names of the streams of the clusters; enough
for the dependencies of all work and a schedule of it over the queues (the format: ``Trace.h`` of the HSA queues in the
Device library).

.. _cell-updates:

Cell updates
------------

A cell update is one timestep of one cell: what the solver does for every cell, whatever the order, the equations or
the machine. At the end of the simulation, SeisSol prints how many it did, over all ranks, and how many per second of
the total simulation time (on the slowest rank); the run summary has them per cluster as well. Unlike FLOP/s, cell
updates per second compare across orders and equations, and across machines whose kernels differ: a run that takes
fewer, or cheaper, operations per cell update is faster, though not more FLOP/s. They are the same for any number of
ranks. A copy cell, which borders other ranks, is stored and computed once per neighbor it sends to, and its further
copies are counted apart, as duplicate cell updates: work that the partition adds, which grows with the ranks. A
dynamic rupture face update is the same for a face of the fault; a face between two ranks is computed by both, and it
counts on both.

The theoretical speedup that SeisSol prints after the clustering ("Theoretical speedup to GTS:") compares the cell
updates that elementwise and clustered local time stepping take with those of global time stepping, where every cell
takes the smallest timestep: over a stretch of simulated time, a cell takes one update per its timestep, so the
speedup is the number of cells over the smallest timestep, divided by the sum over all cells of one over their
timestep. Clustered LTS takes more updates than elementwise LTS, for a cluster rounds the timesteps of its cells down
to its own; and what a run achieves stays below the clustered speedup, for the clusters wait for each other.

FLOP/s counter
--------------

SeisSol outputs two FLOP and FLOP/s numbers:

* Non-zero FLOP (NZ-FLOP, and NZ-FLOP/s) denote the number of FLOP done towards computing the solution. That is, the number of additions and multiplications while considering the à priori-known sparsity patterns of all involved matrices (thus, e.g. multiplying by a diagonal matrix will be counted as much as a vector product). Note that the degrees of freedom are always assumed to be fully dense.
* Hardware FLOP (HW-FLOP, and HW-FLOP/s) denote the amount of FLOP actually calculated by the CPU. That is, every time we issue an instruction to add or multiply two values, we add a FLOP to the HW-FLOP counter.

Thus, the NZ-FLOP bounded from above by the HW-FLOP. In fact, we could write the HW-FLOP as sum of the NZ-FLOP and the zero-FLOP, i.e. operations where one of the operands is known to be 0 before running the simulation.
This is mostly due to two reasons:

* We do not use the sparsity pattern of a matrix, even though we know it in advance. That can be the case if approximating the sparse matrix by a dense matrix can be implemented more efficiently in hardware by a code generator. Where that may be necessary if usually determined by running an auto tuner (i.e. SeisSol Proxy). By the approximation as a dense matrix, we include some operations where we know one of the operands is to be zero; thus we know the result in advance—therefore these operations are included in the HW-FLOP, but not the NZ-FLOP.
* Padding a matrix, e.g. to match the size of the underlying SIMD registers. The additional values are known to be zero; thus they are only included into the HW-FLOP, not the NZ-FLOP.

From the latter point, it follows that only the HW-FLOP depend on the underlying hardware. To note, both the HW-FLOP and the NZ-FLOP depend on the scenario and the equation system to be solved.

On a GPU, the HW-FLOP and the kernel bytes are those of the device kernels where the device code generator reports the arithmetic it emits, which TensorForge does. Gemmforge and chainforge report none, so a build with them counts those of the host kernels instead, which say nothing about what the GPU carries out. The run summary says which it counts in ``hardwareFlopOf`` of its ``performance`` section (``device-kernels`` or ``host-kernels``), as does the log at the end of a run with a device code generator that reports none. The NZ-FLOP are those of the host kernels in every build: the device kernels count them in the layout their code generator chose, and builds with different code generators would otherwise differ in how much useful work they did.

During the simulation, we print both HW-FLOP/s and NZ-FLOP/s at synchronization points. After the simulation has finished, we print both the cumulative HW-GFLOP and the NZ-GFLOP, as well as
HW-GLOP/s and NZ-GFLOP/s.

Note that the Dynamic Rupture friction law computation or the Point Sources both are *not* counted into the HW-/NZ-FLOP numbers at the moment; only the matrix operations do (as used, e.g., during the ADER computation).

Kernel Memory Throughput (B/s)
------------------------------

SeisSol outputs one throughput estimation number, namely the kernel memory throughput.

It consists of all non-constant data that is read and written by a kernel;
regardless of where the data resides in memory. As such, it is supposed
to only be an over-estimation over the L2 and main memory bandwidth values.

Constant matrices are assumed to be loaded once at the first kernel launch,
and reside near the compute units (i.e. in L1 or L0, depending on the nomenclature)
during all following executions — thus they are not counted in here.

Due to the structure of SeisSol, the kernel memory throughput will work better for GPUs
than CPUs: on the GPUs (and not on CPUs), a loop over all elements corresponds to a single kernel.
As such, the kernel memory throughput should lie somewhere between L2 and main memory bandwidth
for most kernels.

Performance
-----------

One important value which we usually publish in our papers is the
performance in "TFLOP/s per node" (formerly "GFLOP/s per node"). It comes in the flavor of our two metrics introduced in the previous section:

.. math::

    \text{HW-TFLOP/s per node }= \frac{\text{HW-TFLOP}}{\text{#nodes } \cdot \text{ elapsed-time}}

.. math::

    \text{NZ-TFLOP/s per node }= \frac{\text{NZ-TFLOP}}{\text{#nodes } \cdot \text{ elapsed-time}}

You can compare these values with the publications in order to see if your performance is in line with what to expect.

Note that, empirically, the "HW-TFLOP/s per node" performance metric is used more often; especially in relation to the peak hardware performance.

Energy
------

.. _run-energy:

Energy of a run
~~~~~~~~~~~~~~~

Where the nodes of a run have energy sensors that their users can read, SeisSol counts the energy of the run: the
first rank of every node reads the sensors of the node, at every stage of the initialization and at the end of every
epoch. The energy counters sum them per part of a node:

* ``nodeEnergy``: the whole node, as the HPE Cray power management counters (``/sys/cray/pm_counters``) count it;
* ``cpuEnergy`` and ``memoryEnergy``: its CPUs and their memory, from the same counters, else from RAPL, else, for the
  CPUs of NVIDIA Grace, from the power meters of their sockets (see below);
* ``acceleratorEnergy``: its accelerators, as the HPE Cray power management counters count them;
* ``deviceEnergy``: its GPUs, as the management library of their vendor counts them (NVML, AMD SMI or ROCm SMI), or,
  for those of Intel, the files of their kernel driver (i915, xe), else Level Zero; all GPUs of the node, whether the
  run uses them or not.

The accelerators and the devices are two measurements of the same GPUs, and the parts are contained in the node: the
node is not to be added to its parts, nor the accelerators to the devices. The libraries of the vendors are loaded
when the run starts, if they are installed; a node without them, or whose sensors its users cannot read (RAPL on most
kernels), measures what it can, and a run whose nodes measure nothing runs as before. ``SEISSOL_ENERGY=0`` turns the
measurement off, and loads none of these libraries. A crash in one of them ends the run, as any crash does; the report
of the crash then ends with a hint that names the library.

The work of a run is put against the energy of its nodes where all of them count it (``nodeEnergy``); else against
the sum of what all of them count of their CPUs, their memory and their GPUs (as the devices, else as the
accelerators), such as ``cpuEnergy+deviceEnergy`` on the GB200 nodes of TACC Horizon. That sum lacks what only the
node counts, such as its network cards, its fans and the losses of its power supplies.

The run summary says which part is measured from which sources, and on how many nodes (``energy``); it gives the
energy and the mean power of every stage of the run (``stages``) and of the whole run (``energy.run``), and the cell
updates and FLOP per joule of the epochs (``performance``). The epoch table has the energy and the power of every
epoch, and the table of the ranks the energy of every node over the run. The log prints the energy of every epoch.

The energy of a node counts what runs on the node, the run or not, so it only means something for nodes that the run
has to itself. The network and the file system are not part of it. The sensors update at their own pace, the HPE Cray
counters ten times a second, so that the energy of a short stage or epoch has an error of up to an update at each of
its ends: let ``EpochInterval`` make the epochs some seconds long (see :ref:`energy-probe` for how often the sensors
of a machine update). A part whose sensors share a clock, as those of the HPE Cray counters do, takes its power over
that clock, the other parts over the time of the rank.

The sockets of NVIDIA Grace have power meters, not energy counters: ACPI meters in ``/sys/class/hwmon``, which name
themselves in ``power1_oem_info``. SeisSol takes the meter of the whole CPU of each socket (``Grace Power Socket <N>``),
of which those of its cores and of its system I/O (``CPU Power Socket <N>``, ``SysIO Power Socket <N>``) are parts. A
meter averages the power over an interval of its own (``power1_average_interval``, 50 ms on the GB200 nodes of TACC
Horizon); a thread of the first rank of the node reads it once per interval and adds it up, so that its energy lags the
power by up to an interval.

An AMD MI250X counts its energy in AMD SMI and ROCm SMI on its first GCD and none on its second, so that the GCDs of a
node add up to its modules (on LUMI, 95 % of what the HPE Cray counters give for its accelerators). An AMD MI300A counts
in AMD SMI the energy of its whole APU, its CPU cores and its memory with its GPU (on aac7 at AMD, its power rose by
125 W while only its CPU cores worked), so that SeisSol leaves RAPL out where AMD SMI or ROCm SMI count the APUs. There,
ROCm SMI counts none for it, nor does the AMD SMI of ROCm 7.0.3 (both find the data unexpected), while that of ROCm 7.13
does. For the GPUs of other AMD APUs, such as the gfx1150 of a Ryzen AI 9 HX 370, neither AMD SMI nor ROCm SMI counts
any energy, although the power of the GPU in its hwmon files is also that of the whole APU. Intel GPUs count theirs in
the hwmon files of their kernel driver (``i915``, ``xe``), which give the same energy as the cards in Level Zero (on
SuperMUC-NG Phase 2). SeisSol asks Level Zero only where the driver has no such files, as for GPUs that are part of the
CPU. In a run on the GPUs with oneAPI, that finds nothing: the SYCL runtime turns on the Sysman of the core API of Level
Zero (``ZES_ENABLE_SYSMAN=1``) as it starts, after which ``zesInit`` fails.

The proxy measures the energy of the node during its timed run the same way, and prints it per part, with the power
and the GFLOP per joule of the same basis: the node, else the sum of its CPUs, memory and GPUs that it measures
(``energy-basis``, such as ``node`` or ``cpu+devices``, ``joules``, ``watts``, ``gflopj-nz`` and ``gflopj-hw`` in its
JSON output, which are ``none`` and zero where the node measures nothing, or where the run is too short for the
sensors to update); ``energy-parts`` has the energy of every part that it measures.

.. _energy-probe:

Energy sources of a machine
~~~~~~~~~~~~~~~~~~~~~~~~~~~

What a machine offers for measuring energy differs from machine to machine, and between the users of one machine:
the nodes of HPE Cray EX systems count the energy of the node, of its CPUs, of its memory and of its accelerators in
``/sys/cray/pm_counters``; GPUs count their own through the management library of their vendor (NVML, AMD SMI or ROCm
SMI, Level Zero); RAPL (``/sys/class/powercap``) counts the CPU packages and their memory, which only root may read on
most kernels; the sockets of NVIDIA Grace measure their power in ``/sys/class/hwmon``.
``scripts/perf/energy_probe.py`` lists the sources a node offers, how often each updates, how long a read takes and the
smallest step it counts in. With ``run -- <command>``, it measures the energy of the command with every source and
holds them against each other: the node against the sum of its parts, the GPUs against the accelerator counters of the
node, the energy counters against their power integrated over time, and all of it against the account of Slurm, where
the job runs in a step. Run it once per kind of node, as the only job on the node and as the user who runs the
simulations, for example:

.. code-block:: bash

   srun -N1 -n1 --exclusive python3 scripts/perf/energy_probe.py --json probe.json run -- <command>

It needs nothing but Python 3.5 or later; the libraries of the GPU vendors are loaded if they are installed.

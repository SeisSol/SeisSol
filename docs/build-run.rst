..
  SPDX-FileCopyrightText: 2024 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _build_run:

Running SeisSol
===============

At this point, you should have a compiled SeisSol binary ready.
Note that for different scenarios, you will need different binaries, as the underlying equation system varies.

Here, we will only focus on successfully running SeisSol.
And for that, we are going to use the ``SeisSol/Examples`` repository.

Running the proxy
-----------------

To test if your SeisSol installation works, and to get an estimate on its performance,
you can run the SeisSol proxy. To test for full functionality, run

.. code-block:: bash

    SeisSol_proxy_YOUR_CONFIGURATION 1000 10 all

Note that you will need a matching GPU for a SeisSol GPU build.

For benchmarking the performance (make sure you don't do that on a login node), check

.. code-block:: bash

    SeisSol_proxy_YOUR_CONFIGURATION 1000000 50 all

Sometimes, it is useful to only run a specific kernel, e.g. ``ader``. See :ref:`miniapp` for the kernels, and for how the proxy runs them.

Running SeisSol on a PC
-----------------------

On your local machine, without having multiple nodes, you may venture into the directory of your choice and run SeisSol.
Note that it may be beneficial in some cases for the performance to set ``OMP_NUM_THREADS`` to the number of cores (not the number of hardware threads) you have.
You should normally not require MPI to run SeisSol with only one process. If you have to, however, make sure to run as ``mpirun -n 1 -bind-to none ./SeisSol`` to still make use of all available cores.
However, if you have two or more GPUs in your PC, you will be required to use N MPI ranks for utilizing all available N GPUs.

Performance considerations (CPU Core Pinning)
---------------------------------------------

To run SeisSol at full speed, it is highly recommended pinning all threads to CPU cores explicitly, even for GPU builds.

On a cluster, it is advisable to leave one core per process free from the pinning,
so that it can be used by the MPI communication thread and the IO thread. Generally, the following variables can help:

.. code-block:: bash

    if [ -n "$SLURM_NTASKS_PER_CORE" ]; then
        SEISSOL_HYPERTHREADING=$SLURM_NTASKS_PER_CORE
    else
        SEISSOL_HYPERTHREADING=1
    fi

    NUM_CORES=$(expr $SLURM_CPUS_PER_TASK / $SEISSOL_HYPERTHREADING)
    NUM_COMPUTE_CORES=$(expr $NUM_CORES - 1)

    export OMP_NUM_THREADS=$NUM_COMPUTE_CORES
    export OMP_PLACES="cores($NUM_COMPUTE_CORES)"
    export PROC_BIND=spread
    export MP_SINGLE_THREAD=no
    unset KMP_AFFINITY

Note that this list is non-exhaustive, and the exact variables are likely cluster-dependent.
On Linux systems, SeisSol detects the CPUs that are offline, or that the job may not use, and avoids them.

The processes with OpenMP threads in the same NUMA domain (or, if SeisSol was built without ``NUMA_AWARE_PINNING``, all processes of a node)
share out the free CPUs there. Of its CPUs, each process keeps the first one for the communication thread, if there are several.
Leave at least as many cores free as there are processes: a communication thread polls all the time, and two of them on the same core
take turns every few milliseconds, during which all processes that wait for their messages stand still.
Two free cores per process are even better, as the IO threads then have a core of their own, too.
If one process writes the output of its whole node (``SEISSOL_ASYNC_MODE=NODE``, which ``AUTO`` chooses for several processes per node),
the thread that collects it runs on the second free cores of the other processes, or else, on devices, on those of the OpenMP threads.
The beginning of the log, and the file ``*-threadPinning.csv``, show where the threads run.

In case MPI and/or Slurm to not manage get the pinning correctly and the above environment variables do not help,
you can use the environment variable ``SEISSOL_FREE_CPUS_MASK`` to explicitly specify the CPUs that can be used for communication/IO threads.
The variable accepts a comma separated list of elements where an element can be either 1) an integer, or 2) a range of
integers defined as ``[start, end]`` or 3) a comma separated list of integers
surrounded by the curly brackets. The *i*-th list element describes the free cpus
locations for the *i*-th MPI process on the node. Again, the first of them is for the communication thread alone, if there are several.

.. code-block:: bash

  # SEISSOL_FREE_CPUS_MASK="(int | range: <int-int> | list: {int,+})+"
  # Examples,
  export SEISSOL_FREE_CPUS_MASK="24,28,32,36"
  export SEISSOL_FREE_CPUS_MASK="24-27,28-31,32-35,36-39"
  export SEISSOL_FREE_CPUS_MASK="{24,25},{28,29},{32,33},{36,37}"

  # Note, it is allowed to mix the formats of list elements. For example,
  export SEISSOL_FREE_CPUS_MASK="24,28-31,{28,29},36"

IO setup
--------

For the IO, the following environment variables are recommended to be set, when running on a cluster:

.. code-block:: bash

    export XDMFWRITER_ALIGNMENT=8388608
    export XDMFWRITER_BLOCK_SIZE=8388608

    export SEISSOL_ASYNC_MODE=THREAD
    export SEISSOL_ASYNC_BUFFER_ALIGNMENT=8388608

If there are problems during running SeisSol in IO segments, try setting ``SEISSOL_ASYNC_MODE=SYNC`` instead.

Environment Variables
---------------------

See the documents about :doc:`environment-variables` and, for GPUs, also :doc:`gpus`.

GPU visibility
--------------

For GPUs, SeisSol will utilize one GPU per rank.
If multiple GPUs are visible to SeisSol, it will automatically pick the first visible GPU when ordering.

Thus, care needs to be taken, as some systems make all GPUs on a node visible to all processes running on it—potentially resulting in all SeisSol processes
selecting the same GPU.
To avoid that, SeisSol provides a launch script given as ``shared/seissol-launch`` which selects the GPU according to the node-local SLURM rank.

.. figure:: figures/gpu-cpu-process-pinning.png
   :alt: Process Pinning
   :width: 16.00000cm
   :align: center

   Correct process pinning of 4 MPI processes where each process
   controls 3 OpenMP threads and one communication thread.

Starting SeisSol
----------------

Finally, to run SeisSol, you simply invoke your compiled binary (not the proxy) with a SeisSol parameter file. Like this:

.. code-block:: bash

    ./SeisSol_YOUR_CONFIGURATION parameters.par

If your parameter file is in your launch directory and called ``parameters.par``, you may also leave that parameter away.

Single parameters can be changed on the command line without editing the file, with ``--set section.field=value`` (see :ref:`parameter-overrides`). ``--check`` checks a run without starting it, e.g. before submitting its job (see :ref:`parameter-check`).

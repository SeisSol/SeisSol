..
  SPDX-FileCopyrightText: 2023 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Local time-stepping (LTS)
===================================

You can (and should) enable local time-stepping for your simulations.
Generally, this can lead to a better time to solution.
The following settings are relevant:

.. code-block:: Fortran

    &Discretization
    ...
    ClusteredLTS = 2

    LtsWiggleFactorMin = 0.51
    LtsWiggleFactorStepsize = 0.01
    LtsWiggleFactorEnforceMaximumDifference = 1

    LtsMaxNumberOfClusters = 20
    LtsAutoMergeClusters = 1
    LtsAllowedRelativePerformanceLossAutoMerge = 0.01
    LtsAutoMergeCostBaseline = 'bestWiggleFactor'
    /

To enable LTS, use the setting :code:`ClusteredLTS = 2`.
This is called rate-2 LTS.
Higher values are also supported, :code:`ClusteredLTS = N` leads to rate-N LTS (where N is a positive integer).
To disable LTS, use the value :code:`ClusteredLTS = 1`
For most simulations, we recommend to start with rate-2 LTS.

When using local time-stepping, SeisSol updates elements only as often as needed.
To do this, SeisSol computes a time step size for each element independently.
The elements are then grouped into so-called time-clusters, which are updated together.
The time step size of a cluster is the minimum of the time step sizes of the elements in the cluster.
Assuming rate-2 LTS (:code:`ClusteredLTS = 2`), the first cluster contains elements of time step sizes in the interval

.. math::

    [\lambda (\Delta t)^\text{min}, 2 \lambda (\Delta t)^\text{min}])

the second cluster elements of size

.. math::

    [2 \lambda (\Delta t)^\text{min}, 4 \lambda (\Delta t)^\text{min}])

and so on.
For LTS with higher rates, the base of the exponentiation changes.
The wiggle factor :math:`\lambda` is typically one.

Varying-Rate Clustering
-----------------------

Instead of just writing :code:`ClusteredLTS = N`,
you can also input a list of numbers, e.g. :code:`ClusteredLTS = '3 2'`,
which defines the rate between the first clusters.
In the example, we have rate 3 between the first and the second cluster;
and rate 2 between all subsequent clusters. I.e.

.. math::

    [\lambda (\Delta t)^\text{min}, 3 \lambda (\Delta t)^\text{min}])

and then

.. math::

    [3 \lambda (\Delta t)^\text{min}, 6 \lambda (\Delta t)^\text{min}]).

The last number in the list is used for all subsequent clusters;
to keep consistency with the single-rate setups.
In particular using "1" last means that all clusters will be fused.
A rate of 1 is only accepted as the last entry of the list.

More precisely, a trailing 1 truncates the ladder: it does not create a further cluster, and all
elements that would have landed above simply stay in the topmost one.
A consequence worth knowing is that the entry just before the trailing 1 is never used.
:code:`ClusteredLTS = '3 2 5 6 1'` yields four clusters with ratios 3, 2 and 5 between them;
the 6 would only have mattered for a fifth cluster, which the trailing 1 forbids.

.. _maxdiff:

Cluster Smoothing (Maximum Difference Property)
-----------------------------------------------

SeisSol enforces some constraints on the clustering: neighboring elements are always either in the same cluster,
or in clusters that are *adjacent in the ladder*, i.e. whose indices differ by at most one.
Elements that are connected by a dynamic rupture face have to be in the same time-cluster.
This cluster smoothing is called the maximum difference property.

Note that the bound is on the cluster index and not on the time step size.
With uniform rate-2 LTS the two coincide, and neighbors differ by at most a factor of two.
With varying rates (see `Varying-Rate Clustering`_) the admissible ratio between neighbors is
whatever the local rate happens to be, so :code:`ClusteredLTS = '5 2'` allows a factor of five
across the boundary between the first two clusters.
The constraint is a hard requirement of the cluster construction, not a heuristic:
a cluster only ever exchanges data with its immediate neighbors in the ladder.
(the internal reason being: we would need to store more memory buffers if otherwise)

Wiggle factor (experimental)
----------------------------
The *LtsWiggleFactorMin* parameter sets the minimum allowed value for the wiggle factor :math:`0.5 < \lambda \leq 1`.
This wiggle factor can be used to reduce the overall number of time-steps in some cases and hence reduce the cost of the simulation.
Even though it seems counterproductive to reduce the global time step size, it can move the boundaries of the clusters such that
elements move from a cluster with a smaller time step size to clusters with a larger time step size.

SeisSol tries to find the optimal wiggle factor automatically by performing a grid search in the interval

.. math::

    \text{LtsWiggleFactorMin} \leq \lambda \leq 1

The step size of the grid search is controlled by the parameter *LtsWiggleFactorStepsize*.
The optimal wiggle factor is the one that minimizes the cost of updates per unit time.
When the setting *LtsWiggleFactorEnforceMaximumDifference* is set to one, SeisSol enforces the :ref:`Maximum Difference Property <maxdiff>`.
during the grid search. This leads to a better cost estimate, but computing this cost estimate can be costly for large scale simulations with many MPI ranks.
Hence, this is a trade-off between the time required to initialize the simulation and the time required to perform the actual simulation.
Typically this setting should be activated and only be deactivated when the initialization time becomes a bottleneck.

The wiggle factor was inspired by the implementation in (Breuer, Heinecke, 2022) [1]_

Enforcing maximum number of clusters (experimental)
---------------------------------------------------
You can set a maximum number of clusters by the parameter LtsMaxNumberOfClusters.
This can lead to better performance in some cases, especially on GPUs.
You can set a maximum number of clusters by setting :code:`LtsMaxNumberOfClusters=20`.
SeisSol also supports the automatic merging of clusters.
For this, you need to set *LtsAutoMergeClusters* to one.
The parameter *LtsAllowedRelativePerformanceLossAutoMerge* controls the allowed relative performance loss when merging clusters compared
to the baseline cost.
There are two different types of computing the baseline cost.
:code:`LtsAutoMergeCostBaseline = 'bestWiggleFactor'` allows merging clusters without losing the performance gained from the wiggle factor.
It computes the optimal wiggle factor without merging and then computes the best wiggle factor with auto-merging using the previous result as baseline.
This requires two iterations of finding the best wiggle factor but because the results of the most expensive operations are cached in the implementation, it is not much slower than :code:`LtsAutoMergeCostBaseline = 'maxWiggleFactor'`.
Alternatively, you can use :code:`LtsAutoMergeCostBaseline = 'maxWiggleFactor'`, which computes the cost without merging and wiggle factor and uses this as baseline cost.
The default and recommended choice is :code:`LtsAutoMergeCostBaseline = 'bestWiggleFactor'`.


.. _few_small_time_steps:

Few cells with very small time steps (experimental)
---------------------------------------------------

Where faults, layers, the coast and the surface meet at small angles, a mesh often has a few cells that
are far smaller than all others.
With LTS, they hardly cost any work, but they need their own time cluster, whose steps come one after
another, with an exchange of messages in between if its cells or their neighbors lie on several ranks.
On many ranks, and in particular on GPUs, where a kernel for ten cells takes nearly as long as one for
a thousand, the run waits for this cluster.

Such cells can compute in a lower order, in which their time steps are larger, with
:code:`LowerOrderTimestep` (see :ref:`lower_orders`).

Where even the lowest order needs smaller time steps, or the run has only one order, the waves in
these cells can be slowed down instead:

.. code-block:: Fortran

    &Discretization
    ...
    MinTimeStep = 2.0e-4
    /

:code:`MinTimeStep` is a time step in seconds (default: 0, i.e. none).
In a cell whose waves ask for a smaller one, all waves become slower by the factor that is missing:

* A solid gets a higher density and lower moduli, both by this factor.
  So it keeps its impedances, and with them what its faces reflect and transmit, also those of a fault.
  The seismic moment is computed with the shear moduli of the material file.
* A fluid (a material without a shear modulus) gets a lower bulk modulus and keeps its density, on
  which the gravity at its surface depends.
* A poroelastic material cannot be slowed down: the run stops if one of its cells would need it.

What else bounds the time steps, as :code:`FixTimeStep`, still does.

Unlike a lower order, this changes the problem that is solved: the waves take longer through these
cells, and a source in them has another effect.
It hardly matters as long as the cells are few, and far smaller than the waves.
The log says how many there are, which share of the volume they hold and how much slower their waves
are, and it warns if they hold more than a thousandth of the volume.

With both, a cell first takes a lower order, and its waves are slowed down if that does not suffice.
The log lists the numbers of cells of all time clusters: a good value for both lies a little above the
smallest time step of the second one, if the first one only has a few of the cells.
As a check, the receivers should change by far less than with a higher order in all cells.

.. _lts_lattice_search:

Choosing the ladder automatically (experimental)
------------------------------------------------

Everything described so far takes the rate vector from :code:`ClusteredLTS` as given and only tunes
the wiggle factor and the number of clusters.
Setting :code:`LtsClusteringSearch = 'lattice'` lets SeisSol choose the rate vector as well.

.. code-block:: Fortran

    &Discretization
    ...
    ClusteredLTS = 2
    LtsClusteringSearch = 'lattice'

    LtsCostUpdate = 1.0
    LtsCostLaunch = 0.0
    LtsCostFill = 0.0
    LtsMaxRate = 0
    /

The default, :code:`LtsClusteringSearch = 'legacy'`, is the grid search over wiggle factors with
merging from the top that is described in the sections above, and it reproduces the behavior of
earlier SeisSol versions exactly.

The cost model
~~~~~~~~~~~~~~

Both searches minimize a cost per unit of simulated time.
Writing :math:`W_k` for the summed vertex weight of cluster :math:`k` and :math:`n_k` for its update
factor (how many base time steps pass between two of its updates), that cost is

.. math::

    C = \sum_k \frac{c_\text{launch} + c_\text{update} \max(W_k, T_\text{fill})}
                     {n_k \lambda (\Delta t)^\text{min}}

with :math:`c_\text{update}` given by *LtsCostUpdate*, :math:`c_\text{launch}` by *LtsCostLaunch*
and :math:`T_\text{fill}` by *LtsCostFill*.

With the default values this is exactly the update counting that SeisSol has always used, namely
:math:`C = \sum_k W_k / (n_k \lambda (\Delta t)^\text{min})`.
The two additional terms model what counting updates misses, in particular on GPUs:

* :math:`c_\text{launch}` is paid whenever a cluster updates, no matter how little work it carries.
  It stands for kernel launches, the scheduler round trip and the communication handshake.
* :math:`T_\text{fill}` is the amount of work below which an update takes as long as an update
  carrying exactly that much work, because the device never saturates.

Both make a cluster that holds almost nothing expensive, which is what allows the search to decide
that a coarser ladder is worth it.
Sensible values depend on the machine and the backend and have to be measured; there is no
meaningful default beyond zero.

.. warning::

    With the default cost model the lattice search minimizes pure update count, and that objective
    is always best served by the finest ladder it is allowed to build.
    Switching to :code:`'lattice'` without setting *LtsCostLaunch* and/or *LtsCostFill* therefore
    mostly changes which rates are chosen, not how many clusters there are.
    SeisSol prints a note to the log in that case.

How the search works
~~~~~~~~~~~~~~~~~~~~

The update factors of a ladder cannot be arbitrary: a cluster may only advance once all finer
clusters have caught up, so :math:`n_0 = 1` must divide :math:`n_1`, which must divide
:math:`n_2`, and so on.
The set of admissible ladders is therefore the set of divisibility chains in
:math:`[1, n^\text{max}]`, and finding the cheapest one is a shortest path problem on the divisor
lattice, which is solved exactly by dynamic programming.

For every wiggle factor on the same grid the legacy search uses, SeisSol bins the element time step
sizes by :math:`\lfloor \Delta t_e / (\lambda (\Delta t)^\text{min}) \rfloor`, runs the dynamic
program on that histogram and keeps the cheapest candidate.
Only that one candidate is then realized and smoothed, so the expensive part of the search --
enforcing the :ref:`Maximum Difference Property <maxdiff>` -- runs once rather than once per candidate.
Because the prediction ignores the demotions that smoothing causes, SeisSol logs the predicted and
the realized cost side by side.

*LtsMaxRate* bounds the ratio between two adjacent clusters; :code:`0` means unbounded.
This can be useful to keep the ladder gradual, at the price of a higher cost.
It has no effect for the legacy search, which does not choose the rates.

Interaction with the other settings
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* *LtsWiggleFactorMin* and *LtsWiggleFactorStepsize* control the wiggle factor grid for both searches.
* *LtsMaxNumberOfClusters* is honored by both.
* *LtsAutoMergeClusters*, *LtsAllowedRelativePerformanceLossAutoMerge* and *LtsAutoMergeCostBaseline*
  have no effect with :code:`'lattice'`, because choosing the number of clusters is part of what the
  dynamic program does.  SeisSol warns if they are set anyway.
* :code:`ClusteredLTS = 1` still disables LTS entirely, whichever search is selected.
  Otherwise :code:`ClusteredLTS` only provides the fallback ladder for the case where the search
  does not run at all, for instance because the material does not support LTS.

These features should be considered experimental at this point in time.

Partitioning by measured costs (experimental)
---------------------------------------------

By default, a cell weighs in the partition of the mesh what a model says it costs: its update rate times
*vertexWeightElement*, plus *vertexWeightDynamicRupture* for each of its fault faces.
What a cell really costs depends on the machine, the case and the number of ranks, however:
on a GPU, the small time clusters at a fault are expensive per cell, as each of their loops has a fixed cost
that only a few cells share.
SeisSol can measure the costs instead and partition by them, in two runs or in one:

.. code-block:: Fortran

    &Discretization
    ...
    vertexWeightFile = 'output/run1-vertexweights.h5'   ! partition by the costs measured in an earlier run
    vertexWeightCycles = 2                              ! or: measure them in short runs first
    vertexWeightCycleSteps = 20
    /

    &Output
    ...
    VertexWeightOutput = 1   ! measure the costs, and write them to <OutputFile>-vertexweights.h5
    /

A run with :code:`VertexWeightOutput = 1` times the loops of every time cluster on every rank
(the median loop, times the number of loops, which leaves out the first ones that set things up).
The cells of a cluster share the time of its loops evenly, the interior and the copy layer alike;
the fault faces of a cluster share the time of its dynamic rupture loops, and a cell gets the share of the faces it lies at.
At the end, the run writes these costs, in seconds per simulated second, to :code:`<OutputFile>-vertexweights.h5`
(the datasets :code:`ids`, the cells by their ids in the mesh file, and :code:`costs`).
A later run of the same mesh and clustering partitions by them with :code:`vertexWeightFile`;
the weights sum to what the default model would give.

With :code:`vertexWeightCycles = n`, SeisSol does the same in one go: it first runs *n* short runs
of *vertexWeightCycleSteps* time steps of the largest time cluster, each partitioned by what the one before measured,
and then the actual run, partitioned by what the last of them measured.
The short runs start from the beginning, write no outputs but their run summary (under :code:`<OutputFile>-cycle<i>`),
and need the asynchronous output on threads or none (not :code:`ASYNC_MODE=MPI`).
Each of them initializes SeisSol anew, so it costs about one initialization.
They take the steps of the time clusters one after another, without the time-stepping plan and recorded
super-timesteps, whatever ``SEISSOL_CONCURRENT_CLUSTERS``, ``SEISSOL_TIMESTEPPING_PLAN`` and
``SEISSOL_SUPERSTEP_GRAPHS`` say (the actual run follows them): with concurrent clusters, the time of a loop on the
device also counts the time its kernels share the device with those of other clusters, and recorded super-timesteps
time nothing at all.
Partitioned by costs measured with concurrent clusters, the actual run can be slower than without measured costs, and
some ranks can get so many cells that they fail to set up.

A run with :code:`VertexWeightOutput = 1` measures with the settings it runs with; for the same reasons, it should take
the time clusters one after another: on GPUs, with ``SEISSOL_CONCURRENT_CLUSTERS=0`` and ``SEISSOL_TIMESTEPPING_PLAN=0``
(the log warns otherwise).

With concurrent clusters, balancing what the ranks cost in all is not enough: each cluster of a rank waits for those
of its neighbors in every step, and a rank overlaps these waits only with the work of its other clusters.
Partitioned by the costs in all, some ranks can get cells of the largest cluster only,
and their neighbors wait for them.
So the partition balances groups of time clusters there, each as a constraint of its own:
from the cluster with the smallest time step on, a group takes clusters until it has at least the share
``SEISSOL_MEASURED_CLUSTER_SHARE`` of the measured costs (0.1 with concurrent clusters, else 0: a single group),
and a last group with less joins the one before; each group may be off balance by
``SEISSOL_MEASURED_CLUSTER_IMBALANCE`` (1.02 by default). The log names the groups.
ParMETIS bounds only the ranks that cost the most in a group, so with a larger imbalance, the other ranks may get less
work and wait longer.

The costs of a cell include the speed of the rank it was measured on, so the partition does not weight the ranks
by Mini SeisSol then (see :ref:`env_vars`).
The costs can only be measured where the loops get timed: not within recorded super-timesteps
(``SEISSOL_SUPERSTEP_GRAPHS``), and on HSA queues (``SEISSOL_HSA_QUEUES``) only with ``DEVICE_HSA_QUEUE_TIMING=1``;
without, a run that measures stops at its start.

References
----------

.. [1] Breuer, A., & Heinecke, A. (2022). Next-Generation Local Time Stepping for the ADER-DG Finite Element Method. In 2022 IEEE International Parallel and Distributed Processing Symposium (IPDPS) (pp. 402-413). IEEE.

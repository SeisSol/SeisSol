..
  SPDX-FileCopyrightText: 2019 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _Checkpointing:

Checkpointing
=============

The checkpointing mechanism enables the storage and restart of a simulation to a file. There are (at least) two reasons on why that can be useful:

* fault tolerance. To keep the simulation running after the simulation has failed (or e.g. a node stopped working).
* restart with different parameters

The checkpointing mechanism will automatically adapt to any given element partition. In particular, it is independent of the number of nodes.

Note that, currently, we cannot give any guarantee that the checkpoints are portable between SeisSol versions; use at your own discretion.

Checkpoint Writing
~~~~~~~~~~~~~~~~~~

The checkpoint writing is configured as any other output writer, i.e. you will have to add the ``output`` section the following parameter(s):

.. code:: fortran

   checkpoint = 1
   checkpointinterval = 0.4

A run writes checkpoints as soon as it gives ``checkpointinterval``; ``checkpoint = 0`` switches them off nonetheless, and without ``checkpointinterval``, a run writes none.

Thus, the checkpoint writer is also influenced by the ASYNC parameters.

The checkpoint writer will, in essence, dump the current simulation data into an Hdf5 file, without altering it.
Before it does so, SeisSol makes sure that all values of the waves are finite (see :ref:`inf-nan`).

Checkpoint Restart
~~~~~~~~~~~~~~~~~~

The restart is done by adding the command line parameter ``-c <FILE>``. Note that you do not need to activate the checkpointing in the parameter file (i.e. the checkpoint writing as shown above).

The checkpoint reading is then done automatically when starting SeisSol.
Note that the checkpoint reading may take a bit of time: the data needs to be re-distributed, since the element partition will have changed compared to the previous simulation.
Also, the checkpoint will override any set initial condition.

The output of a restarted run goes into files of its own. The numbering of the
outputs continues where the run before it stopped, but every file of the IO
module that the restarted run writes -- the wavefield, free-surface and fault
output, the receiver tables in HDF5, the checkpoints -- is started anew. If a
file of that name exists already, it is kept under a backup name first, with
the time of the restart before its extension, e.g.
``<prefix>-volume.bak_2026-01-31_12-00-00.xdmf``. The payload files an Xdmf
file refers to are kept the same way, under the same time stamp, and the backup
of the Xdmf file refers to them. The energy output and the text files of the
receivers on the fault are kept as well. The text files of the other receivers
are continued instead. The run summary lists the backups and the files that were
continued, see :ref:`run_files`.

Current Quirks and Limitations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The new checkpointing is still in its beta, hence some interesting behavior is currently allowed.

Generally, a restart is possible if all necessary data is contained in the checkpoint. In particular, it is also possible to ignore data that has been written into a checkpointing file.
SeisSol prints a warning for data that a checkpoint lacks; they keep the values that a run without a checkpoint starts with (e.g. no plastic strain, if only the restarted run computes with plasticity).
The following restart configurations (besides restarting with the same configuration) are therefore possible:

* isotropic/anisotropic elastic to isotropic/anisotropic elastic
* viscoelastic to isotropic/anisotropic elastic (_not_ the other way round)

The checkpoint names the configuration that it was written in. SeisSol prints a warning if the restarted run computes in another one.
A run whose cells compute in several configurations (see :ref:`several_configurations`) restarts in the same ones only, and each cell in the one that it had; so the parameters that choose the orders of the cells (see :ref:`lower_orders`) have to stay the same, too.
The companions of a configuration (``MATERIAL_NODAL``, ``CURVILINEAR``) do not count as others here: they hold their cells as the configuration does, and so a cell may restart in another one of them.

For the friction laws, the following is the case:

* 6 to 16,1058,33,34
* 16,1058,33,34 to 16,1058,33,34
* 3,4,103 to 3,4,103
* 3,4,103 with Thermal Pressurization to 3,4,103 without Thermal Pressurization


Note however, that the following restrictions apply.

* the convergence order of the new simulation needs to be identical (this may be subject to change)
* the number of simulations (``SimCount``) and the number of them that a cell fuses need to match between runs; the checkpoint states both, and SeisSol refuses to restart from one that holds other numbers
* the array padding needs to match. (i.e. the checkpoints are architecture-dependent; transfer from CPU to GPU is not supported in general; neither is a change of the precision, since the arrays are padded to a number of bytes, nor the transfer between builds with and without ``DEVICE_LAYOUT_RULE``)
* the basis of the polynomials (``BASIS``) needs to match; the checkpoint states it, and SeisSol refuses to restart from one of another basis
* the quadrature rule on the fault (``DR_QUAD_RULE``) needs to match; the checkpoint states it, and SeisSol refuses to restart from one of another rule

Manually Defining a Checkpoint
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Last date of update: 2026-12-25, for version 1 of the format.

Note: we do not recommend this procedure, as the format is still subject to change and might be incompatible with future versions of SeisSol. Use with care.

A checkpoint is an Hdf5 file with one group, ``checkpoint``. The group has the following attributes:

* ``__version``, the version of the checkpoint format (currently 1)
* ``__time``, the simulation time (in s) that the checkpoint was recorded at
* ``__config``, the name of the configuration that the run computes in, ``<material>[-m<mechanisms>]-o<order>-<f32|f64>[-s<fused simulations>]``: e.g. ``elastic-o6-f64``, or ``viscoelastic-m3-o4-f32-s8`` for the viscoelastic material with 3 relaxation mechanisms at the convergence order 4 (i.e. polynomials of degree 3) in single precision, with 8 simulations fused in a cell. The mechanisms are left out if there are none, the fused simulations if there is only one. The companions ``-nodal`` and ``-curved`` that ``MATERIAL_NODAL`` and ``CURVILINEAR`` build are not named: a checkpoint has their cells among those of the configuration that they belong to.
* ``__simulations``, the number of simulations of the run (``SimCount``)
* ``__padding``, the size (in bytes) that the arrays are padded to; see below
* ``__friction_law``, the number of the friction law (``FL``)
* ``__quadrature_rule``, the quadrature rule on the fault (``DR_QUAD_RULE``): ``dunavant`` or ``stroud``
* ``__basis``, the basis of the polynomials (``BASIS``): ``dubiner``, ``dubiner-normalized`` or ``bernstein``

If the cells of the run compute in several configurations, ``__config`` holds the names of all of them, separated by ``;``, and ``checkpoint`` has one group per configuration, named after it, which holds the subgroups below for the cells and faces of that configuration, e.g. ``checkpoint/elastic-o6-f64/lts`` and ``checkpoint/acoustic-o4-f64/lts``.

Checkpoints of earlier versions of SeisSol have no ``__version``. SeisSol still reads them, but it prints a warning.

For each storage data structure within SeisSol, the group has one subgroup: ``lts`` for the cells, ``dynrup`` for the faces with dynamic rupture, and ``surface`` for the faces with a displacement of their own, e.g. those of the free surface. Each dataset in a subgroup holds one value per cell or face, and the dataset ``__ids`` the ID of that cell or face. The order of the cells and faces is arbitrary, but it has to be the same in all datasets of the subgroup. The IDs are computed as follows:

* ``lts``: the ID equals the global cell ID, i.e. the index of the cell in the mesh file (starting from zero).
* ``dynrup``: the ID is ``globalCellID * 4 + faceSide``. (here, the cell and face side are from the *positive* direction)
* ``surface``: the ID is ``globalCellID * 4 + faceSide``. (here, we explicitly want a cell face — in fact we may need to store data for both sides of a face here)

A run of more simulations than a cell fuses holds ``copies = ceil(__simulations / fused)`` copies of each cell and face, with ``fused`` as the number of simulations that a cell fuses according to ``__config``. There, the ID is the one above times ``copies``, plus the index of the copy; the copy ``i`` holds the simulations from ``i * fused`` on.

All data fields are "dumped" into the file, meaning that no post processing w.r.t. padding or similar is performed. The value of a cell or face is therefore an array, including its padding; most fields are in the precision of the run. The best template is a checkpoint that a run with the same parameters has written: ``h5dump -H <FILE>`` shows all its fields with their types. As general guidelines:

* ``dofs`` in ``lts`` holds the coefficients of the basis functions (see ``__basis``) plus padding for each quantity: the fastest-running index runs over the basis functions; the other index runs over the quantities in their usual SeisSol order.
* almost all ``dynrup`` fields are defined per quadrature point, i.e. the array holds one entry per quadrature point plus padding. The exact number of data fields varies between the friction laws. Look into https://github.com/SeisSol/SeisSol/blob/master/src/Features/DynamicRupture/Solver/DynamicRupture.h and for the ``registerCheckpointVariables`` functions for more details.
* ``displacementDofs`` in ``surface`` holds the displacements at the nodes of the face plus padding for each of the three directions; they should be mostly relevant for output and/or elastic-acoustic simulations
* if a cell fuses several simulations, the index over them runs fastest, ahead of the one over the basis functions or points; it is then the one that gets padded.

The padding is specific to your machine: the number of entries along the padded index is rounded up to a multiple of ``__padding`` bytes (or, in a build with ``DEVICE_LAYOUT_RULE``, as the code generator of the GPU asks for it). Without the padding, there are, for the orders 2 to 8:

* basis functions: 4, 10, 20, 35, 56, 84, 120
* quadrature points on the fault: 6, 12, 16, 25, 33, 42, 61 for ``dunavant`` (the default); 9, 16, 25, 36, 49, 64, 81 for ``stroud``
* nodes on the surface: 3, 6, 10, 15, 21, 28, 36

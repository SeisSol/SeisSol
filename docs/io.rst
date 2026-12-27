..
  SPDX-FileCopyrightText: 2024 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _io_infrastructure:

The IO Infrastructure
=====================

SeisSol uses a single IO module for everything it writes. It describes a write
rather than performing it, hands the description to a writer that may run on a
thread or a process of its own, and carries on computing. Everything a
simulation produces goes through it:

* the mesh outputs: the wavefield, the free surface and the elementwise fault
  output, at degree zero or as high-order VTKHDF
* the point outputs: the off-fault receivers and the on-fault receivers
* checkpointing of arbitrary friction laws and equations
* the tables a run leaves beside its output, such as the clustering and the
  thread pinning

How a write is described
------------------------

A write is a **plan**: a list of instructions, each naming a place in a file, a
name to write under, and a **data source** to take the values from. The plan is
built while the simulation holds still at a synchronization point, and it is the
plan -- not the data -- that travels to the writer.

A data source is either carried inside the plan, for the few values that are
small enough, or it is a buffer the writer copies out before the simulation
resumes. Which of the two it is follows from where the memory comes from, and
nothing else in the module depends on it.

Shapes
~~~~~~

Every data source carries its **shape**: what its dimensions are, and what each
of them means to the file. Two properties are asked of each dimension, and they
are independent of each other.

How the ranks share it:

``Replicated``
  Every rank holds the same entries, and they are written once.

``Distributed``
  The entries are split across the ranks and concatenated in rank order. Its
  size is not declared -- how many entries a rank contributes is only known once
  the data is there, and the total follows from a scan over the ranks.

How it grows from one write to the next:

``Fixed``
  The dataset has this extent once and for all. Writing the same dataset twice
  is an error.

``Appended``
  The dataset is unlimited here, and every write adds its entries at the end. A
  dimension carries the extent of *one* write, so how far the dataset grows, not
  how large it ends up.

At most one dimension of a shape is distributed and at most one is appended, but
neither has to be the first one, and they may be the same one. Two shapes worth
knowing, because they are what the outputs use:

* A VTKHDF time series concatenates its steps along the same dimension the ranks
  are split along -- one flat array that the step offsets slice. That dimension
  is distributed *and* appended.
* A table of samples per point grows along one dimension and is distributed
  along another, with the quantities of a sample fixed in a third.

A dataset grows by what its appended dimension carries: the rank total where
that dimension is also distributed, and its declared size otherwise. How far a
storage chunk reaches can be given per dimension; by default one write is one
chunk along an appended dimension, and a few megabytes along a distributed one.
The chunking is settled when the dataset is created and holds for the whole run,
so an output whose writes carry a varying number of entries wants it given
rather than derived from whichever number the first write happened to have.

Mesh output
-----------

The wavefield, the free surface and the elementwise fault output share one
writer. It is fed the points of a cell and the values on them, and writes either
VTKHDF -- when a ``vtkorder`` is set for that output -- or Xdmf.

At degree zero the corners a cell shares with its neighbors are written once
and the cells index into them, which makes the point array as large as the mesh
rather than as large as the mesh times the number of cells a vertex touches. The
merging happens within a rank, so points on a partition boundary stay
duplicated, which is what a reader going partition by partition expects. It can
be switched off, see :ref:`SEISSOL_IO_VERTEXFILTER <env_vars>`. From degree one
on the points are Lagrange nodes, which neighboring cells deliberately do not
share, and nothing is merged.

.. _xdmf_files:

Files of an Xdmf output
~~~~~~~~~~~~~~~~~~~~~~~

An output written as Xdmf is one ``.xdmf`` file that describes the steps, e.g.
``<prefix>-volume.xdmf``, and the data beside it. Every field is stored on its
own, under its name, with all steps of the run:

* with ``xdmfWriterBackend = 'posix'``, as a raw binary file, e.g.
  ``<prefix>-volume-data-v1.bin``
* with ``xdmfWriterBackend = 'hdf5'``, as a dataset of a common file, e.g. ``/v1``
  in ``<prefix>-volume-data.h5``

The mesh is called ``connect`` and ``geometry``, as in a mesh file. To look at a
single field somewhere else, the ``.xdmf`` file, the two files of the mesh and
the one of the field are enough with the ``posix`` backend, as long as only this
field is selected in the reader.

ParaView offers several readers for these files. Take the *XDMF Reader*: the
*Xdmf3* ones leave out all fields that change over time.

In these names, all characters but letters, digits, ``-`` and ``_`` become ``_``.
Should two fields of an output get the same name, or names that differ in upper
and lower case only, the later one is given a suffix, e.g. ``v1.2``. The
``.xdmf`` file tells which data belongs to which field.

.. _run_files:

Files of a run
~~~~~~~~~~~~~~

A run owns the files it writes. The first time it writes one, the file is
created anew, so a run started again into the same output directory replaces
what the earlier run left there. A run restarted from a checkpoint keeps those
files under a backup name instead, see :ref:`Checkpointing`.

The run summary (``<prefix>-summary.json``, see :ref:`run-summary`) lists the
files that the run has written so far, those of the outputs and all others, so
that a script does not have to know their names:

.. code-block:: json

  "files": [
    {"path": "tpv-summary.json", "output": "summary", "format": "json"},
    {"path": "tpv-receiver-00001.dat", "output": "receivers", "format": "text"},
    {"path": "tpv-volume-data-v1.bin", "output": "volume", "format": "binary", "datasets": ["v1"]},
    {"path": "tpv-volume.xdmf", "output": "volume", "format": "xdmf"},
    {"path": "tpv-energy.csv", "output": "energy", "format": "csv"}
  ]

``path``
  where the file is, seen from the directory of the summary.

``output``
  the output it belongs to: the name of its output (``volume``, ``surface``,
  ``fault``, ``receivers``, ``faultreceivers``, or that of a section of its own,
  see :ref:`output-blocks`), ``checkpoint``, or, for a file that is the only one
  of its kind, what it holds (``energy``, ``analysis``, ``summary``, ``epochs``,
  ``ranks``, ``log``, ``flops``, ``clustering``, ``threadPinning``, ...).

``format``
  ``xdmf``, ``vtkhdf``, ``pvd``, ``hdf5``, ``binary``, ``csv``, ``text`` (the
  columns of a receiver), ``json`` or ``jsonl``.

``datasets``
  what a ``binary`` file holds, which does not tell by itself: the field, by the
  name it has in the ``.xdmf`` file, or ``connect`` or ``geometry`` for the
  mesh.

``continued``
  ``true`` if an earlier run had left the file, and this one appends to it.

``backup``
  ``true`` if the file is one of an earlier run, which this run has moved to a
  backup name.

An output has its files in the list as soon as it begins them. Files that an
earlier run has left and this one does not touch are not in it, nor are the
failure reports of single ranks (``<prefix>-rank<N>-failure.json``).

.. _output_times:

Output times
~~~~~~~~~~~~

A mesh output is written at every multiple of its interval, and at the start and
the end of the run. Each of them can also list further times (in s), separated
by spaces: ``wavefieldextratimes`` and ``surfaceextratimes`` in the ``output``
section, and ``extratimes`` in the ``elementwise`` section, e.g.
``wavefieldextratimes = 0.25 1.3 2.75``. An output with a section of its own (see
:ref:`output-blocks`) lists them there, as ``extratimes``. By default, there are none.

The output at the interval stays as it is; a time that coincides with it gives no
second output. For output at the listed times (and the start and the end of the
run) only, choose an interval beyond the end of the run.

The simulation ends a time step in all cells at every output, so further times
change its time steps, and with them its results by the order of the
discretization error.

File groupings
~~~~~~~~~~~~~~

A mesh output written as VTKHDF (with a ``vtkorder``) puts all of its steps into
one file by default; one written as Xdmf always has one ``.xdmf`` file, which lists
all of its steps, and the data next to it, see :ref:`xdmf_files`. The groupings
are:

``snapshot``
  One file per step, each complete in itself. Needs VTKHDF.

``incremental``
  The data that does not change -- the points and the connectivity -- is written
  once per run, into a file of its own, and every snapshot references it. Worth
  it whenever the mesh is large against the fields written on it. Needs VTKHDF.

``monolith``
  One file for the whole run, as a VTKHDF time series: the mesh is written once,
  and a step adds its fields only. The step bookkeeping lives inside that file,
  so no ``.pvd`` collection is written alongside it. The default of an output
  written as VTKHDF.

``outputtimeseries`` in the ``output`` section picks one for all three mesh
outputs at once. ``wavefieldtimeseries`` and ``surfacetimeseries`` in the same
section, and ``timeseries`` in the ``elementwise`` section, override it for one
of them. An output written as Xdmf has no such choice. Given another grouping
than ``snapshot``, it says so and goes on, rather than ending the run over a
setting that a different parameter -- ``vtkorder`` -- decides.

Point output
------------

The receivers, on-fault and off-fault, are written as tables. What a point
records follows from the material of the element it sits in, so not all of them
record the same quantities; the points are therefore gathered into groups that
share a quantity set, and every group becomes a dataset of its own rather than
one wide table with holes in it. Which groups exist is agreed across the ranks,
since a rank takes part in declaring a dataset even when it holds no point of
that group.

A dataset is indexed by sample and by point, and one element holds a whole
sample of one point as a compound of its quantities. That is the same memory as
a ``(sample, point, quantity)`` array of numbers, with the quantity axis named
instead of numbered: a reader takes the names and the types out of the file, and
a group whose quantities are not all of one type still fits. The sample axis
grows with every write and the point axis is split across the ranks, so all the
samples of one point lie together -- which is how these files are read
afterwards, one point at a time.

Alongside the tables, and written once, there is a point map giving for every
point the group it went into and its row in that group, plus whatever the output
knows about a point: its number in the receiver file, its coordinates, and for
the on-fault receivers the face and the cells on either side of it. The points
are renumbered so that every rank owns one run of each group, which is what
makes the layout expressible as a single distributed dimension; without the map
there would be no way back from a row to the point it belongs to.

In the text format, every receiver has a file of its own instead. At a write,
the rank that holds a receiver turns the samples taken since the last write into
the lines of its file, and hands them over together with the name of the file:
the plan of the write is the same on all ranks, and the executor of the
asynchronous output (see :ref:`asynchronous-output`) appends the lines to the
files of the ranks it writes for. A file takes lines from one rank only, so the
executors do not coordinate, and every write opens the files, appends to them
and closes them again, so that they are complete from one write to the next.

See :ref:`off_fault_receivers` and :ref:`fault_receivers` for how to enable
these and what the files hold.

Tables beside the output
------------------------

The smaller tables a run leaves next to its output -- the clustering, the thread
pinning, the load balance of the initial measurement -- are written as CSV
through the same table writer. The columns are declared with their types, so the
header follows from them and the escaping of values holding a delimiter or a
quote is done in one place. These are assembled by one rank and written
directly, since nothing in the simulation waits for them.

Tuning
------

Which settings pay off depends entirely on the file system, so there is nothing
sensible for SeisSol to default to. The knobs are environment variables, and
they are listed under :ref:`env_vars`: the alignment of the bulk data, the block
size, and the MPI-IO hints passed through to the implementation.

ASYNC
~~~~~

ASYNC is the backbone of the IO infrastructure, and enables the offloading of IO
operations to dedicated threads or even processes. Internally, the IO system
serializes all write requests (to binary, text or Hdf5 files) and sends them to
the ASYNC executors. See :ref:`asynchronous-output` for more information.

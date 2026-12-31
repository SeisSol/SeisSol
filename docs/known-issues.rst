..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Known issues
============

Asynchronous output
-------------------

Some MPI versions have issues (i.e. deadlocks or crashes)
with threading and IO functionality; especially the Hdf5 library.

The MPI-IO
implementation is either not threadsafe or too strict when it comes to
locking. This can lead to crashes or deadlocks when using the
asynchronous output.

A workaround is to set ``SEISSOL_ASYNC_MODE=sync`` instead of ``SEISSOL_ASYNC_MODE=thread``.
Choosing the POSIX backend for the Xdmf output does not help anymore: all output,
including the binary payload of that backend, is written through MPI-IO. With
OpenMPI, selecting ROMIO instead of OMPIO (``OMPI_MCA_io=romio341`` or the ROMIO
version your installation provides) may also avoid the problem.

With ``SEISSOL_ASYNC_MODE=node``, the processes hand their data over in shared
memory. OpenMPI 5 with UCX, on a computer without a network card that UCX knows
(e.g. a workstation), may then print ``OSC UCX component priority set inside
component query failed`` many times. The first output takes seconds longer, and
in rare cases, the run hangs while it opens a file (so far seen only in builds
with the sanitizers). ``OMPI_MCA_osc=^ucx`` avoids all of this.

.. _"holes"-in-the-fault-output:

"Holes" in the fault output
---------------------------

"Holes" in the fault output may appear if the reference point or
reference vector, defined by (Xref, Yref, and Zref) is wrongly located
(point exactly on the fault, or null vector).

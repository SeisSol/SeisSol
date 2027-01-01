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

.. _inf-nan:

Inf and NaN
-----------

A run in which infinite values or NaNs come up is lost, as they spread by one cell in each time step.
SeisSol looks for them in the waves of all cells wherever an output, a checkpoint or the energies read these, before they do so.
In double precision, it takes values beyond 1e100 for infinite as well: they are so soon after, and the energies, which take their squares, even earlier.
If it finds any, it finishes what it has written until then, and ends with an error (here on several lines):

.. code-block:: none

   Detected Inf/NaN (or values beyond 1e100) in the wave field at time 0.35 s: in 214 of 48000
   cells, 60 of them at a fault. Their centers lie between [1210,-250,-3320] and [1630,260,-2790]
   (in m), and in their middle, around [1423,12,-3051], lies the cell 18231 of the mesh (group 2,
   largest stable time step 0.00041 s). At time 0.3 s, all values were finite.

So neither the outputs nor the checkpoints ever hold such values, and a run can restart from its last checkpoint.
While there are only a few such cells, the one in their middle is close to the place where it began.
The off-fault receivers check their samples as well, in every time step, and so do the energies, also those of the faults.

Usually, the waves have grown beyond all bounds before, which the energies show.
What can be the reason:

* The time step is too large: lower ``CFL``; orders 7 and 8 need about 0.25 instead of the default of 0.5.
* The numbers of single precision do not suffice: see whether the run works with a build in double precision (``PRECISION=double``).
* The materials, the faults or the sources have wrong values in the region that the message names, e.g. in other units than those of SeisSol, or of the wrong sign.
* The mesh has cells there that are far smaller or flatter than the others.

With a shorter ``EnergyOutputInterval``, SeisSol looks more often, and finds the cells before there are many.
On the CPU, ``SEISSOL_FLOATING_POINT_EXCEPTION=1`` stops the run at the very operation (see :ref:`floating-point-exceptions`).

Wrong results on POWER10
------------------------

The C library glibc 2.39 to 2.41 has functions for POWER10 that overwrite vector registers whose values their callers rely on:
``memchr`` (`bug 33059 <https://sourceware.org/bugzilla/show_bug.cgi?id=33059>`__), ``strcmp`` (CVE-2025-5702), and ``strncmp`` from 2.40 on (CVE-2025-5745).
Programs of all kinds call them, SeisSol e.g. for each number that it writes into its log.
If the compiler has kept a constant in such a register, the constant is wrong from then on, and with it any result.
Version 2.42 is without these functions; distributions have repaired their older versions in updates.
With a glibc that is not repaired, ``GLIBC_TUNABLES=glibc.cpu.hwcaps=-arch_3_1`` in the environment of the run makes it take the functions for older CPUs.

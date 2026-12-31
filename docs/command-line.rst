..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _command-line:

Command line
============

.. code-block:: none

  seissol [-c FILE] [--set SECTION.FIELD=VALUE]... [PARAMETERFILE]
  seissol --check[=REPORT] [--check-depth=DEPTH] [-c FILE] [--set SECTION.FIELD=VALUE]... [PARAMETERFILE]
  seissol --equilibrium [--set SECTION.FIELD=VALUE]... [PARAMETERFILE]

SeisSol computes the waves and the ruptures that a parameter file describes, on as many processes as MPI starts, each with the threads of OpenMP:

.. code-block:: bash

  OMP_NUM_THREADS=16 mpirun -n 4 seissol parameters.par

Where the threads and processes should run, see :ref:`build_run`.
Without ``NEW_BINARY_NAMING``, the executable has the name ``SeisSol_<configuration>``.

Options
-------

.. program:: seissol

.. option:: PARAMETERFILE

  The file that describes the run, see :ref:`parameter-file`; ``parameters.par`` if none is given.
  The paths in it start at the working directory, not at the directory of the file.

.. option:: -c FILE, --checkpoint=FILE

  Goes on from this :ref:`checkpoint<checkpointing>` instead of the initial condition.

.. option:: --set SECTION.FIELD=VALUE

  Gives a parameter in place of the one in the parameter file.
  It can be given several times (see :ref:`parameter-overrides`).

.. option:: --check[=REPORT]

  Checks the run instead of running it, on one process: the parameters, the files they name, the output directory, and the whole mesh with the receivers and the sources in it (see :ref:`parameter-check`).
  Writes a report as JSON to the file ``REPORT``, if one is given.

.. option:: --check-depth=DEPTH

  How far the check goes: ``files`` reads no more than the head of the mesh, ``mesh`` (the default) the whole mesh, and ``model`` evaluates the material model for every cell as well.
  Implies ``--check``.

.. option:: --equilibrium

  Brings the initial stress of the rock into balance with its weight, in place of the run, and writes it to ``<OutputFile>-equilibrium.h5``.
  A run with ``InitialStressFile`` takes it from there (see :ref:`initial-stress`).

.. option:: -h, --help

  Shows the options, and the configurations that the executable was built for.

Exit status
-----------

- 0: the run has reached its end, or the check has found that it can start.
- 1: the command line is wrong, or the check has found that the run cannot start as intended.
- Others: an error has stopped the run, or a signal.
  The end of the log tells which one, and so does the :ref:`run summary<run-summary>`.
  An error that SeisSol finds itself ends MPI with the code 134.

Files
-----

- ``parameters.par``: the default parameter file.
- ``<OutputFile>-...``: the results, in the directory and with the prefix that the parameter file gives.
  Next to them, ``<OutputFile>-summary.json`` tells how the run went (see :ref:`run-summary`).

Environment
-----------

``OMP_NUM_THREADS`` gives the number of threads of each process, and ``SEISSOL_CONFIGURATION`` the configuration, if the executable has several of them and the parameter file names none.
There are many more variables, see :ref:`env_vars`.

.. only:: html

  .. _man-pages:

  Man pages
  ---------

  Four pages of this manual exist as man pages as well:

  - ``man seissol``: this one,
  - ``man proxyseissol``: :ref:`miniapp`,
  - ``man seissol-parameters``: :ref:`parameter-file`,
  - ``man seissol-environment``: :ref:`env_vars`.

  With ``-DBUILD_MAN=ON``, SeisSol builds them with Sphinx, and ``cmake --install`` puts them where ``man`` finds them if the ``bin`` directory of the installation is in the ``PATH``.
  Without a build of SeisSol, ``sphinx-build -b man docs man`` writes them to the directory ``man``, where ``man -l man/man1/seissol.1`` shows them.

.. only:: man

  See also
  --------

  **proxyseissol(1)**, **seissol-parameters(5)**, **seissol-environment(7)**, and the whole manual at https://seissol.readthedocs.io, which has the pages that this one names without a number.

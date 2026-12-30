..
  SPDX-FileCopyrightText: 2024 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Frequent build and running issues
=================================

The following issues appear frequently when trying to compile or to run SeisSol.

Building fails due to missing files
-----------------------------------

Your submodules are probably not fully initialized.
Run ``git submodule update --init --recursive`` when inside the Git repository. In particular, that also works if you have your build directory inside the repository.
It is recommended to run this command after each repository update.

Code generation fails
---------------------

There is unfortunately no general remedy to that, as the problem may lie elsewhere.
For a fast, but stable installation, you can use ``PSpaMM``, ``gemmforge`` and ``chainforge``; all three of them being Python packages.

Then, you will need to set ``GEMM_TOOLS_LIST=PSpaMM`` to avoid any other code generators.

If nothing works, you can also try ``GEMM_TOOLS_LIST=Eigen`` without installing any additional generator. However, be aware that using Eigen
usually comes with a substantial performance penalty against small matrix code generators like libxsmm or PSpaMM; hence, we can only recommend it if nothing else works (or you just want to get a minimal build up and running and your meshes and/or simulations are small enough).

Running SeisSol gives ``SIGILL`` (reason 1)
-------------------------------------------

The underlying reason for this problem is usually that your selected ``HOST_ARCH`` in the CMake file and
the architecture you are running on do not match.

That can happen for example, if:

* Some version of the documentation recommends using ``HOST_ARCH=skx`` which enables some basic AVX512 options. However, most CPUs in personal computers, as well as AMD Epyc CPUs of Zen 3 or older do not support AVX512 to date. To avoid running into this problem, use ``HOST_ARCH=hsw``.
* Check again the system you want to run SeisSol on. Sometimes, for example, login nodes can have a different architecture compared to compute nodes.

To get a working build, choose ``noarch``. If that works, you are good on your local machine by using ``hsw`` (for x86_64 machines)
or ``neon`` (for ARM machines).

Running SeisSol gives ``SIGILL`` (reason 2)
-------------------------------------------

This problem also occurs, if you use the ImpalaJIT backend for easi on AARCH64-based CPUs (64-bit ARM), like e.g. in the latest Apple computers or the Nvidia Grace Hopper Superchip.
The crash usually happens then when reading material parameters, i.e. around the log messages of ``Computing LTS weights.``, or after ``Begin init model.``.

In this case (and also all other cases by now), it is best to use the Lua backend for easi instead.
The ImpalaJIT backend is used for ``!Function`` constructs while the Lua backend uses ``!Lua`` constructs. easi also translates ``!Function`` to ``!Lua`` constructs; use v1.7.1 or later for that (see :ref:`refused_easi`).

.. _refused_easi:

CMake refuses the installed easi
--------------------------------

easi 1.5.0 to 1.7.0 translate the functions in ``!FunctionMap`` to Lua, and some of them compute
something else afterwards, without an error message:

* ``a - b - c`` is computed as ``a - (b - c)``, and ``a - b + c`` as ``a - (b + c)``,
* ``a / b / c`` is computed as ``a / (b / c)``, and ``a / b * c`` as ``a / (b * c)``,
* an assignment to an input variable (e.g. ``x = x - 1000;``) has no effect.

SeisSol then uses wrong parameters. For example, the models of TPV101, TPV104 and TPV105 contain
``x - 15000.0 - 3000.0``, which yields ``x - 12000.0``.

Hence, CMake evaluates such a function with the easi it has found, and stops if the result is wrong.
In that case, let SeisSol build its own easi with ``-DEASI_SOURCE=submodule``, or install easi 1.7.1
or later. The version number alone does not tell, as easi 1.7.1 reports itself to CMake as version
1.7.0.

Simulations that have run with such an easi are affected if a ``!FunctionMap`` of their models
contains one of these expressions. easi before 1.5.0, as well as easi 1.5 built with
``IMPALAJIT=ON``, uses ImpalaJIT instead and is not affected.

CMake warns about easi before 1.5.0 for another reason: up to easi 1.5.1, an ``!EvalModel`` that gets
only some of the points, e.g. below ``!Any`` with a ``!GroupFilter``, writes past the end of an array.
Mostly, SeisSol then crashes when it reads the parameters; at times, it uses wrong ones without a
message. Here as well, use the easi of SeisSol or install easi 1.7.1 or later.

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

The HDF5 files of the output say what the run was, beside its ID, as attributes of their root
group, and the text files of the receivers and fault receivers as lines ``# <name> <value>`` after
``# run-id``: ``seissolVersion`` (the version and the commit of SeisSol), ``parameterFile`` (its
absolute path), ``parameterFileSha256`` (the SHA-256 of its bytes), ``parameterOverrides`` (the
parameters ``--set`` gave, where there are any) and ``evaluationRecords`` (the directory of the
evaluation records of the run, see below).

Communication thread
--------------------

By default, any SeisSol run with more than one MPI rank will use a communication thread to advance the MPI progress engine.
For that, it is required to leave at least one thread vacant in your OpenMP thread placing map, cf. the SuperMUC-NG example below.

If you do not want to use a communication thread, you may set ``SEISSOL_COMMTHREAD=0`` to make SeisSol poll the progress from time to time.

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
single thread per rank, the halo exchange in the task graph does not work with the OpenMP runtime of
LLVM before version 19 (e.g. with Clang 18 of Ubuntu 24.04), which SeisSol recognizes and keeps the
static schedule then. The times of the loops in the summary of the run overlap each other in a task
graph. The watchdog (see below) also watches the work done of each cluster then, and at a stall
reports the exchanges of the task graph in flight.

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

As a result, the partitioning of runs may become non-deterministic, and the initialization procedure may take a little longer, especially when running only on a single node with multiple ranks.
To disable it, set ``SEISSOL_MINISEISSOL=0``.

In a run with several configurations (see :ref:`several_configurations`), a cell costs according to its configuration. With multiple ranks, Mini SeisSol then also times the time, local and neighbor kernels of each configuration of the run on every rank, and takes the median of the ranks for the cost of a cell of each configuration relative to one of the configuration of the run. The partitioning and the LTS clustering weight each cell with it. Without the measurement (on a single rank, or with ``SEISSOL_MINISEISSOL=0``), the relative cost comes from the hardware FLOPs of the kernels, weighted with the size of a real (4 bytes in single precision, 8 in double precision); that estimate sees nothing of the machine.

Persistent MPI operations
-------------------------

Since SeisSol has a static communication pattern which means, we issue the same MPI transfer requests.
Thus, we use persistent MPI communication which may reduce communication latency.

To disable persistent communication, set ``SEISSOL_MPI_PERSISTENT=0``. Then, SeisSol will use ``MPI_Isend`` and ``MPI_Irecv`` instead. To explicitly enable the persistent communication, set ``SEISSOL_MPI_PERSISTENT=1``. Right now, it is enabled by default.

.. _scripts:

Scripts
-------

An easi file is translated into a program, the same as an sderiv module (the easi walker): SeisSol
reads its components and computes what easi computes, in the order easi computes it, so that the
values are easi's to the bit -- those of a grid (``!ASAGI``) the bits of easi 1.7 and later, whose
interpolation an earlier easi's differs from by a few units in the last place. A point that no
component accepts stops the run, as in easi, through a check of the program. The walker translates
every component of easi 1.7: the structural ones (``!Switch``, ``!Any``, ``!IdentityMap``, the
filters, ``!Include``), ``!ConstantMap``, ``!AffineMap``, ``!PolynomialMap``, ``!EvalModel``,
``!LayeredModel``, the grids (``!ASAGI``, ``!SCECFile``), the special components
(``!STRESS_STR_DIP_SLIP_AM``, ``!OptimalStress``, ``!AndersonianStress``, by easi's formulas), the
Impala of ``!FunctionMap`` and the Lua of ``!LuaMap`` (with the Lua frontend, below). A file with
Lua outside the subset of the frontend, or with a grid that SeisSol cannot read, such as one in the
classic format of NetCDF, which is not HDF5, is evaluated by easi; the log says so, and names the
component and the line. A build without easi (``EASI=OFF``) reads all other easi files, and stops
with an error at these. In a grid of ``!ASAGI`` whose nodes are at different distances, the walker
interpolates between the nodes where they are, as easi and ASAGI do from the versions on that know
such grids; earlier ones (without ``ASAGI_HAS_COORDINATES`` in ``asagi.h``) place the nodes at equal
distances between the two ends, which gives other values. The Impala of a
``!FunctionMap`` means what it meant with ImpalaJIT (easi 1.4 and earlier), as in C: ``a - b + c``
is ``(a - b) + c``, an assignment to an input changes it for the rest of the function, every other
variable is local to the function, and ``min``, ``max`` and ``abs`` are ``fmin``, ``fmax`` and
``fabs``. The walker converts it into Lua of that meaning, as easi does again from its fix of the
conversion on, and translates that as the Lua of an ``!LuaMap``. easi 1.5 to 1.7 grouped a chain to
the right, ``a - b + c`` as ``a - (b + c)`` and ``a / b * c`` as ``a / (b * c)``; the walker warns
where a chain meant something else there. ``SEISSOL_EASI=easi`` evaluates every easi file by easi;
``SEISSOL_EASI=check`` compares the program with easi at its first call, and falls back to easi
where they differ -- with easi 1.5 to 1.7, where such a chain or another of its differences
changes a value. At an analytical boundary, which calls it face by face, it compares some of the
later calls as well; in a device build, that boundary runs on the device, and is not compared.

Lua, the ``!LuaMap`` of an easi file and a Lua model (``lua:file`` or a ``.lua`` file), is
translated into a program as well (the Lua frontend), without a Lua VM: the program computes what
Lua 5.4 computes with lmathx, as easi and SeisSol run it, to the bit. Two things may differ: which
zero ``math.fmin`` and ``math.fmax`` give for ``0.0`` and ``-0.0``, and the last bit of a square,
which the program computes as ``x * x``: Lua 5.4 does so for ``x ^ 2``, but calls the C library for
``math.pow(x, 2)``, and Lua 5.3 and earlier for both. An ``if`` on a value of the point becomes a
select of what its branches assign, an early ``return`` or ``break`` a chain of selects,
``c and x or y`` a select; a loop whose bounds the script fixes is unrolled, a function is inlined;
integers and floats are Lua's (``7 // 2`` is 3, the zero of an integer has no sign). Refused, with
the line: a loop whose end depends on the point, ``goto``, recursion, a table index or a string that
depends on the point, metatables, the libraries other than ``math`` (``print`` and ``io.write`` do
nothing), and a function that keeps a value from one point to the next in a global or an upvalue,
which easi and SeisSol leave to the order of the points. Where Lua fails at some points (``error``,
``assert``, arithmetic on ``nil``), a check of the program fails there; where it fails at every
point, the translation does. A Lua model the frontend does not translate stops the run with the line
and why; an ``!LuaMap`` it does not translate easi evaluates.

The scripts that a run evaluates per time step or per output (the analytical and the nonlinear
Dirichlet boundary, the slip rates of ``FL = 36``, the derived outputs) compute in the precision of
the configuration: in binary32 in a configuration of ``f32``, and in binary64 in one of ``f64``. The
scripts evaluated once, at setup (materials, the initial condition, the Dirichlet boundary, the
output regions), compute in binary64. ``precision = 'f64'`` (or ``'f32'``) in the section
``&scripts`` of the parameter file sets the precision of the former for all configurations instead
(by default ``'auto'``, that of each configuration); like every setting that changes the values a
run computes, it is a parameter, not a variable of the environment, and ``--set
scripts.precision='f64'`` gives it for one run. Two cases where binary64 is worth its cost in a
configuration of ``f32``: a time late in a run, which binary32 resolves to about
:math:`6\cdot 10^{-8}` of its value (1.2 µs at 20 s), maybe coarser than a time step; and a formula
that cancels, such as ``1 - cos(x)`` for a small ``x`` (``2 * sin(x / 2) ** 2`` does not). A derived
output with state, and the slip rates of a script that gives the slip, compute in binary64 always.

An sderiv module declares the inputs it reads, with ``in``, and names its outputs, with ``out``:

.. code-block:: text

   in z, material : elastic
   def vs(m : elastic) = sqrt(m.mu / m.rho)
   out def slowness = 1 / vs(material)
   out depth = -z

Its inputs are those the consumer offers at a point: the position, the quantities, the parameters
of the material, as the documentation of each consumer lists them. A record of them has the names
of its type (below): ``in material : elastic`` declares ``rho``, ``mu`` and ``lambda``, which
``material.rho`` and so on read. A name the module neither declares nor defines is an error that
lists all of them, so a misspelt one is found where it is written; a declared input the consumer
does not have is an error as well, whether anything reads it or not. ``out def v = e`` is an output
and a definition, which other expressions read as ``v``; ``out v = e`` is an output only, which may
have the name of an input. The declarations stand in any order.

The outputs may also be functions, whose parameters are the inputs of the module, without ``in``. A
number is the output of the name of the function, and of a record every field is one:

.. code-block:: text

   def density(z) = 2600 - 0.5 * z
   out def material(x, y, z) = {rho = density(z), mu = 1e10 + 2e5 * x, lambda = 2e10}
   out def depth(z) = -z

This module has the inputs ``x``, ``y`` and ``z``, and the outputs ``rho``, ``mu``, ``lambda`` and
``depth``. Its definitions read of the point what they are given, so another module can import it
(below) and call ``material``. A function that keeps a state (below) is an ``out state def``.

A script may also compute a part in binary64 itself, and leave the rest in the precision of the
configuration: in an sderiv module, ``f64(x)`` is ``x`` in binary64 (an input such as ``t`` read as
binary64 from the start), ``real(x)`` in the precision of the configuration, and ``f32(x)`` in
binary32; ``state f64 sum = 0.0`` declares a state in binary64. The operands of an operation have one
type (a number takes the type of the others), with no conversion the script does not write:
``f64(t) - t0`` is an error, ``f64(t) - f64(t0)`` a difference in binary64, and
``real(f64(t) - f64(t0))`` that difference in the precision of the configuration. For example, a
phase late in a run in binary64, and the rest in the precision of the configuration:

.. code-block:: text

   in t
   def amplitude = 0.12
   def frequency = 1.0
   def phase = 2.0 * pi * frequency * f64(t)
   out def v1 = amplitude * real(sin(phase))

Comparisons and logic are operators in an sderiv module: ``x < y``, ``<=``, ``>``, ``>=``, ``==``
and ``!=`` give 1 or 0 (0 where an operand is NaN, except ``!=``); ``not``, ``and`` and ``or`` take
every number but 0 as true, a NaN too; and ``if c then a else b`` gives ``a`` where ``c`` is true
and ``b`` elsewhere. They bind as in Python, ``if`` the least, then ``or``, ``and``, ``not``, the
comparisons, which do not chain (``a < b and b < c``), and the arithmetic. A branch of an ``if`` is
used only at the points that take it, and the second operand of ``and`` and ``or`` only where it
decides: a sample of a grid with ``boundary = "fail"`` there fails only at those points. The core
format has them as ``lt``, ``le``, ``eq``, ``lor`` and ``select``.

An expression may have definitions of its own, values and functions, which it alone reads. They
stand before ``in`` and the value of the expression, in any order, and a name of theirs comes before
the same name outside:

.. code-block:: text

   in t
   def pulse(t0, width) =
     def s = (t - t0) / width
     def bell(v) = exp(-0.5 * v * v)
     in s * bell(s)
   out def v1 = pulse(1.0, 0.1) + pulse(2.0, 0.2)

In an sderiv module, a value may also be a record of named values, ``{rho = 2600, mu = 1e10}``, or
an array, ``[x, y, z]``; a matrix is an array of arrays. ``p.rho`` is a field, ``a[0]`` an element,
whose index the script fixes. Operators and functions take them number by number: a number with
every number of a record or an array, two records field by field, two arrays element by element.
So a function written for numbers takes them as well, and an ``if`` of two records chooses every
field. ``m(x, y, z)`` samples every component of the dataset ``m`` (below), a record of their
names, and ``out p`` gives every field of the record ``p`` as an output of its name -- a material
from a grid below 2 km and from formulas above, say:

.. code-block:: text

   in x, y, z
   dataset m (kind = "asagi", path = "model.nc", components = ("rho", "vp", "vs"),
              interpolation = "linear")
   def lame(p) = {rho = p.rho, mu = p.rho * p.vs ** 2,
                  lambda = p.rho * (p.vp ** 2 - 2 * p.vs ** 2)}
   def shallow = {rho = 2600 - 0.5 * z, mu = 1e10, lambda = 2e10}
   out if z < -2000 then lame(m(x, y, z)) else shallow

For arrays there are ``sum``, ``min`` and ``max`` of one array; ``dot``, ``norm`` and ``cross`` of
vectors; ``matmul`` of matrices and vectors (also ``a @ b``), and ``transpose``, ``trace`` and
``det`` (up to 3 by 3) of matrices; ``eye(n)``, ``len(a)`` and ``range(n)``; and
``[f(v) for v in a]`` is an array of an element per element of ``a``. ``percentile(p, a)`` is the
percentile ``p`` (0 to 100) of the elements of ``a`` (up to 1024 of them, or numbers given one by
one), and ``median(a)`` the percentile 50: what ``numpy.percentile(a, p)`` gives (its method
``linear``), to the bit in binary64, but for the sign of a zero; at an infinity the limit of the
interpolation, and NaN where a value is NaN or ``p`` lies outside [0, 100]. It is one operation of the
program, on every backend the same bits. A definition with parameters may take the name of one of
these functions, which it then hides. The traction on a plane, as a derived output:

.. code-block:: text

   in s_xx, s_yy, s_zz, s_xy, s_yz, s_xz
   def n = [0.6, 0, 0.8]
   def s = [[s_xx, s_xy, s_xz], [s_xy, s_yy, s_yz], [s_xz, s_yz, s_zz]]
   def t = s @ n
   out def normal_stress = dot(t, n)
   out def shear_stress = norm(t - dot(t, n) * n)

Some values a module has to fix, as the form of the program depends on them: an index, a length,
the ``n`` of ``range(n)`` and the initial value of a state (below). Fixed are numbers, lengths, the
elements of ``range(n)``, and what the arithmetic, functions such as ``sqrt``, ``floor`` and ``max``,
comparisons and ``if`` make of them; not ``exp``, ``sin`` and others whose last bits depend on the
math library, nor the conversions ``f64`` and ``f32``. An ``if`` whose condition is fixed is its
branch, and the other is no part of the program, so ``if k == 0 then x else w[k - 1]`` is valid for
the first ``k``, too. A function may ask for a fixed argument, ``n : fixed``, so that one of the
point is an error at the call.

``fold s = c for k in range(n) next e`` is a loop. ``s`` is ``c`` at first and then the ``e`` of the
iteration before, and the value is the last ``e``. It runs over any array, as ``[e for k in a]``
does, and is unrolled as well: every iteration adds its operations to the program. ``s`` keeps the
form of ``c``, where a number stands for every number of ``e``; a record carries several values. The
arguments of a function may be given by the names of its parameters, after those by position:

.. code-block:: text

   in x
   def polynomial(c, x) = fold s = 0 for a in c next s * x + a
   def newton(guess, x, n : fixed) = fold r = guess for k in range(n) next (r + x / r) / 2
   out def v = polynomial([3, 2, 1], x)       # (3 x + 2) x + 1
   out def root = newton(1, x, n = 5)

A script may be as large as the machine can handle, but loops and calls multiply its operations.
SeisSol logs their number, and warns from 10,000 on, as a compiler may take minutes for the kernel;
the warning names the loop or the call that most of them are of. ``sderiv check`` gives the number,
too, and that of the states (below).

A parameter with a signature, ``f : (number) -> number``, takes a function: a definition with
parameters, a function of the language such as ``max``, or a dataset (below), ``m`` or ``m.rho``, by
its name. So a scheme does not depend on the equation it solves, nor a material on whether the
velocities come from a grid or from a formula. The signature is checked where the function is given.
``n`` in ``number[n]`` is the length of the argument, if nothing else has that name, and the same
wherever it stands. A mass on a spring on the ground, say, its displacement against the ground and
its velocity, which are a state (below), and the largest displacement, for 1 Hz and 5 % damping:

.. code-block:: text

   in v1, dt
   def heun(f : (number[n], number) -> number[n], x : number[n], u, h) =
     def k = f(x, u)
     in x + h / 2 * (k + f(x + h * k, u))
   def oscillator(x, v) = [x[1] - v, -39.5 * x[0] - 0.63 * (x[1] - v)]
   def x = state x = [0, 0] next heun(oscillator, x, v1, dt)
   out def spectral_displacement = state s = 0 next max(s, abs(x[0]))

A state is a value kept from one call to the next at every point. ``state s = 0 next max(s, v)`` is
an expression of one: after ``next``, ``s`` is its value of the call before, the fixed one after
``=`` in the first call, and what stands after ``next`` is kept and is the value of the expression.
An array or a record is a state per number, and a number after ``=`` stands for every number after
``next``. A function whose value has a state is a ``state def``, and every call of it keeps its own:

.. code-block:: text

   in v1, v2, v3, dt
   state def largest(v) = state s = 0 next max(s, abs(v))
   state def window(x, n : fixed) =           # the last n values, the newest first
     state w = [0 for k in range(n)] next [if k == 0 then x else w[k - 1] for k in range(n)]
   def t = state s = 0 next s + dt
   out def pgv = largest(sqrt(v1 * v1 + v2 * v2 + v3 * v3))
   out def pgv_late = state s = 0 next if t > 5 then max(s, abs(v3)) else s
   out def mean = sum(window(v3, n = 4)) / 4

Every call updates every state at every point, so a state may not stand in a branch of an ``if``
that depends on the point: a definition before the ``if`` has it, and the branch reads that. A state
nothing reads is not kept. The name of a state, which the normal form (below) has, is what leads to
it, ``pgv.largest.s`` or ``mean.window.w[0]``; a second call of a function in one definition is
``largest~2``, so a definition of its own gives a state a name that does not change with the others.
A state the whole module reads is declared as in the core format, ``state peak = 0`` and ``next peak
= max(peak, v)``: ``peak`` is the value of the call before, wherever it stands.

When a program is called is up to SeisSol, which gives the time since the call before as ``dt``. Only
a script of the wavefield or of the free surface output may say it itself, by ``every`` in the head of
its output (see :ref:`there <script_every>`). A function that is right for one interval alone asks
for it in the same way; a call of it in a program with another interval, or with none, is an error.
The mean over the last ``width`` seconds, say, with the library ``signal`` (below):

.. code-block:: text

   in v3
   import signal
   state def mean(x, width : fixed, h : fixed) every h =
     def n = round(width / h)
     in sum(signal.window(x, 0, n)) / n
   out def v3_mean every 0.1 = mean(v3, 1, 0.1)

A type names the form of a value: ``type velocities = {rho, vp, vs}`` is a record of three numbers,
``number[3]`` an array of three, and a field may have a type, ``{material : elastic, normal :
number[3]}``. The materials of SeisSol are types of their parameters -- ``elastic``, ``acoustic``,
``viscoelastic``, ``viscoacoustic``, ``anisotropic``, ``poroelastic`` and ``plasticity``, in the
order of their material files. ``e : t`` is ``e`` as a value of ``t``: SeisSol checks that it has
the fields of ``t``, and keeps only those, in the order of ``t``. An input, a definition, its
parameters and an output may give a type; ``out e : elastic`` gives the parameters of an elastic
material, and a missing one is an error that names it:

.. code-block:: text

   in x, y, z
   type velocities = {rho, vp, vs}
   def lame(p : velocities) : elastic =
     {rho = p.rho, mu = p.rho * p.vs ** 2, lambda = p.rho * (p.vp ** 2 - 2 * p.vs ** 2)}
   out lame(m(x, y, z)) : elastic

A module may import others: ``import stress`` a module of the library of SeisSol, and
``import "lib.sderiv" as lib`` a file, relative to the module importing it, whose definitions,
types and datasets it reads as ``lib.f(x)``, ``lib.v``, ``lib.t`` and ``lib.m.rho(x, y, z)``. A
module imported declares only definitions, types, datasets and imports; its definitions read their
parameters, the definitions and datasets of their module and constants, not the inputs of the
point. The path of a dataset is relative to the module that declares it, and only the datasets
that are sampled are read. So a velocity model may be a module of its own, with its file and what
is computed of it. An ``out def`` is a definition too, so a model whose outputs are functions may be
imported by another one. The library has:

- ``stress``: ``str_dip_slip_am``, ``optimal`` and ``andersonian``, the stress of easi's special
  components ``!STRESS_STR_DIP_SLIP_AM``, ``!OptimalStress`` and ``!AndersonianStress``, to easi's
  bits, as records of the type ``stress.normalized`` (``b_xx`` to ``b_xz``); their arguments are
  records of easi's parameters;
- ``rock``: ``gassmann``, the elastic material of a poroelastic one with the fluid locked in its
  pores (the undrained moduli of Biot and Gassmann);
- ``rotation``: ``matrix(strike, dip, rake)``, in degrees, the rotation of SeisSol's point sources,
  and ``rotate(m, r)``, the tensor ``m`` of the fault in x, y and z;
- ``motion``: ``angles(n)`` and ``rotated(a1, a2, angles)``, the horizontal motion along each angle;
  and of the largest motions along the angles, ``rotd50(peaks)``, their median, and
  ``gmrotd50(peaks)``, the median over the angles below 90 degrees of the geometric mean of the
  peaks 90 degrees apart (Boore, Watson-Lamprey and Abrahamson 2006);
- ``signal``: what a value was in the calls before, as functions with state, of numbers and of
  arrays. ``last(x, c)`` is the value of the call before (``c`` in the first), ``peak(x)`` the
  largest ``|x|`` so far, and ``window(x, c, n)`` the array of the last ``n`` values, the newest
  first. ``highpass(u, fc, h)`` and ``lowpass(u, fc, h)`` are the Butterworth filters of the second
  order with the corner ``fc``; ``h`` is the time since the call before, which may vary, and with
  equal steps the filters are those of SciPy and ObsPy. Their step is a function, too, for a filter
  that pauses, say: ``state s = signal.butterworth_rest next if active then
  signal.butterworth_step(s, u, fc, h) else s``, of which ``s.low`` and ``s.high`` are the two.
  ``zerophase(u, fc, h, n)`` and ``zerophase_peak(u, fc, h, n)`` filter without a shift of phase, in
  a program that is called every ``h`` (see :ref:`ground_motion_outputs`).

RotD100 and RotD50 of the velocity, say, as a derived output with a state per angle:

.. code-block:: text

   in v1, v2
   import motion
   import signal
   def peaks = signal.peak(motion.rotated(v1, v2, motion.angles(180)))
   out def rotd100 = max(peaks)
   out def rotd50 = motion.rotd50(peaks)

Records and arrays are resolved when the module is read: the program computes the numbers a module
written number by number computes, in the same order, to the same bits.

A script may read a dataset, such as a data grid: an array on a uniform Cartesian grid in a
NetCDF file, read as ASAGI reads it (axis 0 is the dimension that varies fastest in the file). In
an sderiv module,

.. code-block:: text

   dataset m (kind = "asagi", path = "model.nc", components = ("rho", "mu"),
              interpolation = "linear")

declares the dataset ``m`` of the variable ``z`` of the file, with the components ``rho`` and
``mu``, and ``m.rho(x, y, z)`` samples it; ``variable = "data"`` reads the variable ``data``. The
core format of sderiv states every attribute, ``variable`` and ``boundary`` too; an sderiv module
may leave out those two, whose defaults are ``"z"`` and ``"clamp"``. A dataset gives the attributes
of its kind and no others: an ASAGI file its ``path`` and ``variable`` (and maybe ``axes`` and
``time``), a SCEC file its ``path``, a table its ``path`` and ``coordinates``, an inline grid its
``knots`` and ``values``.

``interpolation`` is ``"nearest"``, ``"linear"``, ``"cubic"``, ``"previous"`` or ``"next"``; with
``boundary = "clamp"`` a coordinate beyond the grid samples its boundary, with ``"fail"`` it is an
error where the sample is used. A sample in a branch of a select that a point does not take (in a
layer it is not in, say) neither fails there nor counts as beyond the grid in the evaluation
record; and a backend computes what a branch alone uses only for the points that take it, where it
weighs enough to be worth a branch of the code: a model with a grid per layer samples at a point
the grid of its layer. ``"previous"`` takes the value of the last node below the coordinate,
``"next"`` that of the first node at or above it: a coordinate on a node belongs to the cell below
it, as in easi's ``!LayeredModel`` (``lower`` and ``upper``). Both may be given per axis, as a
tuple of one per axis (``interpolation = ("linear", "previous")``).

The components of an ASAGI file are read by position, as easi reads them: the first component the
script names is the first member of the compound of the file, and so on. Where the file names its
members otherwise -- in another order, by other names, or more of them -- SeisSol warns, once per
grid: ``components = ("rho", "lambda", "mu")`` of a file of ``rho``, ``mu`` and ``lambda`` reads
the file's ``mu`` as ``lambda``.

The nodes of an axis lie at the coordinates of its coordinate variable, the variable that has the
name of the dimension; those of a dimension without one lie at 0, 1, 2 and so on. The coordinates of
a file may increase or decrease: SeisSol turns an axis round that decreases, with its values, so
that for a script (and for ``"previous"`` and ``"next"``) every axis increases. Coordinates that do
neither are an error. The distances of the nodes may differ as well, which the script has to say:
``axes = ("uniform", "knots")`` declares the second axis of a file as knots, at most 2^24 of them,
among which a sample finds its cell by a binary search of a fixed number of steps. An axis whose
distances differ by more than the rounding of the file, and that is not declared so, is an error; it
names the axis and the declaration that fits the file.

A grid may also give its data itself, a table of layers, say:

.. code-block:: text

   dataset layers (kind = "inline", components = ("rho", "mu"),
                   knots = ((-3000, -2000, -1000)),
                   values = ((3000, 40),
                             (2700, 20),
                             (2600, 10)),
                   interpolation = "previous", boundary = "clamp")

``knots`` has a tuple of knots per axis, ``values`` the values at the nodes, nested as the axes: a
tuple of the nodes along the last axis, each a tuple along the axis before, and so on to axis 0,
each node a tuple of its components -- the order of a NetCDF file. Of two axes, ``x`` with the
knots ``(0, 1, 2)`` and ``z`` with ``(10, 20)``, the values are a row per knot of ``z``:
``(((1, 2), (3, 4), (5, 6)), ((7, 8), (9, 10), (11, 12)))`` for two components. The data is part of
the program (its fingerprint and its normal form), as its constants are. Every axis of an inline
grid is knots.

Between knots, ``"nearest"`` changes from one to the next in the middle between them, and
``"cubic"`` is, in every cell, the polynomial of third degree through its two nodes whose slopes
there are those of the parabolas through three nodes each, as in easi; at equal distances it is
Keys' cubic convolution, which ``"cubic"`` is on a uniform axis. Beside a cell in which the values
jump, it overshoots by up to 7 % of the jump at equal distances, and by more than the jump itself in
a cell eight times as long as the one with the jump; ``"linear"`` stays between the values of the
nodes. The linear interpolation of a grid is ``(1 - s) v0 + s v1`` on every axis, of knots or
uniform, which differs from easi's layered model (slope and intercept per layer) by a few ulp; the
steps give the same values.

A table in a text file is a grid as well:

.. code-block:: text

   dataset profile (kind = "table", path = "profile.csv", coordinates = ("depth"),
                    components = ("rho", "vs"), interpolation = "linear")

A first line names the columns, then a row per line, the fields separated by spaces or commas;
``#`` starts a comment. The numbers are those of sderiv, decimal or hexadecimal (``0x1.8p+1``),
read with correct rounding. The columns of ``coordinates`` are the axes, axis 0 first: the knots of
an axis are the distinct values of its column. Every row is a node, and every node of the grid the
knots span is given once, in any order; a table that is no grid is an error that names the node.
``components`` names the columns that are the components, in the order of the grid; other columns
are not read. Every axis of a table is knots. Rank 0 reads the file, and gives the grid to the other
ranks. The points of ``sderiv eval --points`` are a file of the same kind.

A SCEC file of fault parameters, the input file of the SCEC benchmarks TPV16 and TPV17 as easi's
``!SCECFile`` reads it, is a dataset of the kind ``"scec"``: ``dataset f (kind = "scec", path =
"tpv16_input_file.txt", components = ("mu_s", "mu_d"), interpolation = "linear")``, sampled as
``f.mu_s(x, z)``. Its nodes lie where their indices put them, on a uniform grid from 0 to the lengths
of the header, axis 0 along strike; the coordinates of a line are not read. A line has ten values,
and ``components`` names those the grid reads, in any order: ``s_normal``, ``s_strike``, ``s_dip``
(the normal stress and the shear stresses along strike and along dip), ``s_strike_over_s_normal``
and ``s_dip_over_s_normal`` (their ratios to the normal stress), ``mu_s`` and ``mu_d`` (the static
and the dynamic coefficient of friction), ``d_c`` (the critical slip distance), ``cohesion``, and
``forced_rupture_time``. Every node is given once. Rank 0 reads the file, and gives it to the other
ranks.

Data on the mesh is a dataset of the kind ``"cells"``: a row of values per cell of the mesh, in the
order of the cells in the mesh file, in an HDF5 dataset whose first axis they are -- in the mesh
file itself or in another file, from preprocessing or from an earlier run on the same mesh:

.. code-block:: text

   dataset pre (kind = "cells", path = "material.h5", variable = "material",
                components = ("rho", "mu", "lambda"))
   out def rho = pre.rho
   out def mu = pre.mu
   out def lambda = pre.lambda

``pre.rho`` is read without coordinates: it is the value of the cell of the point, the same at
every point of the cell, which is exact where SeisSol needs the material per cell anyway. A row has
a value per component, in their order (a dataset of one dimension is one component). Every rank
reads a part of the rows and gives them to the ranks of their cells, the ghost cells too, once
before it computes the time steps and once before it sets the materials. For now only the
materials read data on the mesh (with the plasticity); another script that reads it is an error that
names the dataset. In the core format and to SeisSol, ``pre.rho`` is the input channel of that
name, after all other inputs: a program can be evaluated with its values given as inputs.

A Lua model declares its grids in ``M.field_specs``, a table of field specs, each a table of the
attributes of a dataset of sderiv: ``file`` is its path and ``parameters`` its components, and the
knots and the values of an inline grid are nested tables, as sderiv nests them. Where a field spec
gives none, the interpolation is linear, the boundary clamps, and the variable of an ASAGI file is
``z``. ``fields.<name>:sample(...)`` gives one value per parameter:

.. code-block:: lua

   M.field_specs = {
     { name = "m", kind = "asagi", file = "model.nc", variable = "data",
       parameters = {"rho", "vp", "vs"} },
     { name = "layers", kind = "inline", parameters = {"qp", "qs"},
       knots = {{-3000, -1000}}, values = {{120, 60}, {80, 40}}, interpolation = "previous" },
   }
   function M.evaluate(fields, x, y, z)
     local rho, vp, vs = fields.m:sample(x, y, z)
     local qp, qs = fields.layers:sample(z)
     ...
   end

``time = k`` makes axis ``k`` time, which must be the slowest dimension of the file, i.e. the last
axis, and whose coordinates must increase, at equal distances: the script passes the time as that
coordinate, and SeisSol keeps a window of slices along it in memory, which it moves at
synchronization points as the simulation advances. For example, the velocity of a wall (the
nonlinear Dirichlet boundary) from a time series ``v(t)``:

.. code-block:: text

   in t
   dataset w (kind = "asagi", path = "wall.nc", variable = "v", components = ("v1"),
              interpolation = "linear", time = 0)
   out def v1 = w.v1(t)

How long the windows are is set in the ``&datafield`` block of the parameter file:
``windowmemory`` (MiB for all of them per rank, by default 1024) or ``residentslices`` (slices
per window); the time between synchronization points follows from them and from the time step of
the file. The grid computes its samples in binary64, as easi's ASAGI component does, whatever the
precision of the script: the coordinates are converted to binary64, and the sample back to the
precision of the script; the cells and the positions of the elements it reads are whole numbers.
SeisSol writes a sample out as the operations it consists of -- the cells and the weights of the
stencil, the elements and their products -- so the compiled CPU kernels, the kernels on a GPU and
the interpreter all compute it the same way, to the same bits, and two samples of one grid at the
same point (``m.rho`` and ``m.mu``, say) share the cells, the weights and the positions. On a GPU,
the kernel reads a copy of the grid on the device, which SeisSol makes when it prepares the kernel
and updates where the window moves. The window holds the slices of the times from one
synchronization point to the next, and a sample checks that it holds those its time needs: a script
that samples the grid at other times (``w.v1(t + 0.5)``, say) stops the run with an error, unless
``residentslices`` keeps all slices of the file in memory.

A module that starts with the line ``#!sderiv 1`` is read in the core format of sderiv, the
explicit form that tools and other frontends write: every value is a number and a definition
(``def t0 = x * y``), an output reads ``out u = t0``, a state is declared with its initial value
(``state s = 0``) and given its value for the next call (``next s = t0``), and a dataset states all
of its attributes, as above. There are no constants such as ``pi``; a relative path of a dataset is
relative to the file, and an error names its line and column.

Every core file is also a module of the full language: without its header, it reads as the same
program. The full language has the declarations of the core format for that -- ``in``, ``next``,
``out u = ...``, ``meta`` and names in backquotes -- and both reserve the same words, which only a
name in backquotes may be. What a module declares comes before what the language has: with
``in pi``, ``pi`` is the input, not
the constant, and a definition ``max`` without parameters is read where ``max`` is, while
``max(a, b)`` stays the function.

``g`` is an input that SeisSol gives every script (``in g``): the gravitational acceleration of the
parameter file (``GravitationalAcceleration`` in ``&equations``, by default 9.81), which differs in
scaled units (:doc:`scaling`). ``ssol.g`` in a Lua model is that input as well. A program that SeisSol
evaluates has the value in place of the input, so its normal form and its fingerprint have it.

A program keeps where its definitions, states and outputs come from. The full language writes it
into the normal form as ``meta line = "t4", "model.sderiv", 12, 9``: the name of a definition,
state or output (that of a definition being its name in the normal form), the file, and the line
and column where the construct starts that it was translated from; a name may have several, since
equal expressions are one definition. A core file keeps its ``meta line``\ s through the normal
form, and the program through its rewrites; they are no part of its fingerprint. A point that does
not meet a check, the check of a backend, the evaluation records and the command line tool name
them: ``... does not meet the check of the program (from model.sderiv:4:7)``.

A core file that a tool generated may record what it was generated from, with the SHA-256 of each
file: ``meta source = "model.py", "sha256:..."``, ``meta depends = "layers.csv", "sha256:..."``
(paths relative to the core file), the ``meta command`` that generates it again, and the hash of
its own body, ``meta body = "sha256:..."``. SeisSol compares them when it reads the file: a source
or a dependency that has changed since is an error that names the command
(``SEISSOL_SDERIV_STALE=warn`` makes it a warning), one that is not there a note, and a body that
was edited after it was generated a warning.

A model may also be written in Python, with the package ``seissol`` in ``python/`` of SeisSol
(``pip install ./python``): a function of the inputs of a point, its parameters, that returns its
outputs by name, and that computes with NumPy -- it runs as written on arrays, for plots and
tests, and is traced into a core file:

.. code-block:: python

   import numpy as np
   from seissol import sderiv as sd

   layers = np.loadtxt("layers.csv", delimiter=",")

   @sd.model
   def material(x, y, z):
       depth = -z
       if depth > layers[0]:
           rho = layers[1]
       else:
           rho = layers[2]
       vs = 3000.0 + 0.5 * depth
       return {"rho": rho, "mu": rho * vs**2, "lambda": 2.0 * rho * vs**2}

``python -m seissol.trace material.py`` writes ``material.sderiv`` next to it, and the parameter
file names the model, ``MaterialFileName = 'python:material.py'`` (or the file itself): SeisSol
reads the core file next to the model, which has to record the model as its source, and stops
where the model or a file it read (``layers.csv``) has changed since, with the command that
writes the core file again. A file that a C extension reads (through ``netCDF4``, say) is declared
with ``sd.depends(path)``.

A trace makes every operation on a value of the point an operation of the program, with the bits
NumPy gives: ``np.minimum`` and ``np.maximum`` (which pass on a NaN), ``np.fmin``, ``np.fmax``,
``np.remainder`` and ``%``, ``np.sign``, ``**`` (``x**2`` a square and ``x**0.5`` a square root, as
NumPy computes it for an array), ``np.where``, ``np.select``, ``np.clip``, the comparisons and
``& | ~``, and the functions of the maths library (within its accuracy). A branch on a value of
the point takes both ways, merged at every point as Python takes them there: an ``if`` (with a
``return``, a ``break`` or a ``continue`` in it), a conditional expression, ``and``, ``or``,
``not``, a chained comparison, ``min()``, ``max()``, ``any()`` and ``all()`` -- for that, the model
is converted from its source, with the functions defined in it, and a function it calls from
elsewhere is converted with ``@sd.function``. An ``assert`` or a ``raise`` in a branch becomes a
check of the points that take it, as a function that ends without a ``return`` at some points. A
name that a branch assigns on one side only fails where it is used after it, as does a ``while``
loop on a value of the point, the use of one as a number of Python (``math.sqrt``, ``float()``),
and the functions of NumPy the program has no exact counterpart for (``np.round``, ``np.fmod``,
``//``), each with the line of the model. A parameter with a default is a constant of the model.
``@sd.model(state={"peak": 0.0})`` declares a state, which the parameter of its name reads and the
output of its name gives the next value of; ``@sd.model(every=0.1)`` the interval of the calls;
``sd.check(condition, message)`` a check; ``sd.percentile`` and ``sd.median`` the operation;
``sd.dataset(path, components, ...)`` a dataset, a relative path relative to the model, sampled as
``g.rho(x, y, z)`` -- or, of the kind ``"cells"``, data on the mesh, read as ``d.rho``, which has
values only in SeisSol. Outside of a trace, a dataset is sampled by the program SeisSol samples it
with, through the module ``sderiv`` of a build with ``-DSDERIV_PYTHON=ON``, as is
``material.evaluate()``, which gives the values of the program itself.

.. _script_checks:

A module may check its points: ``check le(z, 0), "no material above the surface"`` (in either
form) stops the run at a point where the condition is zero, with the message, the point and its
inputs. A NaN counts as true, as every value other than zero. A script is checked wherever it is
evaluated: most at setup (materials, the initial condition, the output regions) or at a time
mirror, and three kinds in the time loop:

- the boundaries at every time point of the quadrature of a time step,
- the slip of ``FL = 36`` at the end of every sub-step, and at its start as well if the script gives
  the slip and not its rate,
- the derived outputs after the steps they follow, at their calls if they say when these are
  (``every``), or when they are written if they neither do nor keep a state.

There, the message has the coordinates and the time, and for a derived output the cell and its side
too. A CPU stops the run at once. A GPU computes on until the next outputs or checkpoints are due,
and the run stops before any of them is written, with one of the points that failed. So nothing is
written that was computed after a failed check. A derived output that is computed when it is written
is checked then; a checkpoint of the same time may exist already.

In an sderiv module, a check may also stand among the definitions of an expression, so that a
function says what it is defined for:

.. code-block:: text

   in x, y, z
   def wave_speed(modulus, rho) =
     check rho > 0, "the density of a wave speed is positive"
     in sqrt(modulus / rho)
   def smooth(w : number[n]) =
     check n > 2, "at least three values are smoothed"
     in [(w[k] + w[k + 1] + w[k + 2]) / 3 for k in range(n - 2)]
   def rho = 2700 + 0.1 * z
   out def vs = if z < 0 then wave_speed(3e10, rho) else 0
   out def m = smooth([x, y, z])[0]

Such a check counts where the value of the expression is used: that of ``wave_speed`` here only at
the points below the surface. A condition that does not depend on the point, as the one of
``smooth``, is decided when the module is loaded, so every script may call a function with one; if
it does not hold, the error names the call. So does the message of a point that does not meet a
check: it has the line of the check, and those of the calls that lead there.

SeisSol does not test what cannot fail. Before the first step, it computes for every operation of a
script of the time loop which values it can have: from the box around the mesh, the simulated time,
the least and the greatest value of each parameter of the material, and the values of the datasets;
those of a state after any number of steps. Where the box as a whole tells too little, it is split.
A check that holds for all these values is left out, and the log says how many are. The checks
before it are taken to hold there, since a point that fails one gets no further. All others are
tested at every point, so that a run accepts the same points as it would without this. What stays
open is, for example, a check of a velocity, one that depends on a division whose divisor may be
zero, and one that only just holds: a function of the maths library may be off in the last digits,
so ``1 - (r / R)**3 >= 0`` is open at ``r = R``, while ``1 - (r / R)**2 >= 0`` is proven, since a
square is a product.

``sderiv check``, a command of the tool described below, shows that for a single script, given the
values of its inputs: numbers and ranges ``from:to``, separated by commas. An input that is not given
may have any value. For ``app/Sderiv/Checks.sderiv`` of the source code, it prints:

.. code-block:: text

   $ sderiv check Checks.sderiv x=-1e5:1e5 z=-2e4:0 group=1,2,5
   program 69e1279da029a3b6, f64
     inputs:  x = -100000 to 100000, y (any value), z = -20000 to 0, group = 1 or 2 or 5
     outputs: rho, mu, lambda, vs
       rho = 2600 to 1e+09 (from Checks.sderiv:23:5)
       mu = 2.7e+10 to 3.2e+10 (from Checks.sderiv:24:5)
       lambda = 3e+10 (from Checks.sderiv:25:5)
       vs = 5.19615 to 3508.23 (from Checks.sderiv:26:5)
     size:    15 operations
     checks:  4: 2 hold, 1 is open, 1 fails
       holds "no material above the surface" (from Checks.sderiv:13:9)
       fails "a group with a material" (from Checks.sderiv:14:18) at group = 5
       open  "the bump is finite" (from Checks.sderiv:17:12): `x - 15000` may be 0 in
             `3000 / (x - 15000)` (from Checks.sderiv:16:1)
       holds "the density of a wave speed is positive" (from Checks.sderiv:20:13,
             Checks.sderiv:26:14)

For all scripts of a run and for its mesh, ``SeisSol --check`` does the same before the run (see
:ref:`parameter-check`).

At its first call, a compiled kernel is compared with the interpreter, which evaluates the script as
written at some of the points of the call (the pool, see below); the log says whether the two agree.
What is compared are the values as stored: the slip rates of a script that gives the slip are
computed in binary64, but stored in binary32 in a configuration of ``f32``. On the CPU both give the
same bits: they call the same maths functions, whatever compiler builds the kernel, and both keep
the subnormal numbers, also in a build that takes them for zero elsewhere (one with icpx, nvc++ or
``-ffast-math``). A GPU deviates in two ways. It computes a product and the sum it goes into as one
fused multiply-add, wherever nothing else reads the product: the script decides where, not the
compiler of the GPU, so that the interpreter can evaluate it the same way. And its maths library is
another one (through OpenCL in binary32, so are its division and its square root). So each value has
a tolerance: twice the largest deviation from the script as written of eight evaluations by the
interpreter, with the fused multiply-adds of the kernel and with every function of the maths library
off by up to four ulp (through OpenCL in binary32 by as much as OpenCL C allows it, up to 16 for
``pow``); where the kernel lies beyond that, up to 504 more evaluations may widen it. It is at least
the smallest normal number of the type, below which a GPU may give zero. A point where one of the
evaluations decides a ``select`` otherwise counts as unstable. A kernel that still deviates stops
the run with the point and both values (``SEISSOL_EXPR_CHECK=warn`` lets it go on with a warning,
``off`` skips the check). ``strict = 1`` in ``&scripts`` makes a GPU compute the scripts as written,
at some cost of throughput: without fused multiply-adds, and with division and square root correctly
rounded also through OpenCL, so that only its maths library makes its values differ from those of
the CPU -- for a run compared with a CPU run, where a condition near its threshold or a state that
accumulates would otherwise decide or sum otherwise. The scripts evaluated once, at setup, run on
the host, with the bits of the interpreter, on every build.

For the check of a kernel on a GPU, SeisSol copies back what the points of the pool read -- their
inputs, the states before the call, and for a derived output the coefficients of their cells -- and
what the kernel wrote, the next states included. Where the wave field starts from rest, the first
call of a script may have nothing but zeros to compare. So the kernel is compared again, at the
points of the sample: at the 1st, 2nd, 4th, 8th and so on of the later calls that reach them. A
deviation there is a warning. A call that a graph of a GPU replays is none of these.

Every rank writes an evaluation record of every program a kernel evaluates into the directory
``<prefix>-records`` next to the outputs, one file per program, backend and rank, named after the
fingerprint of the program: the program in the normal form of the core format, the build (version
and commit of SeisSol, compiler, maths library), the settings of ``&scripts`` and the variables
``SEISSOL_EASI`` and ``SEISSOL_EXPR_CHECK`` where they are set, the backend, the compute type and,
where it is another one, the type an output is stored in, what the check of a compiled kernel found,
and a sample of the points of its first call, with their inputs and the outputs of the interpreter
and of the kernel (and their tolerance on a GPU), in hexadecimal. A point is identified by the
global id of its cell or fault face and its index in it, where the consumer gives one (the material,
plasticity, fault parameters and the scripted initial condition do), else by its index in the call.
The kernel is checked at the pool of the call: its 4096 points (1024 on a GPU) of the smallest hash
of their identity, and the points that the rules over all points of the call choose. The sample is
chosen from it: the 64 points of the smallest hash, in every group the two of the smallest, per
output the points of its smallest and its largest value (over all points of the call, by what the
kernel wrote), per ``select`` the point of the smallest hash where it takes either branch, and the
points where the kernel deviates most. Chosen so, the samples of all ranks hold that of the whole
run, whatever its partition.

An output that a program computes says so: in the wave field and the free surface output (VTKHDF,
or XDMF with HDF5), the dataset of every variable has the attribute ``sderivFingerprint``, the
fingerprint of the program as it was written, and ``sderivDefinitions``, the normal form of what
computes the variable -- the definitions, inputs, grids and states it reads, with a contraction
read as an input ``matrix.block`` (with several configurations, one per configuration where they
differ). The built-in variables are computed by a program too. The record of the program a kernel
evaluates for an output, which SeisSol rewrites for the data of the output first, names the program
as written in its head, ``source = program <fingerprint> of the wave field output``.

A record describes the grids of its program as well: per grid its file, the SHA-256 of the file,
the variable and the components (an inline grid is in the program), and per axis the name of its
dimension in the file, the attributes ``units``, ``positive`` and ``standard_name`` where the file
has them, and the geometry as SeisSol derives it (of an axis of knots, the first and the last knot);
and how many points of the pool lie beyond the volume of the grid, per axis and side,
which shows a grid in another coordinate system, or with depth for height. The first rank hashes a
file as it loads it, and keeps the hash in the cache of ``SEISSOL_EXPR_CACHE`` by the path, the size
and the time of modification of the file, so that a run reads a large file once more only where it
changed; ``SEISSOL_EXPR_GRID_HASH=off`` hashes none.

For a program with state, a point has its states before the call and the next states as well.
The contractions of a program that a consumer binds to the coefficients of the cells (a derived
output) are kept as inputs, with their values at the points, so that the program replays without
the coefficients.
A program called repeatedly (every time step, say) ends its record with the last call that reached
the points of its sample, which SeisSol evaluates again with the interpreter at the end of the run;
on a GPU, with the last one that it compared.
Where a consumer makes something of the values of a program -- the material of a cell, averaged
over its points --, the record has that too, at the points of the sample.

The command line tool ``sderiv``, built and installed next to SeisSol, reads these records:
``sderiv replay <records>`` evaluates the sample of each again with the interpreter of its build
and compares bit for bit, ``sderiv merge -o <directory> <records>`` merges the records of the ranks
into the sample of the whole run, and ``sderiv diff`` compares two records of one program, of two
runs, at the points they share. It also checks a program (``sderiv check``, see above), prints it in
the normal form of the core format (``sderiv print``), evaluates it at points (``sderiv eval``) and
compares two programs (``sderiv compare``). It runs on one process, without MPI.

The same from Python: a build with ``-DSDERIV_PYTHON=ON`` (which needs pybind11) makes the module
``sderiv`` next to the binaries. ``sderiv.load(path)`` reads a program of sderiv or a Lua model,
``sderiv.compile(text)`` one of text, and ``sderiv.load_easi(path, parameters)`` the program the
easi walker makes of an easi file. A program has its ``inputs``, ``outputs``, ``states``, number
of ``operations``, ``fingerprint`` and ``meta``; ``core()`` gives it in the normal form,
``validate()`` checks it, and ``evaluate`` computes its outputs with the interpreter, at points
given as NumPy arrays (a number at every point), by the bits of SeisSol's CPU backends:

.. code-block:: python

   import numpy as np
   import sderiv

   program = sderiv.load("material.sderiv")
   values = program.evaluate(x=np.zeros(3), y=0.0, z=np.array([-3000.0, -1000.0, 0.0]))
   print(program.fingerprint, values["rho"])

A program with state is called with ``step(inputs, states)``, which gives the outputs and the next
states. An error of a source raises ``sderiv.Error``, a ``ValueError`` with the ``file``, the
``line`` and the ``column``; a point that does not meet a check of the program raises
``sderiv.EvaluationError``. The module does not start MPI. In a program that uses it (through
``mpi4py``, say), every process reads the datasets by itself.

The compiled CPU kernels are built at run time by ``SEISSOL_EXPR_CXX`` (by default ``c++``) with
``SEISSOL_EXPR_CXXFLAGS`` (by default
``-O3 -fno-fast-math -ffp-contract=off -fno-math-errno -fopenmp-simd -march=native``, on ARM with
``-mcpu=native`` instead). They are kept across runs in the directory ``SEISSOL_EXPR_CACHE`` names,
by default ``seissol/expr`` in ``$XDG_CACHE_HOME`` or ``~/.cache``; ``SEISSOL_EXPR_CACHE=off``
compiles them in every run. An entry is the kernel and all it was compiled from: the source, the
flags, the compiler, and with ``-march=native`` the processor, so that nodes of another kind compile
their own. With ``SEISSOL_EXPR_DUMP`` naming a directory, SeisSol writes the sources it generates
there, and for CUDA the PTX that NVRTC makes of them.

The device kernels are compiled at run time as well: by NVRTC (CUDA), HIPRTC (HIP), or through the
experimental ``kernel_compiler`` extension of SYCL as OpenCL C (oneAPI, with ``ocloc``). A kernel
takes its arguments by value up to what the target allows: 4096 bytes for CUDA and HIP, 1024 for
OpenCL; beyond that -- a program with a few hundred states, which take five fields each, say -- it
takes them through device memory, copied there once per layer, with the values that change from
call to call (the time, say) by value. ``SEISSOL_EXPR_GPU_ARGUMENT_LIMIT`` sets that limit in bytes;
``0`` sends the arguments of every kernel through device memory, which tests that way on any
device.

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

Two further variables are, for historic reasons, named ``XDMFWRITER``; they are
also accepted with a ``SEISSOL_IO_`` prefix, which is the name to use:

* ``XDMFWRITER_ALIGNMENT``: how far the bulk data of an output is aligned in the
  file. A bulk write straddling a stripe boundary makes more than one storage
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
help is again a property of the file system.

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

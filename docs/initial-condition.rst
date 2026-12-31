..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Initial Conditions
==================

Currently we provide the following initial conditions:

Initial Conditions via Easi
~~~~~~~~~~~~~~~~~~~~~~~~~~~

You can input your initial conditions via an easi file. For that, set

.. code-block:: Fortran

  &IniCondition
  cICType = 'easi'
  filename = '$INIFILE'
  hastime = 1

Then, input the initial condition into the easi file ``$INIFILE``. For the variable names, use the same as used in the output.
For example, for elastic (and viscoelastic etc.), a (rather nonsensical) constant initial condition looks as follows:

.. code-block:: YAML

  !ConstantMap
  map:
    s_xx: 1
    s_yy: 4
    s_zz: 9
    s_xy: 16
    s_xz: 25
    s_yz: 36
    v1: 49
    v2: 64
    v3: 81

Of course, one may use Lua functions or ASAGI as input as well for several variables.
The parameter ``hastime`` indicates that the easi file has ``t`` as a time input variable besides the spatial coordinates (``x,y,z``).
This way, the easi initial condition can be used for comparing against after time has passed (e.g. for convergence tests), and it can serve an analytical boundary (see :doc:`boundary-conditions`).

The file can also be a program: ``filename = 'sderiv:$FILE'`` for an sderiv module, or
``filename = 'lua:$FILE'`` for a Lua model, which then give the quantities by name in the same way
(``cICType = 'script'`` is a synonym of ``'easi'``). For instance, a state linear in space and time,
which the scheme represents exactly:

.. code-block:: text

  in x, t
  out s_xx = 0.1 * x
  out v1 = 0.1 * t

The script also serves the analytical boundary condition, which evaluates it at the nodes of a
face and the times of a time step as the simulation runs. Its program, and that of an easi file, is
compiled once and then called for every face.

A script reads ``x``, ``y``, ``z``, ``t``, the simulation index ``sim`` and the parameters of the
material of the cell (see :ref:`script_material_parameters`); for the initial condition, but not at
the boundary, also the mesh ``group``. A name that is none of these is an error at startup, which
lists the names there are. An easi file reads the position, the time with ``hastime``, and with a
``!GroupFilter`` the ``group``, which the boundary does not have either. For instance, a plane P
wave along :math:`x` whose speed and amplitudes the material gives:

.. code-block:: text

  in x, t, rho, mu, lambda
  def a = 0.01
  def c = sqrt((lambda + 2.0 * mu) / rho)
  def phase = 6.283185307179586 * (x - c * t)
  out v1 = a * sin(phase)
  out s_xx = -rho * c * a * sin(phase)
  out s_yy = -lambda / c * a * sin(phase)
  out s_zz = -lambda / c * a * sin(phase)

Besides the quantities, a script may give the memory variables of a viscoelastic or viscoacoustic
material, one group per relaxation mechanism: ``theta1_xx``, ``theta1_yy``, ..., ``theta1_xz``,
``theta2_xx``, ... (``theta1``, ``theta2``, ... for a viscoacoustic one). What it does not give is
zero; an easi file has to give all quantities, but not the memory variables. With fused
simulations, it is evaluated once for each simulation, which it can tell by ``sim``. In a run of
several materials, a script gives the quantities of each, and each configuration takes those of its
material (see :ref:`several_configurations`).

.. _script_material_parameters:

Parameters of the material in scripts
-------------------------------------

The parameters of the material that scripts read -- here, at the boundaries
(:doc:`boundary-conditions`) and in the outputs -- are those of its material file, by the same
names, and for every material ``mu`` and ``lambda``:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Material
     - Parameters
   * - elastic
     - ``rho``, ``mu``, ``lambda``
   * - viscoelastic
     - ``rho``, ``mu``, ``lambda``, ``Qp``, ``Qs``
   * - acoustic
     - ``rho``, ``lambda``, and ``mu``, which is 0
   * - viscoacoustic
     - ``rho``, ``lambda``, ``Qp``, and ``mu``, which is 0
   * - anisotropic
     - ``rho``, ``c11``, ``c12``, ..., ``c16``, ``c22``, ..., ``c66``, and ``mu`` and ``lambda`` of
       the closest isotropic material
   * - poroelastic
     - ``rho``, ``mu``, ``lambda``, ``bulk_solid``, ``porosity``, ``permeability``,
       ``tortuosity``, ``bulk_fluid``, ``rho_fluid``, ``viscosity``

For a viscoelastic or viscoacoustic material, ``mu`` and ``lambda`` are the moduli of the material
file, not the unrelaxed ones that the solver computes from them.

Hard-Coded Initial Conditions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Since the old days, some initial conditions were hard coded into SeisSol.
To select these, it suffices to set

.. code-block:: Fortran

  &IniCondition
  cICType = '$NAME'

where ``$NAME`` is the name of one of the following inital conditions.

SeisSol evaluates each of them as an sderiv module that it writes at setup, with the constants of
its closed form as numbers -- the planar waves from the eigenvalues and eigenvectors of the
material, in real arithmetic -- and compiles like a script of its own. The projection, the analysis
and the analytical boundary therefore all run the same program; the boundary integrates it over a
time step in one call per face.

The planar waves, the superimposed planar waves and the travelling waves (also the acoustic one
with ITM) are set up from the material of one cell, per material of the run. They need that material
to be the same in every cell, up to rounding; SeisSol stops otherwise, since the waves would be
those of whichever cell a rank holds first. A wave in a varying material is given as a script.

Zero (``Zero``)
---------------

All quantities are set to zero.
This is the standard case to work with point sources or dynamic rupture.

Planar wave (``Planarwave``)
----------------------------

A planar wave for convergence tests.
The inital values are computed such that a planar wave in a unit cube is imposed.
Its wave vector :math:`k` is :math:`(\pi, \pi, \pi)`, unless ``kVec`` in the ``IniCondition`` section sets another one, as described for the travelling wave below.
Along every axis with :math:`k_i \neq 0`, the mesh has to span a whole number of wavelengths :math:`2\pi / |k_i|`.
For elastic, anisotropic and viscoelastic materials, we impose a P and an S wave travelling in opposite directions.
For poroelastic materials, we impose a slow P and an S wave travelling in one direction and a fast P wave travelling in opposite direction.
For acoustic and viscoacoustic materials, we impose a P wave.
This scenario needs periodic boundary conditions to make sense.
With fused simulations, the phase of simulation :math:`s` out of :math:`N` is shifted by :math:`2\pi s/N`.
After the simulation is finished the errors between the analytic solution and the numerical one are plotted in the :math:`L^1`-,  :math:`L^2`- and :math:`L^\infty`-norm.

SeisSol does not generate such meshes itself (the ``cubegenerator`` mesh format is currently disabled).
Generate a periodic mesh in the PUML format instead; :doc:`puml-mesh-format` describes how to give the periodic connectivity.

Superimposed planar wave (``SuperimposedPlanarwave``)
-----------------------------------------------------

Superimposed three planar waves travelling in different directions.
This is especially interesting in the case of directional dependent properties such as for anisotropic materials.

Travelling wave (``Travelling``)
--------------------------------

Impose one period of a sinusoidal planar wave as initial condition, see for example the video below.
There, we impose a P wave travelling to the left. The wave speed at the top and bottom is :math:`2 m/s` and :math:`2.83 m/s` in the middle.

.. figure:: figures/travelling.*
   :alt: Travelling wave GIF
   :width: 9.00000cm

   Travelling wave example, wave speed is higher in the middle than at the top and bottom.

The Travelling wave can be configured in the parameter file (in the ``IniCondition`` section):

* ``origin = 0 0 0`` describes a point on the (initially) planar wave.
* ``kVec = 6.283 0 0`` is the wave vector.
  The wavelength can be computed as :math:`\lambda = 2\pi / \|k\|`.
  In this case it travels in the direction of the x-axis, the wave length is :math:`1 m`.
* ``ampField = 2 0 0 0 0 0 0 1 0`` describes the amplitudes of the different wave modes.
  We can impose a ``P`` wave and two ``S`` waves with different polarizations travelling either in the same direction (``+``) or in the opposite direction (``-``) of :math:`k`.
  Note: there are three non propagating modes (``N``).
  The entries of :math:`k` are ``-P -S -S N N N +S +S +P``.
  In this example, we impose a P wave travelling in the opposite direction as :math:`k` with relative amplitude :math:`2` and an S wave travelling towards the same direction as :math:`k` with relative amplitude :math:`1`.

The travelling wave is not available for viscoelastic and viscoacoustic materials.

Acoustic travelling wave with ITM (``AcousticTravellingwithITM``)
-----------------------------------------------------------------

An acoustic plane wave travelling in x-direction, with the wave number ``k`` given in the ``IniCondition`` section.
With ``ITMEnable = 1``, it switches at the times of the instantaneous time mirror (ITM) configured by the ``ITM*`` parameters in the ``equations`` section,
keeping the pressure continuous and scaling the velocity by ``ITMVelocityScalingFactor``, independent of ``ITMReflectionType``;
this has not been validated against the ITM that SeisSol computes, which changes the material instead.
With ``ITMEnable = 0``, the ITM parameters are ignored and the wave is a plain travelling wave.
It needs a fluid: the elastic equations with :math:`\mu = 0`, or the acoustic equations; its density and speed are those of the material of the first cell of the run.
The acoustic equations do not support the mirror itself (SeisSol rejects ``ITMEnable = 1`` there), so use ``ITMEnable = 0`` with them.

Scholte (``Scholte``)
---------------------

A Scholte wave to test elastic-acoustic coupling: along the interface :math:`z = 0` between an
elastic material below and an acoustic one (``mu = 0``) above. A cell is acoustic if its ``mu`` is
zero. It needs a solid next to a fluid, i.e. the elastic equations with an acoustic
(:math:`\mu = 0`) region; other equations reject it.

Snell (``Snell``)
-----------------

Snells law to test elastic-acoustic coupling, at the same interface. It needs a solid next to a
fluid, i.e. the elastic equations with an acoustic (:math:`\mu = 0`) region; other equations reject
it.

Ocean (``Ocean_0``, ``Ocean_1``, ``Ocean_2``)
---------------------------------------------

An uncoupled ocean test case for acoustic equations, in the mode 0 (gravity), 1 or 2. It reads the
density of each cell, needs a fluid everywhere -- the elastic equations with :math:`\mu = 0`, or the
acoustic equations -- and the gravitational acceleration ``9.81e-3``.

Pressure injection (``PressureInjection``)
------------------------------------------

A Gaussian perturbation of the fluid pressure, :math:`p = m \exp(-w \|x - x_0\|^2)`, for poroelastic materials only.
It is configured by ``origin`` (:math:`x_0`), ``magnitude`` (:math:`m`) and ``width`` (:math:`w`) in the ``IniCondition`` section.

How to implement a new hard-coded initial condition?
----------------------------------------------------

Most initial conditions are best written as a script (see above). To add one to SeisSol itself,
write a function that returns its sderiv module as a string and hands it to
``seissol::physics::scenario::scriptedFields`` (``src/Physics/Scenario/ScriptedScenario.h``), as
the scenarios in ``src/Physics/Scenario/Scenarios.cpp`` do. The module gives the quantities of the
configuration the cells compute in by their names. Add it to the parameter file parser in
``src/Initializer/Parameters/InitializationParameters.cpp``, and register it in
``src/Physics/Scenario/Registry.cpp``, with the materials it is meaningful for; SeisSol rejects it
for all others.

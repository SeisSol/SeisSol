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

With several simulations (fused ones, or more with ``SimCount``), ``filename<i>`` gives the simulation ``i`` of the run, counted from zero, an initial condition of its own; a simulation without one takes the one of ``filename``. Each file is evaluated once, for all simulations that name it.

The parameter ``hastime`` indicates that the easi file has ``t`` as a time input variable besides the spatial coordinates (``x,y,z``).
This way, the easi boundary condition can be used for comparing against after time has passed (e.g. for convergence tests).
However, it requires easi 1.5.0 or higher to function correctly.

As a caveat, the Easi initial condition does not support the analytical boundary condition; SeisSol stops during the initialization if the mesh has analytical faces.

Hard-Coded Initial Conditions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Since the old days, some initial conditions were hard coded into SeisSol.
To select these, it suffices to set

.. code-block:: Fortran

  &IniCondition
  cICType = '$NAME'

where ``$NAME`` is the name of one of the following inital conditions.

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
After the simulation is finished the errors between the analytic solution and the numerical one are plotted in the :math:`L^1`-,  :math:`L^2`- and :math:`L^\infty`-norm.

The cube generator of SeisSol generates such a mesh (``meshgenerator = 'cubegenerator'``, see :ref:`cube-generator`); or generate a periodic mesh in the PUML format, as :doc:`puml-mesh-format` describes.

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
It needs a fluid: the elastic equations with :math:`\mu = 0`, or the acoustic equations.
The acoustic equations do not support the mirror itself (SeisSol rejects ``ITMEnable = 1`` there), so use ``ITMEnable = 0`` with them.

Scholte (``Scholte``)
---------------------

A Scholte wave to test elastic-acoustic coupling.
It needs a solid next to a fluid, i.e. the elastic equations with an acoustic (:math:`\mu = 0`) region; other equations reject it.
The solid lies below the plane :math:`z = 0` and the fluid above it. The wave is a solution for one pair of materials only:
:math:`\rho = \lambda = \mu = 1` in the solid, and :math:`\rho = \lambda = 1` in the fluid. Its frequency is 1 Hz.

Snell (``Snell``)
-----------------

Snells law to test elastic-acoustic coupling.
It needs a solid next to a fluid, i.e. the elastic equations with an acoustic (:math:`\mu = 0`) region; other equations reject it.
The fluid lies below the plane :math:`z = 0` and the solid above it. The waves are a solution for one pair of materials only:
:math:`\rho = \lambda = 1` in the fluid, and :math:`\rho = \lambda = 1, \mu = 4` in the solid. Their frequency is 1 Hz.

Ocean (``Ocean_0``, ``Ocean_1``, ``Ocean_2``)
---------------------------------------------

An uncoupled ocean test case for acoustic equations, in one of three modes; ``Ocean_0`` is the gravity mode.
It needs a fluid: the elastic equations with :math:`\mu = 0`, or the acoustic equations.
The units are km and s: the ocean is 10 km x 10 km wide and 1 km deep, with its surface in the plane :math:`z = 0`; its wave
speed has to be 1.5 km/s, and ``GravitationalAcceleration`` 9.81e-3 (km/s²).

Ocean on a sphere (``Ocean_sphere``)
------------------------------------

The free oscillation of a compressible ocean of constant depth on a sphere, under its surface with gravity (see :doc:`boundary-conditions`), above a rigid bottom.
It is a solution to hold the cells of a curved surface against (see :doc:`curvilinear-elements`); like the other oceans, it needs a fluid.
It is configured in the ``IniCondition`` section:

.. code-block:: Fortran

  &IniCondition
  cICType = 'Ocean_sphere'
  origin = 0 0 -6371e3  ! center of the sphere
  radius = 6371e3       ! radius of the surface
  width = 4e3           ! depth of the ocean
  magnitude = 1e4       ! largest pressure at the surface
  /

The gravitational acceleration :math:`g` is the one of the ``equations`` section, the density :math:`\rho` and the velocity of sound :math:`c` are those of the material.
The pressure is :math:`p = P(r) S \sin(\omega t)`, the velocity :math:`v = \cos(\omega t) \nabla (P S) / (\rho \omega)`, with

.. math::

  P'' + \frac{2}{r} P' + \left(\frac{\omega^2}{c^2} - \frac{20}{r^2}\right) P = 0 ,
  \qquad P' = 0 \text{ at the bottom}, \qquad \omega^2 P = g P' \text{ at the surface},

:math:`\omega` being the lowest frequency, the one of the gravity wave, and :math:`S \propto y (3 z^2 x - x^3) / r^4` a spherical harmonic of degree 4 about the axis :math:`y`, in coordinates from the center of the sphere.
Through the planes :math:`x = \pm z \tan 30^\circ` and the cones at :math:`\pm 30^\circ` from the plane :math:`y = 0`, nothing flows, so the ocean need not cover the sphere:
the mesh may be the sector between them, around the axis :math:`z`, with rigid walls (see :doc:`boundary-conditions`) there and at the bottom.

Pressure injection (``PressureInjection``)
------------------------------------------

A Gaussian perturbation of the fluid pressure, :math:`p = m \exp(-w \|x - x_0\|^2)`, for poroelastic materials only.
It is configured by ``origin`` (:math:`x_0`), ``magnitude`` (:math:`m`) and ``width`` (:math:`w`) in the ``IniCondition`` section.

How to implement a new hard-coded initial condition?
----------------------------------------------------

Alternatively, you can implement a new initial condition in the code itself.

For that, derive a class from

.. code-block:: c

  seissol::physics::InitialFieldOf<YourField>

and implement the method

.. code-block:: c

  template <typename RealT>
  void evaluateIn(double time,
                  const std::array<double, 3>* points,
                  std::size_t count,
                  const CellMaterialData& materialData,
                  yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const;

Here :code:`dofsQP(i,j)` is the value of the :math:`j^\text{th}` quantity at the :code:`points[i]`.
The quantities are those of the configuration the cells compute in; e.g. the velocity starts at the
``velocityOffset`` of its ``configLayout``.

Furthermore, you will also need to add the new initial condition to the parameter file parser
in ``src/Features/InitialConditions/Setup/ReadParameters.cpp``, and register it in
``src/Features/InitialConditions/Physics/Scenario/Registry.cpp``, with the materials it is meaningful for; SeisSol rejects it
for all others.

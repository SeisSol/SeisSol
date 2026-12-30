..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Dynamic rupture
===============

SeisSol is verified for a wide range of dynamic rupture problems
(Pelties et al. 2014): it is possible to use branched faults, dipping
fault geometries and laboratory-derived constitutive laws such as the
rate-and-state friction law.

Sign conventions
~~~~~~~~~~~~~~~~

The following definitions regarding fault and stress orientation are
conventions. The initial stresses need to be given in the global
coordinate system. The Matlab script
'/preprocessing/science/stressrotation3D' is available for correct
rotation of initial stress values on arbitrary orientated faults.

Definitions
^^^^^^^^^^^

-  Traction = (normal vector)\* (stress tensor)

   -  Shear traction in strike direction right (left) lateral: positive
      (negative)
   -  Shear traction along dip (anti-dip) direction: positive (negative)

-  Normal stress = negative in compression
-  Cohesion = negative (acts on normal stress, encapsulates
   the effect of pore pressurization)
-  Reference point = defines dip direction, starting point of the normal
   vector n pointing towards the fault, at +y

.. note::

  SCEC benchmark descriptions define normal stress as positive in
  compression, opposite to SeisSol 3D convention.

Fault geometry
^^^^^^^^^^^^^^

The right-handed coordinate system is required. Please, make sure to follow
this convention during model/mesh generation!

.. ~ TODO: what's the point of these arrows?
.. ~ z y free-surface North ↑ ↗ ↑ ↗ ↑ ↗ ↑ ↗ ↑ → → → x = ↑ → → → East -z depth

-  Arbitrary fault orientation possible, **except** a fault in the
   xy-plane, i.e. parallel to the free surface

-  Fault Output is in fault coordinate system

   -  n = ( nx, ny, nz ).T normal vector, from + y → - y
   -  s = ( ny, - nx, 0).T \* sqrt ( nx^2 + ny^2) along-strike vector
   -  d = (-sy*nz, sx*\ nz, sy\ *nx-ny*\ sx).T / \|\| d \|\| along-dip
      vector, pointing in -z direction (downwards)

.. _example-1:-initial-stresses-for-a-60-dipping-fault:

Example 1: Initial stresses for a 60° dipping fault
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Following the SCEC benchmark description of
`TPV10 <http://strike.scec.org/cvws/download/TPV10_11_Description_v7.pdf>`__
we need to transfer the following initial stresses given in fault
coordinates in global coordinates for SeisSol:

**INPUT** (from tpv10)

::

   normal stress = - 7378 Pa/m * (meter downdip-distance)
   shear stress = 0.55 * (normal stress) = + 4057.9 Pa/m * (meter downdip-distance)

Assuming the fault plane in xz-plane, dipping 60° in -y-direction we can
use the script '/preprocessing/science/stressrotation3D' to rotate the
stresses 30° clockwise at the x-axis (considering we look towards +x) to
get the full stress tensor in global coordinates:

**OUTPUT** (to be used in SeisSol's parameter file)

::

   s_yy = -  2019.26 Pa/m * (meter downdip-distance)
   s_zz = -  5358.74 Pa/m * (meter downdip-distance)
   s_yz = + 5223.72 Pa/m * (meter downdip-distance)
   s_xx = s_xy = s_xz = 0.0 Pa

.. _example-2:-initial-stresses-for-a-branched-fault:

Example 2: Initial stresses for a branched fault
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Normal and shear stresses in fault coordinate system for strike-slip
fault aligned with the x- or y-axis are already in the global
coordinates. But if we have additional branches the initial stresses
need to be rotated again. Following for example the SCEC benchmark
description for `TPV14 <http://strike.scec.org/cvws/download/TPV14_15_Description_v08.pdf>`__,
the stresses for the right-lateral strike-slip fault in xz-plane are:

::

   s_yy = - 120 MPa
   s_xy = + 70 MPa
   s_xy (nucleation patch) = + 81.6 MPa
   s_xx = s_zz = s_xz = s_yz = 0.0 Pa

For the 30° branch in -y direction we rotate the given stresses (in that case, they are the same as on the main fault) by 330° counterclockwise
(or 30° clockwise) around the z-axis using the script
'/preprocessing/science/stressrotation3D'.

**OUTPUT** (to be used in SeisSol's parameter file)

::

   s_xx = + 30.62 MPa
   s_yy = - 150.62 MPa
   s_xy =  - 16.96 MPa
   s_zz = s_xz = s_yz = 0.0 Pa

In case of a left-lateral strike slip fault (for example TPV15) the
stresses on the main fault are:

::

   s_yy = - 120 MPa
   s_xy =  - 70 MPa
   s_xy (nucleation patch) = - 81.6 MPa
   s_xx = s_zz = s_xz = s_yz = 0.0 Pa


.. _state-resampling:

Projecting the state variable increment
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A sudden decrease of slip rate to very small values, as for example occurring at a rupture front about to be arrested, may cause numerical issues and pollute the solution - in the worst case even leading to re-activation of rupture.
Such numerical issues are easy to diagnose in the fault output visualization: a checkerboard pattern with unphysical values for the slip rate and slip in the affected region will be visible.
This is a sign of mesh resolution (h-refinement) being locally not sufficient (see :ref:`cohesive-zone`).
SeisSol mitigates such artifacts by projecting the state variable (e.g. cumulative slip for linear slip weakening) increment on the 2D fault interface basis function after evaluation of the friction law.
This implementation lowers the required h-refinement across the fault in comparison to earlier implementations (cf. Pelties et al. , JGR 2012; GMD 2014)

Of the friction laws, linear slip-weakening (:code:`FL=16`) and strong velocity weakening (:code:`FL=103`) project the increment; the others add it at each point of the fault as it is.
:code:`StateResampling` in the :code:`DynamicRupture` namelist decides on the projection for these two:

* :code:`StateResampling = 'full'` (the default) projects the increment.
* :code:`StateResampling = 'none'` adds it as it is.

The projection smooths the increment over a whole face.
Where only some points of a face slip, as in a face that the edge of a barrier cuts, the points at rest get a share of the slip of the others, between a fifth (order 3) and a seventh (order 6) of it, and weaken without having slipped.
With the Rusanov flux next to the fault (:code:`numfluxnearfault = 'rusanov'`), a rupture that stops at such an edge may then go on creeping there, much more than with :code:`'none'`.
In a mesh whose faces follow the edge, no face is cut like that.
On the other hand, :code:`'none'` leaves the numerical issues above unmitigated: the slip gets less accurate where the stress or the strength jumps from one face to the next.


.. _strength-normal-stress:

The normal stress of the strength (strengthNormalStress)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The strength of the fault is proportional to the effective normal stress.
By default, SeisSol takes the one at each quadrature point of a face.
In an unstructured mesh, an error of the discretization gets back into the slip that way.
The cells on the two sides of a face are no mirror images of each other there, and their polynomials represent the near field of a slip that varies along the fault differently.
The slip then changes the normal stress on the face even where it does not in the continuum, as on a planar fault in a homogeneous medium.
This change varies within the faces and from one to the next.

Above a critical friction coefficient, a pattern on the scale of the faces grows out of this loop with the slip.
It shows up as spikes or as a checkerboard in the final slip, and it lowers the mean strength, so that a crack-like rupture keeps sliding.
The critical friction coefficient depends on the shape of the cells at the fault and hardly on their size: a finer mesh does not cure the pattern.
A mesh whose cells mirror each other at the fault has none.

The parameter :code:`strengthNormalStress` in the :code:`DynamicRupture` namelist chooses which normal stress of the waves the strength is computed from:

* :code:`'point'` (the default): the one at the quadrature point.
* :code:`'average'`: its average over the face.
* :code:`'linear'`: the linear function over the face that fits it best, by least squares.

The pore pressure of the waves in a :ref:`poroelastic medium<faults-in-porous-media>` is a part of it.
Everything else stays at the point: the initial stress, the nucleation, the pressure of :ref:`thermal pressurization<thermal-pressurization>`, the state of the friction law, the traction that the cells on both sides get, and the normal stress in the fault output.
The choice applies to every friction law with a strength, that is, to all but the imposed slip rates, with which SeisSol refuses it.
Anisotropic materials always take the normal stress at the point, since theirs follows the slip rate.

:code:`strengthNormalStressWeightExponent` (0, 1 or 2; 0 by default) gives the points a further weight in the fit, which is one at the centre of the face, zero on its edges, and the narrower the larger the exponent is.

A linear fit can lie outside the range of the values at the points: its own range can be up to 2.3 times as wide with the exponent 0, and up to 3.0 and 3.6 times with the exponents 1 and 2.
Where the waves change the normal stress strongly within a face, it can thus take the strength of a point away while the normal stress is compressive at all points.
The strength is zero then, as in tension.

Which one to take depends on the mesh, and on whether the normal stress really changes:

* If the cells mirror each other at the fault, keep :code:`'point'`.
  There is no pattern then, and no other choice keeps the order of the scheme.
* On other meshes, take :code:`'linear'` for crack-like ruptures, as with linear slip weakening, or if the pattern shows up.
  It holds the pattern back and still follows a normal stress that changes within a face.
  The exponent 2 holds the pattern back better, which matters for high friction coefficients; the exponent 0 follows the normal stress better.
* :code:`'average'` holds the pattern back the most, but it errs the most where the normal stress really changes.
  The front of a rupture between two materials arrives late with it, by a part of the time that it takes to cross a face.

The errors at order 4:

.. list-table::
   :header-rows: 1

   * -
     - :code:`'point'`
     - :code:`'average'`
     - :code:`'linear'`
     - :code:`'linear'`, exponent 2
   * - Final slip in TPV5 (dynamic friction coefficient 0.525)
     - 12 %
     - 0.1 %
     - 0.5 %
     - 0.4 %
   * - The same with twice the friction and half the normal stress
     - 52 %
     - 0.2 %
     - 2.8 %
     - 0.9 %
   * - Rupture front between two materials (TPV6)
     - 4 ms
     - 25 ms
     - 6 ms
     - 4 ms
   * - Slip rate in a smooth wave that changes the normal stress
     - 0.006 %
     - 9 %
     - 0.3 %
     - 2 %
   * - The order at which this error falls with the size of the faces
     - 4
     - 2
     - 3
     - 2

TPV5 ran on an unstructured mesh with faces of 600 m, and TPV6 on one of 300 m whose cells mirror each other at the fault.
The smooth wave has eight faces to a wavelength.
The slip is compared with a run with a tenth of the friction and ten times the normal stress, in which the pattern hardly counts, the front with order 6, and the wave with its exact solution.

The shape of the cells at the fault helps every choice.
The pattern starts most easily at an edge between two faces of the fault where only two cells meet on one side, each of them with a face on the fault.
With at least three cells on each side of every such edge, it needs far higher friction coefficients.


.. _prakash-clifton:

The delay of the strength (prakashClifton)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By default, the strength of the fault follows the normal stress at once.
In experiments whose normal stress changes abruptly (Prakash and Clifton, 1993; Prakash, 1998), the shear traction of a sliding interface does not jump along; it goes over to its new value while the interface slips.
Between two different materials, this also decides whether the problem is well posed: the slip changes the normal stress there, and with a strength that follows at once, disturbances can grow the faster the shorter they are, so that every finer mesh gives another rupture (Cochard and Rice, 2000).

:code:`prakashClifton = 1` in the :code:`DynamicRupture` namelist lets the strength follow with a delay, in the simplified form of Cochard and Rice (2000).
A regularized quantity :math:`\tilde{q}` relaxes towards the value :math:`q` that the friction law has without it,

.. math::

  \frac{\partial \tilde{q}}{\partial t} = -\frac{|V| + v^*}{L} \left( \tilde{q} - q \right),

while the fault slips by about :math:`L`, or at rest within the time :math:`L / v^*`.
The length :math:`L` and the slip rate :math:`v^*` are parameters of the same namelist:

.. code-block:: Fortran

  &DynamicRupture
  prakashClifton = 1                   ! The strength follows with a delay 0: inactive; 1: active
  pc_prakashLength = 0.1               ! L [m]; needed if it is active
  pc_vstar = 0.1                       ! v* [m/s]; needed if it is active

What gets regularized depends on the friction law:

* With linear slip weakening (:code:`FL=16`) and the proxy of thermal pressurization (:code:`FL=1058`), it is the whole strength, so that the weakening with the slip reaches it with the same delay.
  It starts from the static strength under the initial stress.
  :code:`FL=6` is a short form of :code:`FL=16` with :code:`prakashClifton = 1`.
* With the rate-and-state laws (:code:`FL=3`, :code:`4`, :code:`7` and :code:`103`), it is the effective normal stress.
  The friction coefficient acts on the regularized normal stress, and itself takes the slip rate and the state variable at once.
  The regularized normal stress starts from the effective normal stress under the initial stress.

The regularization follows every change of the effective normal stress: the one that the waves bring, also as an :ref:`average or a fit over the face<strength-normal-stress>`, a nucleation, the pore pressure of :ref:`thermal pressurization<thermal-pressurization>` or of a :ref:`poroelastic medium<faults-in-porous-media>`, and the part that the slip changes in an anisotropic medium.
The time :math:`L / v^*` therefore has to be short compared with all that is to load the fault while it is at rest.
Where a nucleation takes a part of the compression away, for example, the fault breaks only after its strength has followed.
With :math:`v^* = 0`, the strength of a fault at rest stays as it is.
With :math:`L = 0`, it follows at once, as without the regularization.

In single precision, the rounding swallows the last steps of the relaxation: the regularized quantity stays off by up to :math:`6 \cdot 10^{-8} \, L / ((|V| + v^*) \, \delta t)` of its value, where :math:`\delta t` is the time between two time points of the friction law.
For a fault at rest with :math:`L / v^* = 1\,\mathrm{s}` and :math:`\delta t = 10^{-4}\,\mathrm{s}`, that is 0.06 per cent.

With :code:`prakashClifton = 1`, linear slip weakening does not :ref:`resample<state-resampling>` the slip rate, and it needs :code:`frictionTimeRule = 'box'` (see :ref:`friction-time-rule`).
The imposed slip rates have no strength; SeisSol refuses the regularization with them.


.. _friction-time-rule:

The slip within a time step (linear slip weakening)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In every time step, SeisSol solves the friction law at a few time points, as many as the order of the scheme.
Between them, the slip rates found there add up to the slip, on which the strength depends.
:code:`frictionTimeRule` in the :code:`DynamicRupture` namelist decides how:

* With :code:`frictionTimeRule = 'box'` (the default), the slip rate of a time point holds over the time since the time point before, and the strength at a time point is the one that the slip up to the time point before leaves.
  The strength lags behind the slip, so that the rupture runs a little late.
  This error falls with the first order in the length of the time step, whatever the order of the scheme is.
* With :code:`frictionTimeRule = 'collocation'`, the slip rate of a time step is the polynomial in time through its values at the time points, and the strength at a time point takes the slip there.
  Where the solution is smooth and resolved by the mesh, the error then falls with the order of the scheme.
  As the slip at a time point depends on the slip rates at all of them, the friction solve runs over the time points :code:`frictionTimeSweeps` times (2 by default, at least 1), first with the slip rate at the end of the time step before.
  Each of these sweeps raises the order in time by one; two of them leave far less than the other errors of the scheme.

In TPV5 with edges of 600 m, the rupture front comes later with :code:`'box'` than with :code:`'collocation'`, on average by 18 ms in order 3, 9 ms in order 4 and 4 ms in order 6.
In orders 3 and 4, that is a tenth and a fifth of the whole delay on this mesh; most of the rest is the resolution in space.
The friction solve takes about 1.1 to 1.8 times as long with two sweeps; whole runs of TPV5 took at most 2 % longer.

The strength has to depend on the slip alone for that: :code:`'collocation'` works with linear slip weakening (:code:`FL=16`) and with the proxy of thermal pressurization (:code:`FL=1058`), but neither with :ref:`thermal pressurization<thermal-pressurization>` itself nor with a :ref:`delayed strength<prakash-clifton>`.
All other friction laws have the rule :code:`'box'` only.


Visualization: SlipRateOutputType (default =1)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By default, the fault output will be showing regions affected by numerical problems. However, the user may choose to smooth out such artifacts for visualization purposes. Switching ``SlipRateOutputType`` in the ``DynamicRupture`` namelist from the default value to 0, will evaluate the slip-rate from the difference between the velocity on both sides of the fault, rather than taking the slip-rate of the friction law.
The latter is the one that a rate-and-state law has found in its last sub time step at the quadrature point next to the receiver, and with linear slip weakening the one that follows from the fault tractions and the failure criterion.
Note that this fix only applies to the output, but does not suppress numerical problems in the simulation.
Also note that that ``SlipRateOutputType=0`` is slightly less accurate than the default ``SlipRateOutputType=1`` without numerical problems.

Friction laws
~~~~~~~~~~~~~

Linear slip-weakening friction (:code:`FL=6`, :code:`FL=16`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The linear slip-weakening friction is widely used for dynamic rupture simulations.

The fault strength is determined by

.. math::

  \tau = -C - \min\left(0, \sigma_n\right) \left( \mu_s - \frac{\mu_s - \mu_d}{d_c} \min\left(S, d_c\right)\right),

where :math:`S(t) = \int_0^t |V(s)| ds` is the accumulated fault slip, and the other variables are parameters of the friction, detailed below.
With :ref:`thermal pressurization<thermal-pressurization>`, :math:`\sigma_n` is the effective normal stress, which the pore pressure on the fault lowers as the fault slips; so it is in a :ref:`poroelastic medium<faults-in-porous-media>`.
What the waves change of :math:`\sigma_n` can be taken from the face as a whole, see :ref:`strengthNormalStress<strength-normal-stress>`, and the strength can follow it with a delay, see :ref:`prakashClifton<prakash-clifton>`.

Friction parameters:

+------------------+----------------------------------------+-------------------------------+
| symbol           | quantity                               | SeisSol name                  |
+==================+========================================+===============================+
| :math:`\mu_s(x)` | static friction coefficient            | :code:`mu_s`                  |
+------------------+----------------------------------------+-------------------------------+
| :math:`\mu_d(x)` | dynamic friction coefficient           | :code:`mu_d`                  |
+------------------+----------------------------------------+-------------------------------+
| :math:`d_c(x)`   | slip-weakening critical distance       | :code:`d_c`                   |
+------------------+----------------------------------------+-------------------------------+
| :math:`C(x)`     | cohesion                               | :code:`cohesion`              |
+------------------+----------------------------------------+-------------------------------+
| :math:`T(x)`     | forced rupture time                    | :code:`forced_rupture_time`   |
+------------------+----------------------------------------+-------------------------------+
| :math:`t_0`      | characteristic nucleation time         | :code:`t_0`                   |
+------------------+----------------------------------------+-------------------------------+
| :math:`v_0`      | threshold velocity                     | :code:`lsw_healingThreshold`  |
+------------------+----------------------------------------+-------------------------------+

Friction law :code:`16` implements linear slip-weakening with a forced rupture time.
If you are only interested in linear slip weakening friction without forced rupture time, do not supply the parameter :code:`forced_rupture_time` in the fault `yaml` file.

Friction law :code:`6` is friction law :code:`16` with the :ref:`regularization after Prakash and Clifton<prakash-clifton>` for bimaterial faults: the strength that resists the slip relaxes towards :math:`\tau` above.

For friction law :code:`16`, we resample the slip rate in every step to suppress spurious oscillations (unless :code:`StateResampling = 'none'`, see :ref:`state-resampling`).
In the case of Prakash-Clifton regularization, we do not resample the slip rate.
If the slip rate :math:`V` drops below the threshold velocity :math:`v_0`, we reset the friction parameter :math:`\mu = \mu_s`.
Also, we reset the state variable :math:`S = 0`.
The threshold :math:`v_0` is set to :math:`-1.0` by default, such that healing is disabled.


Examples of input files for the friction laws :code:`6` and :code:`16` are availbable in the :ref:`cookbook<cookbook overview>`.

Linear slip weakening can be seen as a special case of rate-and-state friction with

.. math::
  \begin{aligned}
    f(V, \psi) &= C - \left( \mu_s - \frac{\mu_s - \mu_d}{d_c}\right) \min\left(\psi, d_c\right), \\
    g(V, \psi) &= V.
  \end{aligned}

Now the state variable stores the accumulated slip.

TP proxy slip-weakening friction (:code:`FL=1058`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The TP proxy slip-weakening friction has been proposed by Herrera et al. (2024), GJI, to approximate thermal pressurization in a computationally efficient way.
As it stands for the pressurization already, it does not go together with :ref:`thermal pressurization<thermal-pressurization>` itself, which the law :code:`16` takes.
The fault strength is determined by

.. math::

  \tau = -C - \min\left(0, \sigma_n\right) \left( \mu_d + \frac{{(\mu_s - \mu_d)}}{{\left(1 + \frac{S}{d_c}\right)^{\alpha}}} \right),


All variables are the same as defined in previous section for :code:`FL=16`.
The friction law also supports forced rupture time.
You can modify the default value 1/3 of :math:`\alpha`, by adjusting the :code:`TpProxyExponent` parameter in the main parameter file (namelist: :code:`DynamicRupture`).

Rate-and-state friction
^^^^^^^^^^^^^^^^^^^^^^^
Rate-and-state friction laws allow modeling the frictional shear strength variations as a function of slip rate and of the evolving properties of the contact population (Dieterich, 1979, 1981; Ruina, 1983).
In SeisSol, we currently support 4 types of rate-and-state friction laws, which differ by the set of ordinary differential equations describing the evolution of the state variable.
The type of rate-and-state friction law is set by the FL variable in the DynamicRupture namelist (parameters.par):
Friction law :code:`3` implements the aging law, friction law :code:`4` implements the slip law, friction law :code:`7` implements severe velocity weakening, and friction law :code:`103` implements a slip law with strong rate-weakening.
More details about these friction laws can be found in the `SCEC benchmarks descriptions <https://strike.scec.org/cvws/benchmark_descriptions.html>`_ (TPV101 to 105) or in Pelties et al. (2013, `GMD <https://gmd.copernicus.org/articles/7/847/2014/>`_).

Some parameters are considered homogeneous across the fault and defined in the main parameter file.
Others can spatially vary (:code:`rs_a`, :code:`rs_sl0` for FL=3, 4, 7 and 103 and :code:`rs_srW` for FL=103) and are defined in the fault yaml file.
Examples of input files for the `aging law <https://github.com/SeisSol/Examples/tree/master/tpv101>`_
and for the `rate and state friction with strong velocity weakening <https://github.com/SeisSol/Examples/tree/master/tpv104>`_
are available at the given links.

All rate-and-state friction laws are described by the following system of differential algebraic equations, which depend on the state variable :math:`\psi` and the slip velocity :math:`V`.

.. math::

  \begin{aligned}
    \tau &= \sigma_n f(V,\psi) \\
    \frac{\partial\psi}{\partial t} &= g(V,\psi)
  \end{aligned}

SeisSol chooses the initial state variable :math:`\psi_0` such that the fault slips at the initial slip rate :math:`V_{ini} = \sqrt{V_{ini1}^2 + V_{ini2}^2}` under the initial traction, that is, under the initial stress together with every nucleation stress that is in effect at :math:`t = 0`:

.. math::

  |\tau_0| = |\sigma_{n,0}| \, f(V_{ini}, \psi_0).

Here, :math:`\sigma_{n,0}` is the normal stress the friction law acts on: with thermal pressurization, the effective normal stress :math:`\sigma_n - P_f`, with the initial pore pressure :math:`P_f =` :code:`tp_iniPressure` (see :ref:`thermal pressurization<thermal-pressurization>`).
While the fault slips, the :ref:`regularization after Prakash and Clifton<prakash-clifton>` lets the friction law act on a normal stress that follows the one on the fault with a delay.

In every sub time step, SeisSol solves for the slip rate and the state variable in two nested iterations:
the inner one finds the slip rate for a given state variable with Newton's method (at most :code:`rsMaxSlipRateUpdates` steps, 60 by default, up to the relative tolerance :code:`rsSlipRateTolerance`),
and the outer one updates the state variable with it (at most :code:`rsStateUpdates` times, 10 by default, up to the relative tolerance :code:`rsStateTolerance`).
Where an iteration stops at its limit without having converged, the run goes on with what it has found so far.
SeisSol counts such solves for every point of the faults, also across restarts, and says in the log how many there are and on which face most of them lie:
for the first time when there are any, then each time their number has at least doubled, and at the end of the run.
If there are none, the log says at the end that ``the friction solve has converged at all points of the faults in all time steps``.
A few unconverged solves while a rupture front passes hardly matter; many of them call for higher limits, or for a closer look at the parameters and the resolution around the place that the log names.

Aging law (:code:`FL=3`)
-------------------------
Reference benchmarks: TVP101 and TPV102

Friction parameters:

+------------------+----------------------------------------+-------------------------------+
| symbol           | quantity                               | SeisSol name                  |
+==================+========================================+===============================+
| :math:`a(x)`     | frictional evolution coefficient       | :code:`rs_a`                  |
+------------------+----------------------------------------+-------------------------------+
| :math:`b(x)`     | frictional state coefficient           | :code:`rs_b`                  |
+------------------+----------------------------------------+-------------------------------+
| :math:`L(x)`     | characteristic slip scale              | :code:`rs_sl0`                |
+------------------+----------------------------------------+-------------------------------+
| :math:`V_0`      | reference slip velocity                | :code:`rs_sr0`                |
+------------------+----------------------------------------+-------------------------------+
| :math:`f_0(x)`   | reference friction coefficient         | :code:`rs_f0`                 |
+------------------+----------------------------------------+-------------------------------+
| :math:`V_{ini1}` | initial along-strike slip velocity     | :code:`rs_inisliprate1`       |
+------------------+----------------------------------------+-------------------------------+
| :math:`V_{ini2}` | initial along-dip slip veloctiy        | :code:`rs_inisliprate2`       |
+------------------+----------------------------------------+-------------------------------+

Here, :math:`b(x)` and :math:`f_0(x)` can either be varied or given in the parameter file as constants.
Once they are given in the fault yaml file, they are assumed to be varied and their parameter file values are ignored.
For the parameter file and the fault yaml file, the names are the same.

.. math::
  \begin{aligned}
    f(V, \psi) &= a \sinh^{-1}\left[\frac{V}{2V_0} \exp\left( \frac{f_0 + b \ln(V_0 \psi / L)}{a}\right) \right] \\
    g(V, \psi) &= 1 - \frac{V \psi}{L}
  \end{aligned}

Slip law (:code:`FL=4`)
-----------------------
The slip law has the same parameters as the Aging Law.

.. math::
  \begin{aligned}
    f(V, \psi) &= a \sinh^{-1}\left[\frac{V}{2V_0} \exp\left( \frac{f_0 + b \ln(V_0 \psi / L)}{a}\right) \right] \\
    g(V, \psi) &= -V\frac{\psi}{L}\ln \left(V \frac{\psi}{L} \right)
  \end{aligned}

Severe velocity weakening (:code:`FL=7`)
----------------------------------------
No reference benchmark.

The Severe Velocity Weakening Law has the same parameters as the Aging Law does.

.. math::
  \begin{aligned}
    f(V, \psi) &= f_0 + a \frac{V}{V + V_0} - b \frac{\psi}{\psi + L} \\
    g(V, \psi) &= V - \frac{V_0}{L} \psi
  \end{aligned}

The state variable has the dimension of a slip.
In steady state, :math:`\psi = V L / V_0`, and the friction falls from :math:`f_0` at rest to :math:`f_0 + a - b` at slip rates far above :math:`V_0`.
This is the friction law of Ampuero and Ben-Zion (2008), with their static friction :math:`\mu_s`, their coefficients :math:`\alpha` and :math:`\beta` and their velocity scale :math:`V_c` as :math:`f_0`, :math:`a`, :math:`b` and :math:`V_0`, and with their state variable, a velocity, multiplied by their time scale :math:`\tau_c = L / V_0`.

With a non-negative state variable, the law holds a friction between :math:`f_0 + a V_{ini} / (V_{ini} + V_0) - b` and :math:`f_0 + a V_{ini} / (V_{ini} + V_0)` at the initial slip rate.
Above that range, the initial state variable comes out negative, and SeisSol warns.
At or below it, no state lets the fault slip at the initial slip rate: the fault is locked there and starts healed, in the steady state of the initial slip rate, :math:`\psi_0 = V_{ini} L / V_0`.

Strong velocity weakening (:code:`FL=103`)
------------------------------------------
Reference TPV103 and TPV104

In addition to the Aging and the Slip Law, strong velocity weakening requires two more parameters:

+------------------+----------------------------------------+-------------------------------+
| symbol           | quantity                               | seisSol name                  |
+==================+========================================+===============================+
| :math:`V_w(x)`   | weakening slip velocity                | :code:`rs_srW`                |
+------------------+----------------------------------------+-------------------------------+
| :math:`\mu_w(x)` | weakening friction coefficient         | :code:`rs_muW`                |
+------------------+----------------------------------------+-------------------------------+

Here, :math:`\mu_w(x)` behaves similarly to :math:`b(x)` and :math:`f_0(x)`; i.e. it can be specified in either
the parameter file as a global constant or in the fault yaml file to vary; the same rules as above apply here as well.

.. math::
  \begin{aligned}
    f(V, \psi) &= a \sinh^{-1}\left[\frac{V}{2V_0} \exp\left(\frac{\psi}{a}\right) \right] \\
    g(V, \psi) &= - \frac{V}{L} \left(\psi - a \ln\left[ \frac{2V_0}{V} \sinh\left( \frac{\mu_{ss}(V)}{a} \right) \right] \right)
  \end{aligned}

with

.. math::
  \begin{aligned}
    \mu_{ss}(V) &= \mu_w + \frac{\mu_{lv}(V) - \mu_w}{\left( 1 + \left[ \frac{V}{V_w}\right]^{8p}\right)^{1/8}}, \\
    \mu_{lv}(V) &= \max\left(0, f_0 - (b-a) \ln\left( \frac{V}{V_0} \right)\right).
  \end{aligned}

:math:`\mu_{ss}` is the friction coefficient of a fault that slips steadily: the one of the slip law, :math:`\mu_{lv}`, far below the slip rate :math:`V_w`, and :math:`\mu_w` far above it, as if the contacts on the fault lost their strength in flashes of heat (Rice, 2006).
There, :math:`\mu_{ss}` approaches :math:`\mu_w` as :math:`(V_w / V)^p`, where :math:`p` is 1 unless the namelist gives another one (see :ref:`below<weakening-exponent>`).

.. _weakening-temperature:

A contact weakens when it reaches a temperature :math:`T_w`, for which the less heat is missing, the warmer the shear zone around it already is.
So :math:`V_w` should fall while the fault slips and heats up.
With :ref:`thermal pressurization<thermal-pressurization>`, SeisSol computes the temperature :math:`T` of the shear zone, and takes that into account if the :code:`DynamicRupture` namelist gives :math:`T_w`:

.. code-block:: Fortran

  &DynamicRupture
  thermalPress = 1
  rs_weakeningTemp = 1173.15           ! T_w [K]

:math:`V_w` is then the one of Noda et al. (2009, `Journal of Geophysical Research <https://doi.org/10.1029/2008JB006143>`__, eq. 4),

.. math::

  V_w(T) = V_w(T_0) \left( \frac{T_w - T}{T_w - T_0} \right)^2 \quad \text{for } T < T_w,

and zero from :math:`T_w` on, where the fault is as weak as :math:`\mu_w` at any slip rate.
:code:`rs_srW` is :math:`V_w(T_0)`, the one at the initial temperature :math:`T_0`, :code:`tp_iniTemp`.
Noda et al. (2009) take :math:`T_w` = 900 °C, and find a :math:`V_w` of 0.17 m/s at 210 °C.
Without :code:`rs_weakeningTemp`, :math:`V_w` stays as it is.

Two things to keep in mind:

* The model describes single contacts that are much hotter than the rock around them. Where the whole shear zone comes close to :math:`T_w`, it leaves its range, and the rock melts or decomposes.
* The formula keeps all properties of the rock but its temperature. In the laboratory, :math:`V_w` of quartzite, granite and gabbro did not fall, but grew by about 30 % when the fault had been heated from 25 °C to 240 °C or more before it slipped, which Passelègue et al. (2014, `Geophysical Research Letters <https://doi.org/10.1002/2013GL058374>`__) put down to contacts that soften with the temperature, among others.

.. _weakening-exponent:

Rock and ice may also melt on the fault.
The melt then keeps the contacts at the melting point, and the friction only makes up for the heat that flows from there into the colder rock.
As a contact lasts the shorter, the faster the fault slips, the friction falls as :math:`V^{-1/2}`, more slowly than the :math:`V^{-1}` of the flashes of heat.
For such a fault, set the exponent :math:`p` to 1/2:

.. code-block:: Fortran

  &DynamicRupture
  rs_weakeningExponent = 0.5           ! p: 1 (default) or 0.5

* Ice behaves like that: in experiments at 0.2 to 10 m/s and 1 to 15 °C below the melting point, its friction coefficient was proportional to :math:`(T_w - T) V^{-1/2}` (Evans et al., 1976, `Proceedings of the Royal Society A <https://doi.org/10.1098/rspa.1976.0013>`__). SeisSol gives the same for :math:`V \gg V_w` and a small :math:`\mu_w` with :code:`rs_weakeningTemp = 273.15`.
* For rocks, Spagnuolo et al. (2016, `Geophysical Research Letters <https://doi.org/10.1002/2016GL067881>`__) fitted exponents of 0.42 to 0.86 for those with much quartz, of 0.44 to 0.64 for gabbro and of 0.78 to 1.07 for calcite, with a formula that goes over to the weakening more smoothly than the one above. Where melt lubricates the fault, they expect 0.5.

:math:`V_w` follows from a friction coefficient :math:`\mu` that has been measured at a slip rate :math:`V` far above it: :math:`V_w = V \left[ (\mu - \mu_w) / (\mu_{lv}(V) - \mu_w) \right]^{1/p}`.
The strength of a layer of melt grows less than in proportion to the normal stress (Nielsen et al., 2008, `Journal of Geophysical Research <https://doi.org/10.1029/2007JB005122>`__).
SeisSol takes that into account only as far as :code:`rs_srW` falls with the depth.

Note that from the merge of pull request `#306 <https://github.com/SeisSol/SeisSol/pull/306>`__ of March 17th, 2021 to the merge of pull request `#752 <https://github.com/SeisSol/SeisSol/pull/752>`__ of December 22nd, 2022, the state variable was enforced positive in this friction law.
This enforcement aimed at avoiding the state variable getting negative because of Gibbs effects when projecting the state increment onto the modal basis functions (resampling matrix).
Since then, we realized that the state variable can get negative due to other factors, and, therefore, reverted this change.

.. _thermal-pressurization:

Thermal Pressurization
~~~~~~~~~~~~~~~~~~~~~~

Seissol can account for thermal pressurization (TP) of pore fluids.
As deformation occurs within the fault gauge, frictional heating increases the temperature of the rock matrix and pore fluids.
The pore fluids then pressurize, which weakens the fault.
The evolution of the pore fluid pressure and temperature is governed by the diffusion of heat and fluid.
TP can be activated using ``thermalPress`` in the ``DynamicRupture`` namelist.
TP can be enabled with all rate-and-state friction laws (FL=3, 4, 7 and 103) and with linear slip weakening (FL=16 and 6); with any other friction law, SeisSol stops with an error.
The TP parameters for which no spatial dependence has been implemented are defined directly in the ``DynamicRupture`` namelist:

.. code-block:: Fortran

  &DynamicRupture
  thermalPress = 1                     ! Thermal pressurization 0: inactive; 1: active
  tp_iniTemp = 483.15                  ! Initial temperature [K]
  tp_iniPressure = -80.0e6             ! Initial pore pressure; have to be added to normal stress in your initial stress yaml file [Pa]
  tp_thermalDiffusivity = 1.0e-6       ! Thermal diffusivity [m^2/s]
  tp_heatCapacity = 2.7e6              ! Specific heat [Pa/K]
  tp_undrainedTPResponse = 0.1e6       ! Pore pressure change per unit temperature [Pa/K]

Two additional thermal pressurization parameters are space-dependent and therefore have to be specified in the dynamic rupture yaml file:

.. code-block:: YAML

  !ConstantMap
  map:
    tp_hydraulicDiffusivity: 1e-4   # Hydraulic diffusivity [m^2/s]
    tp_halfWidthShearZone: 0.01     # Half width of shearing zone [m]

SeisSol keeps the pore pressure in the sign convention of the stresses, where compression is negative: for a pore fluid pressure :math:`p`, :code:`tp_iniPressure` and the pore pressure on the fault, :math:`P_f`, are :math:`-p`.
A pore pressure of 80 MPa is thus :code:`tp_iniPressure = -80.0e6`, and :math:`P_f` decreases as the shear heating pressurizes the fluid.
The friction acts on the effective normal stress :math:`\sigma_n - P_f`, where :math:`\sigma_n` is the total normal stress.
The normal stress of the initial stress yaml file is the total one, which is why the initial pore pressure has to be added to it there.

What heats the shear zone is the strength of the fault times the slip rate.
The strength of linear slip weakening contains the cohesion, which heats as the friction does, but which the pore pressure does not lower.
The traction of the :ref:`nonlinear radiation damping<nonlinear-radiation-damping>` does not heat: it stands for what yields off the fault.
With the :ref:`regularization after Prakash and Clifton<prakash-clifton>`, a change of the pore pressure reaches the strength like one of the normal stress, that is, over the time :math:`L / (|V| + v^*)`.

The temperature can also :ref:`lower the slip rate<weakening-temperature>` above which strong velocity weakening (:code:`FL=103`) sets in.

TP generates 2 additional on-fault outputs: Pore pressure and temperature (see fault output).

.. _dilatancy:

Dilatancy of the shear zone (dilatancy)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

While a fault slips, its shear zone dilates: pores open between the grains, and the more of them, the faster the slip.
If the fluid of the rock does not fill them in time, the pressure in the shear zone falls, and the fault gets stronger.
That can slow a rupture down, or stop it (Segall and Rice, 1995, `Journal of Geophysical Research <https://doi.org/10.1029/95JB02403>`__; Segall et al., 2010, `Journal of Geophysical Research <https://doi.org/10.1029/2010JB007449>`__).

:code:`dilatancy = 1` in the :code:`DynamicRupture` namelist adds this to a rate-and-state friction law (:code:`FL=3`, :code:`4`, :code:`7` and :code:`103`); with any other friction law, SeisSol stops with an error.
The porosity :math:`\phi` of the shear zone follows Segall and Rice (1995): it approaches a steady state that grows with the slip rate :math:`V`, over the slip :math:`L_\phi`,

.. math::

  \frac{\partial \phi}{\partial t} = -\frac{|V|}{L_\phi} \left( \phi - \phi_{ss} \right), \qquad
  \phi_{ss} = \phi_0 + \epsilon \ln \frac{|V|}{V_0}.

As long as no fluid flows, the pressure :math:`p` of the pore fluid falls by the change of the porosity over the storage :math:`\beta` of the shear zone, that is, over what its porosity takes up per unit of pressure.
How the fluid flows depends on :ref:`thermal pressurization<thermal-pressurization>`:

* Without it, the fluid comes in from the rock the faster, the farther the pressure has fallen below its initial value :math:`p_0` ("membrane diffusion", Segall et al., 2010):

  .. math::

    \frac{\partial p}{\partial t} = -\frac{p - p_0}{t_f} - \frac{1}{\beta} \frac{\partial \phi}{\partial t}.

* With it, the fluid diffuses across the shear zone, which the slip heats, with the hydraulic diffusivity :math:`\alpha_{hy}`.
  The pores open where the heat is released, with the same profile over the distance :math:`y` from the fault, and :math:`\phi` is the porosity in the middle:

  .. math::

    \frac{\partial p}{\partial t} = \alpha_{hy} \frac{\partial^2 p}{\partial y^2} + \Lambda \frac{\partial T}{\partial t}
    - \frac{1}{\beta} \frac{\partial \phi}{\partial t} \exp \left( -\frac{y^2}{2 w^2} \right).

:math:`\beta` and :math:`V_0` hold for the whole fault, and are given in the namelist:

.. code-block:: Fortran

  &DynamicRupture
  dilatancy = 1                        ! Dilatancy of the shear zone 0: inactive; 1: active
  dil_storage = 1.0e-10                ! beta [1/Pa]; needed if it is active
  dil_referenceSlipRate = 1.0e-9       ! V_0 [m/s]; needed if it is active

The other parameters may vary along the fault, and have to be specified in the dynamic rupture yaml file.
Where :math:`\epsilon` is zero, there is no dilatancy.

.. code-block:: YAML

  !ConstantMap
  map:
    dil_coefficient: 1.0e-4            # epsilon
    dil_slipScale: 0.01                # L_phi [m]
    dil_drainageTime: 100.0            # t_f [s]; only without thermal pressurization

The experiments of Marone et al. (1990) fit :math:`\epsilon = 1.7 \cdot 10^{-4}` (Segall and Rice, 1995), and Segall et al. (2010) take a storage of :math:`5 \cdot 10^{-11}` to :math:`10^{-10}` 1/Pa.
Often, :math:`L_\phi` is the slip :code:`rs_sl0` of the friction.
The drainage time may be infinite (:code:`.inf`), for a shear zone that no fluid flows into; for one of the half width :math:`w` in a rock of the hydraulic diffusivity :math:`\alpha`, it is about :math:`w^2 / \alpha`.

SeisSol starts with :math:`\phi = \phi_0`, as if the fault had crept at the slip rate :math:`V_0` for long; so :math:`V_0` is best the slip rate before the rupture.
Only the change of the porosity matters, not :math:`\phi_0`; the law holds as long as the change is small against it.
The friction takes the pressure that belongs to the slip rate of the same instant: the equation for the slip rate contains both.

The dilatancy lowers the pressure by :math:`\epsilon \ln(V / V_0) / \beta` at most, which is 21 MPa for the values above and a slip rate of 1 m/s.
SeisSol does not limit it.
Where that is more than the pore pressure there is, the fluid would boil in truth, which the model does not know: compare the change of the pressure with the initial pore pressure.

The pore pressure goes to the on-fault output, as with thermal pressurization, in the sign convention of the stresses: **P_f** rises where the pressure falls (see :ref:`fault output<fault-output-mask>`).
Without thermal pressurization, it starts from zero, and the initial normal stress is the effective one.
With the :ref:`regularization after Prakash and Clifton<prakash-clifton>`, the pressure reaches the strength with the delay of the normal stress.

.. _viscous-flow:

Viscous flow of the shear zone (viscousFlow)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A shear zone does not have to slide by friction.
At depth, the rock gets so hot that it creeps, and a ring fault may be filled with magma.
Then the shear traction depends on how fast the zone is sheared, and hardly on the normal stress.

:code:`viscousFlow = 1` in the :code:`DynamicRupture` namelist adds this to a rate-and-state friction law (:code:`FL=3`, :code:`4`, :code:`7` and :code:`103`); with any other friction law, SeisSol stops with an error.
The strength :math:`S` goes over from the friction :math:`S_f` to the traction :math:`S_v` that the flow needs at the same slip rate :math:`V`, as Shimamoto and Noda (2014, `Journal of Geophysical Research <https://doi.org/10.1002/2014JB011170>`__) propose for the steady state:

.. math::

  S = S_v \tanh \frac{S_f}{S_v}, \qquad
  S_v = S_r \left( \frac{V}{V_r} \right)^{1/n}.

So the weaker one of the two carries the fault, and in between, the strength is below both.
:math:`S_r` is the traction that the shear zone needs to flow at the reference slip rate :math:`V_r`, and :math:`n` is the exponent of the flow.

The reference slip rate holds for the whole fault, and is given in the namelist:

.. code-block:: Fortran

  &DynamicRupture
  viscousFlow = 1                      ! Viscous flow of the shear zone 0: inactive; 1: active
  flow_referenceSlipRate = 1.0         ! V_r [m/s]; needed if it is active

The other parameters may vary along the fault, and have to be specified in the dynamic rupture yaml file:

.. code-block:: YAML

  !ConstantMap
  map:
    flow_stress: 2.0e7                 # S_r [Pa]; .inf where the shear zone does not flow
    flow_exponent: 3.0                 # n; may be left out, 1 then

* **Rock that creeps:** it follows a power law for the shear rate :math:`\dot\gamma = A \tau^n \exp(-Q / (R T))`, with the activation energy :math:`Q`, the gas constant :math:`R` and the temperature :math:`T`.
  For a shear zone of the thickness :math:`w`, that is

  .. math::

    S_r = \left( \frac{V_r}{w A} \right)^{1/n} \exp \frac{Q}{n R T}.

  As the temperature grows with the depth, :math:`S_r` falls with it, and a rupture that comes from above runs out.
* **Magma:** a Newtonian fluid of the viscosity :math:`\eta_v` in a dike of the thickness :math:`w` has :math:`n = 1` and :math:`S_r = \eta_v V_r / w`.
  Its friction only has to be much stronger than the flow.
  Hence, give an initial normal stress for it that is well in compression: it must not be the one less the pressure of the magma.
* **A limit to the strength:** with an infinite exponent (:code:`.inf`), the strength never exceeds :math:`S_r`, whatever the normal stress.

Where :math:`S_r` is infinite, the fault behaves as without the flow.

A fault cannot start with a larger shear traction than the flow carries at the initial slip rate (:code:`RS_iniSlipRate1`, :code:`RS_iniSlipRate2`): it slips from the first time step on, until the traction has fallen that far.
A creeping shear zone needs next to none at such a low slip rate.
Where the flow is weaker than the steady state of the friction at the start, the state variable starts from that steady state; elsewhere, friction and flow carry the initial traction together.

The flow has no memory: it depends on the present slip rate only, not on how the zone has been sheared before, and not on the temperature that :ref:`thermal pressurization<thermal-pressurization>` computes.
Both the friction and the flow slip with the total slip rate, which drives the state variable, and the heat is what the total strength dissipates.
The flow goes together with :ref:`thermal pressurization<thermal-pressurization>` and with the :ref:`dilatancy of the shear zone<dilatancy>`, but not with the :ref:`regularization after Prakash and Clifton<prakash-clifton>`.
The friction coefficient in the on-fault output (**Mud**, see :ref:`fault output<fault-output-mask>`) is the total strength over the effective normal stress, so it falls where the shear zone flows.

.. _faults-in-porous-media:

Faults in porous media
~~~~~~~~~~~~~~~~~~~~~~

In a :ref:`poroelastic medium<poroelastic>`, the pore fluid on the fault carries a part of the normal stress.
The friction acts on the effective normal stress :math:`\sigma_n + p`, where :math:`\sigma_n` is the total normal stress, negative in compression, and :math:`p` the pore pressure of the medium on the fault, positive where the fluid is compressed.
The waves change both of them.

The initial stress and every nucleation have to give their pore pressure next to their stress or traction, as ``p`` and as ``nuc_p``, ``nuc2_p`` and so on.
Faults away from the porous cells of a run need none.
The stress or traction is the total one:

.. code-block:: YAML

  !ConstantMap
  map:
    T_n: -140.0e6   # total normal stress; the friction acts on -120 MPa [Pa]
    T_s: 70.0e6
    T_d: 0.0
    p: 20.0e6       # pore pressure of the medium [Pa]

Thermal pressurization and the :ref:`dilatancy<dilatancy>` add the pore pressure of the shear zone, so that the friction acts on :math:`\sigma_n + p - P_f`.
An initial pore pressure is therefore to be given once, as ``p`` or as ``tp_iniPressure``, and note that their signs differ.

.. _permeability-of-the-fault:

The permeability of the fault
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The pore fluid passes a fault as if it were not there, unless the core of the fault holds it back.
Then the pore pressure :math:`p` jumps across the fault, and drives a flow through the core, from the plus to the minus side, with the filtration velocity

.. math::

  q = k \left( p^+ - p^- \right),

where :math:`k` is the hydraulic conductance of the core.
A layer of the thickness :math:`w` and the permeability :math:`\kappa` has :math:`k = \kappa / (\nu w)` for a fluid of the viscosity :math:`\nu`; it is taken to be thin, and stores no fluid.
The conductance may vary along the fault, and is an optional parameter of the dynamic rupture yaml file:

.. code-block:: YAML

  !ConstantMap
  map:
    interface_conductance: 1.0e-12  # k [m / (Pa s)]: water in a core of 1 cm with 1e-17 m^2

Zero seals the fault.
Without the parameter, or with ``.inf``, the pore pressure is the same on both sides.
In between, waves find the core as good as sealed if :math:`k` lies far below the compliance of the pores on both sides of the fault, which is some :math:`10^{-8}` to :math:`10^{-7}` m / (Pa s), and as good as open far above it.
SeisSol writes both to the log.

Where the fault is the boundary of a mesh group whose :ref:`material<poroelastic>` has the parameter ``interface_conductance``, this skin of the material lies on its side of the fault, and all of them add up in series, :math:`1/k = 1/k_1 + 1/k_2 + \dots`.

With a pore pressure on each side, the parameter :code:`strengthPorePressure` in the :code:`DynamicRupture` namelist chooses the one that takes off from the normal stress in the strength:

- :code:`'mean'` (default): the mean of both, as in the middle of a core that the fluid crosses steadily;
- :code:`'maximum'`: the larger one, at each point and at each time.
  The strength is exceeded there first if the slip can localize anywhere in the core (Jha and Juanes, 2014, `Water Resources Research <https://doi.org/10.1002/2013WR015175>`__; Zhao and Jha, 2019, `Journal of Geophysical Research: Solid Earth <https://doi.org/10.1029/2019JB017298>`__).

On a plane fault between two equal media, the core lets the pressures of both sides deviate from the one of an open fault by the same amount in opposite directions.
The mean stays as it is then, and the strength notices the core with :code:`'maximum'` only.

The pore pressure ``p`` of the initial stress, and those of the nucleations, are one value for both sides.
A friction law that imposes the slip rate has no strength; it takes a core, but refuses :code:`'maximum'`.
The choices :code:`'average'` and :code:`'linear'` of :ref:`strengthNormalStress<strength-normal-stress>` are refused for a fault that holds back the pore fluid.
The energy output does not contain what the flow through the core dissipates, which is :math:`k (p^+ - p^-)^2` per unit of area and time.

.. _nonlinear-radiation-damping:

Nonlinear radiation damping
~~~~~~~~~~~~~~~~~~~~~~~~~~~

In an elastic medium, a rupture can reach slip rates, and ground motion, higher than those inferred from observations.
Yielding off the fault dissipates energy and lowers both, but it needs the parameters and the initial stress of the whole volume.
The nonlinear radiation damping of Barall and Harris (2023), `The Seismic Record <https://doi.org/10.1785/0320230001>`__, emulates this on the fault alone: a shear traction that grows with the slip rate :math:`V` resists the slip in addition to the strength of the friction law,

.. math::

  \tau_\mathrm{damp}(V) = C_r \left( \left( 1 + \left( \frac{V}{V_0} \right)^n \right)^{1/n} - 1 \right).

It is small for slip rates below :math:`V_0`, and approaches the line :math:`C_r (V / V_0 - 1)` above; the larger the exponent :math:`n \geq 1`, the sharper the transition.

The damping can be enabled with the linear slip-weakening laws (:code:`FL=16`, :code:`6` and :code:`1058`); with any other friction law, SeisSol stops with an error.
It is activated in the ``DynamicRupture`` namelist, together with the exponent:

.. code-block:: Fortran

  &DynamicRupture
  nonlinearRadiationDamping = 1        ! Nonlinear radiation damping 0: inactive; 1: active
  nrd_exponent = 16                    ! Exponent n; needed if the damping is active

:math:`C_r` and :math:`V_0` may vary along the fault, and have to be specified in the dynamic rupture yaml file.
Where :math:`C_r` is zero, there is no damping.

.. code-block:: YAML

  !ConstantMap
  map:
    nrd_stress: 8.0e6     # C_r [Pa]
    nrd_slipRate: 2.0     # V_0 [m/s]

The damping leaves the friction coefficient as it is.
The shear tractions of the fault output are those on the fault, that is, where it slips, the strength and the damping together; the frictional work of the energy output includes what the damping dissipates.
The damping is not to be confused with ``etadamp``, which scales the normal stress that the waves bring to the fault.

.. _roughness-drag:

Drag of the roughness
~~~~~~~~~~~~~~~~~~~~~

Natural faults are rough at all scales, and a mesh follows the longest wavelengths at best.
Once a rough fault has slipped, its two sides do not fit any more: the rock around the bumps has to deform, and resists the slip in addition to the friction.
Fang and Dunham (2013), `Journal of Geophysical Research: Solid Earth <https://doi.org/10.1002/jgrb.50262>`__, derive this resistance for elastic rock, on average over the bumps.
It grows with the slip :math:`D`,

.. math::

  \tau_\mathrm{drag} = k D, \qquad k = \frac{8 \pi^3 \alpha^2}{\lambda_{min}} \frac{G}{1 - \nu},

where :math:`G` is the shear modulus and :math:`\nu` Poisson's ratio.
The roughness has the ratio :math:`\alpha` of the amplitude to the wavelength, :math:`10^{-3}` to :math:`10^{-2}` on natural faults, for all wavelengths down to :math:`\lambda_{min}`, which is to be longer than the slip.
With :math:`G / (1 - \nu)` = 40 GPa and wavelengths down to 100 m, the drag is 0.1 to 10 MPa per metre of slip.
If the fault of the mesh is rough itself, down to the wavelength :math:`\lambda_{mesh}`, only the shorter ones are missing, and :math:`1 / \lambda_{min} - 1 / \lambda_{mesh}` takes the place of :math:`1 / \lambda_{min}`.

:code:`roughnessDrag = 1` in the :code:`DynamicRupture` namelist adds the drag to a friction law that has a strength; with an imposed slip rate, SeisSol stops with an error.

.. code-block:: Fortran

  &DynamicRupture
  roughnessDrag = 1                    ! Drag of the roughness 0: inactive; 1: active

The stiffness :math:`k` may vary along the fault, and has to be specified in the dynamic rupture yaml file.
Where it is zero, there is no drag.
The rock around the bumps yields before it carries more than its strength; the optional parameter :code:`drag_limit` is the largest drag.

.. code-block:: YAML

  !ConstantMap
  map:
    drag_stiffness: 1.0e6 # k [Pa/m]
    drag_limit: 2.0e7     # [Pa]; optional, without it the drag has no limit

The drag points against the slip that the fault has reached, also where it slips in another direction at the moment, and becomes smaller again if the fault slips back.
It leaves the friction coefficient as it is, and does not heat the shear zone.
The shear tractions of the fault output are those on the fault, that is, where it slips, the strength and the drag together; the frictional work of the energy output includes the work against the drag.

Every sub-step of the friction solve takes the slip that the one before has left, so that the drag is of first order in time; :ref:`frictionTimeRule = 'collocation'<friction-time-rule>` is refused.
This is stable for :math:`k \delta t < 2 \eta`, where :math:`\delta t` is the length of a sub-step and :math:`\eta = (1/Z^+ + 1/Z^-)^{-1}` the radiation damping of the shear impedances :math:`Z = \rho c_s` on both sides: up to about :math:`10^{10}` Pa/m for a sub-step of a millisecond.

.. _fault-opening:

Faults that open (faultOpening)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By default, the two sides of a fault slide past each other, and that is all.
Where something pulls them apart, they stay together under any tension, only without a strength (but for the cohesion of the linear slip weakening).
This concerns faults that carry little compression, as close to the surface, where a fluid under pressure bears most of the load, or on the ring fault of a caldera, and those where the slip changes the normal stress, as at bends, branches and between two media.

:code:`faultOpening = 1` in the :code:`DynamicRupture` namelist lets the two sides part there, and meet again.
It goes together with the linear slip weakening (:code:`FL=16`) and with the friction laws of rate and state (:code:`FL=3`, :code:`4`, :code:`7` and :code:`103`); with any other law, SeisSol stops with an error.

.. code-block:: Fortran

  &DynamicRupture
  faultOpening = 1                     ! Opening of the faults 0: they stay together; 1: they open under tension

Every point of the fault then has a gap of the width :math:`g \ge 0`, which grows with the opening rate, the jump of the velocity along the normal of the fault.
Either of two conditions tells the effective normal stress :math:`\sigma_n` (tension is positive) and the opening rate:

* The two sides touch, :math:`g = 0`, as long as :math:`\sigma_n \le S`, where :math:`S` is the tension that the bond between them holds.
  The friction law acts as it does without the opening.
* The fault is open, :math:`g > 0`, and

  .. math::

    \sigma_n = S + p_g \min\left( \frac{g}{w_g}, 1 \right).

  Without a bond and without the loss of pressure :math:`p_g`, both sides are free surfaces, but for the pressure of the fluid in the gap.
  There is no friction.

The bond breaks while the two sides move relative to each other, by the slip :math:`D` and by all the opening :math:`G` that there has been, which closing does not take back:

.. math::

  S = T \max\left(0, 1 - \frac{D + G}{\delta} \right).

It does not heal.
A :code:`forced_rupture_time` breaks it as well, over the same time :code:`t_0` over which it weakens the friction.

The gap is filled with the pore fluid at the pressure that it has at the start: that of the effective normal stress that the fault file gives, or :code:`tp_iniPressure` with :ref:`thermal pressurization<thermal-pressurization>`; what the heat and the dilatancy change of it in the shear zone does not enter.
A gap that opens faster than the fluid can flow in loses this pressure.
:math:`p_g` is the loss in a gap of the width :math:`w_g` or more; the full pressure of the fluid, if there is no fluid at all to fill it.

All of these parameters are optional, may vary along the fault, and are given in the dynamic rupture yaml file:

.. code-block:: YAML

  !ConstantMap
  map:
    tensile_strength: 1.0e6      # T [Pa]; without it 0: the fault opens as soon as it is under tension
    tensile_dc: 0.4              # delta [m]; without it d_c (FL=16) or rs_sl0 (rate and state)
    gap_pressureLoss: 2.0e6      # p_g [Pa]; without it 0
    gap_pressureLossWidth: 0.01  # w_g [m]; needed with gap_pressureLoss

The opening acts on the friction as slip does, as it breaks the contacts of the two sides, too.
The linear slip weakening takes :math:`D + G` for the slip, also for the dynamic stress time of the fault output, and the state variable of rate and state evolves with the sum of the slip rate and of the opening rate (none while the gap closes).
A closed fault with linear slip weakening has its full cohesion, as without the opening; an open one has the share of it that is left of the bond, :math:`S / T`.

The switch goes together with thermal pressurization, with the :ref:`dilatancy<dilatancy>` and the :ref:`viscous flow<viscous-flow>` of the shear zone, and with :ref:`strengthNormalStress<strength-normal-stress>`.
It does not with the :ref:`regularization after Prakash and Clifton<prakash-clifton>` (nor with :code:`FL=6`), with the :ref:`nonlinear radiation damping<nonlinear-radiation-damping>`, with the :ref:`drag of the roughness<roughness-drag>`, with :ref:`frictionTimeRule = 'collocation'<friction-time-rule>`, and in :ref:`poroelastic media<faults-in-porous-media>`; SeisSol stops with an error then.

An opening follows from the normal stress on the fault alone, so this has to be right where it is close to zero.
On an unstructured mesh, the default flux next to the fault leaves oscillations in it, which would open and close the fault from point to point; :ref:`strengthNormalStress = 'average'<strength-normal-stress>` takes the normal stress of the waves from the face as a whole, also for the opening.
The gap is of first order in the length of a time step, as the slip of the friction laws is.

The on-fault output has the width of the gap, the opening rate and all the opening so far (see :ref:`OutputMask<fault-output-mask>`), and the :doc:`energy output <energy-output>` the work of the opening and the volume of the gaps.
The slip and the slip rate remain those along the fault, but a point ruptures as well where it opens faster than 1 mm/s.


Nucleation
~~~~~~~~~~~~~~~~~~~~~~

SeisSol provides several options to enforce artificial nucleation within a limited temporal and spatial extent.
The additional nucleation stress applied to the fault plane needs to be specified using the parameters ``Tnuc_s`` (along strike), ``Tnuc_d`` (along dip), and ``Tnuc_n`` (normal stress).
Alternatively, if the stress state is described by the full stress tensor, use parameters ``nuc_xx``, ``nuc_yy``, ``nuc_zz``, ``nuc_yz``, ``nuc_xz``, and ``nuc_xy``.
The parameter ``s_0`` defines the start time of artificial nucleation, while ``t_0`` sets the characteristic nucleation time over which the additional stress is applied, measured from the start time.
A nucleation is therefore in effect between ``s_0`` and ``s_0 + t_0``.
By default, :code:`s_0 = 0` and :code:`t_0 = 0`; a vanishing ``t_0`` applies the whole additional stress at once, at the start time.

Both of them may instead be given per point in the fault `yaml` file, as ``nuc_onset`` and ``nuc_rise_time``.
Where the fault provides one of them, it replaces the parameter of the same meaning for that nucleation; where it does not, the parameter holds for all points.
A ``nuc_onset`` that varies over the fault describes a nucleation front that travels across it, at whatever speed the field prescribes, while ``nuc_rise_time`` sets how long a point takes to reach the full additional stress once the front has passed it.
Note that the fault is then fully nucleated at the largest onset plus the rise time there, and not at ``s_0 + t_0``.

Multiple nucleations
^^^^^^^^^^^^^^^^^^^^

SeisSol supports multiple episodes of artificial nucleation, 16 at most.
``NucleationCount`` in the ``DynamicRupture`` namelist gives their number; without it, SeisSol only applies the first one.
The parameters of the further episodes have a number in their names:

- Nucleation start times: ``s_0``, ``s2_0``, ``s3_0``, ...
- Characteristic nucleation times: ``t_0``, ``t2_0``, ``t3_0``, ...
- Projected nucleation stress components: ``Tnuc_s``, ``Tnuc2_s``, ``Tnuc3_s``, ...
- Nucleation stress tensor components: ``nuc_xy``, ``nuc2_xy``, ``nuc3_xy``, ...
- Per point start times: ``nuc_onset``, ``nuc2_onset``, ``nuc3_onset``, ...
- Per point characteristic nucleation times: ``nuc_rise_time``, ``nuc2_rise_time``, ``nuc3_rise_time``, ...

Every episode is applied independently of the others, so two regions of the fault that are to nucleate with different characteristic times can be given as two episodes with stress patches that do not overlap.
At initialization, SeisSol reports for every episode whether it is parameterized by traction or by stress, and whether its start time and characteristic time come from the fault `yaml` file or from the parameter file.

Forced rupture time
^^^^^^^^^^^^^^^^^^^

If :code:`forced_rupture_time` is specified in the fault `yaml` file, the friction coefficient is artificially reduced from its static value to its dynamic value at the given time (e.g., Gabriel et al., 2012).
This method enables a smooth nucleation process without affecting the overall stress drop.
In this case, the characteristic nucleation time ``t_0`` defines the duration of the linear transition from static to dynamic friction, and ``s_0`` is ignored.

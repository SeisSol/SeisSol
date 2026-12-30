..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _attenuation:

Attenuation
===========

Introduction
------------

-  Q is measuring the decay of wave amplitude during its propagation in
   the medium and is physically defined as the ratio of wave energy to the energy dissipated per cycle of oscillation.
-  The actual dissipation mechanisms, as scattering, heat generation,
   frictional losses in the vibrating crystal lattice, etc., "causing Q"
   can be manifold and do not have to follow similar physics.
-  Q is not very frequency-dependent over a large range of (lower)
   frequencies but observations are ambiguous at higher frequencies.
   It can grow with a power of the frequency there, see :ref:`attenuation-power-law`.
-  Common choices are :math:`Q_s \sim 0.5 Q_p` and :math:`Q_s \sim 40-50V_s` (in km/s) (e.g.
   Olsen et al., 2009). :math:`Q_s = 100-200` for shallow sediments.
-  :math:`Q_p` has a bound: a P wave shears the medium as well, and what the shear loses is given by :math:`Q_s`. The compression
   loses the rest, which is positive only for :math:`Q_p < \frac{3}{4} (V_p/V_s)^2 Q_s`; :math:`Q_p = 2 Q_s`, for instance, needs
   :math:`V_p/V_s > 1.63`. Beyond, the medium gains energy when it is compressed; SeisSol warns about that. Since the fit over the
   frequency band misses the quality factors by a few percent, stay below the bound by some percent as well if a compression
   shall lose (almost) nothing, e.g. with :math:`Q_p = 0.72 (V_p/V_s)^2 Q_s` for :math:`Q_s \geq 50`.
-  In damaged fault zones :math:`Q_s` would be expected to be as low as on the
   order of 10 and potentially smear out slip rate on the fault
   without affecting rupture speeds.

Implementation
--------------

-  Implementing attenuation in SeisSol follows the ideas of a general
   Maxwell or Zener body.
-  Each damping mechanism can be parametrized by its own relaxation
   frequency.
-  It aims at resolving the given Q with an adequate
   number of anelastic functions and relaxation frequencies to cover the frequency range under interest.
   Usually, 3 Maxwell bodies are enough for 5% error over two decades of frequencies, see :ref:`attenuation-fit`.

Stability with Local time stepping
----------------------------------

The maximum timestep may need to be decreased in SeisSol to avoid stability issues when using attenuation and local time stepping.
Practically, we found that if the maximum timestep is below :math:`0.25 T_3` with :math:`T_3 = 1/ f_3 = 1/(\mathrm{FreqCentral} \sqrt{ \mathrm{FreqRatio}})`, stability should be ensured.
This is done by default by SeisSol when attenuation is turned on, and the parameter ``FixTimeStep`` of the the ``&Discretization`` namelist (main parameter file) is not set.
If SeisSol is yet unstable, further decrease of the maximum timestep can be tried by manually setting the value of ``FixTimeStep``.

Compiling
---------


In ccmake, use:

.. code::

    EQUATIONS                        viscoelastic
    NUMBER_OF_MECHANISMS             3

Note that the equations='viscoelastic' is operational but deprecated.

Dispersion
----------

The attenuation implementation implies dispersion in P and S wave
velocities: that why we need to define a central frequency at which
:math:`V_p/V_s` are exact. In addition, the effective Q values are not exactly
equal to the desired Q, but are oscillating around those values. The
variation of :math:`V_p`, :math:`V_s`, :math:`Q_p` and :math:`Q_s` with frequency can be visualized using
`ViscoelasticModComp.m <https://github.com/SeisSol/SeisSol/blob/master/preprocessing/science/ViscoelasticModComp.m>`__.

Parametrization
---------------

Add Inside the parameter file of SeisSol, in the '&equations' section
(frequencies values to be adapted to the source frequency content):

.. code:: fortran

   FreqCentral=0.5
   FreqRatio=100

The spatial variation of :math:`Q_s` and :math:`Q_p` are defined with easi in the
MaterialFileName. Here is an example of easi file, in which :math:`Q_s` and :math:`Q_p`
are directly related to the shear wave speed :math:`V_s`:

.. code:: yaml

   !ASAGI
   file: ../material/vmodel_500.nc
   parameters: [rho, mu, lambda]
   var: data
   components: !FunctionMap
     map:
       rho:    return rho;
       mu:     return mu;
       lambda: return lambda;
       Qs:     return 0.05 * sqrt(mu/rho);
       Qp:     return 0.1 * sqrt(mu/rho);


FreqCentral and FreqRatio
-------------------------

| The relaxation frequencies are logarithmically equispaced, i.e.

| :math:`\log(f_{i+1})-\log(f_i) =` constant.

In the parameter file, one has to give a frequency ratio of maximum to minimum frequency and a central frequency.
For example, in the case of 3 mechanisms the following relations define the relaxation frequencies:

| :math:`f_2 = \mathrm{FreqCentral}`

| :math:`\log(f_3)-\log(f_2) = \log(f_2) - \log(f_1)`

| :math:`f_3 / f_1 = \mathrm{FreqRatio}`

This leads  to :math:`f_1 = \mathrm{FreqCentral} / \sqrt{\mathrm{FreqRatio}}` and :math:`f_3 = \mathrm{FreqCentral}  \sqrt{\mathrm{FreqRatio}}`.

Outside of the frequency band :math:`f_1 - f_3`, Q goes to infinity, yielding
elastic behavior.


.. _attenuation-power-law:

Quality factors that grow with the frequency
--------------------------------------------

In many regions, the quality factors grow with the frequency above about 1 Hz.
SeisSol takes a common form of that (e.g. `Withers et al., 2015 <https://doi.org/10.1785/0120150020>`__): a constant up to a transition frequency :math:`f_T`, and a power of the frequency from there on,

.. math::

   Q(f) = \begin{cases}
     Q_0 & f \leq f_T \\
     Q_0 \, (f / f_T)^\gamma & f > f_T
   \end{cases}

The parameters ``Qp`` and ``Qs`` of the material file are :math:`Q_0` for the P and the S waves.
Three more parameters are optional:

-  ``Qp_exponent`` and ``Qs_exponent`` are the exponents :math:`\gamma` for the P and the S waves.
   Without them, the quality factors are constant.
   Observations lie between 0 and 1, and no relaxation can let a quality factor grow faster than the frequency itself.
-  ``Q_transition_frequency`` is the transition frequency :math:`f_T` for both of them, in Hz.
   It is 1 Hz by default.

.. code:: yaml

   !ConstantMap
   map:
     rho:                    2700.0
     mu:                     3.24e10
     lambda:                 3.24e10
     Qp:                     100.0
     Qs:                     50.0
     Qp_exponent:            0.6
     Qs_exponent:            0.6
     Q_transition_frequency: 1.0

The bound on :math:`Q_p` from above holds at every frequency.
It is safe to take the same exponent for both waves.


.. _attenuation-fit:

How closely the attenuation follows the quality factors
-------------------------------------------------------

In every cell, each mechanism :math:`l`, of the relaxation frequency :math:`\omega_l = 2 \pi f_l`, takes a share :math:`Y_l` of the modulus of the P waves and another one of that of the S waves.
These shares solve

.. math::

   \frac{1}{Q(\omega_k)} = \sum_l Y_l \, \frac{\omega_l \omega_k + \omega_l^2 / Q(\omega_k)}{\omega_l^2 + \omega_k^2}

(`Emmerich and Korn, 1987 <https://doi.org/10.1190/1.1442386>`__) as well as possible at the relaxation frequencies and in the middle between any two of them: with the least squares of the errors, relative to :math:`1 / Q(\omega_k)`.
None of the shares is negative, since such a mechanism would add energy to the waves of some frequencies.

When SeisSol starts, it says how closely the attenuation follows the quality factors between the lowest and the highest relaxation frequency, in the worst cell:

::

   From 0.05 to 5 Hz, the attenuation by 3 relaxation mechanisms follows the quality factors to within 5.03 %.

From 20 % on, that is a warning.
More mechanisms or a smaller ``FreqRatio`` give a closer fit.
The table shows the largest deviation for :math:`Q_0 = 50` and a transition frequency in the middle of the band:

.. list-table::
   :header-rows: 1

   * - Mechanisms
     - ``FreqRatio``
     - :math:`\gamma = 0`
     - :math:`\gamma = 0.2`
     - :math:`\gamma = 0.4`
     - :math:`\gamma = 0.6`
     - :math:`\gamma = 0.8`
   * - 3
     - 100
     - 5 %
     - 5 %
     - 7 %
     - 9 %
     - 15 %
   * - 3
     - 1000
     - 38 %
     - 36 %
     - 37 %
     - 43 %
     - 55 %
   * - 4
     - 1000
     - 7 %
     - 15 %
     - 24 %
     - 34 %
     - 43 %
   * - 5
     - 1000
     - 3 %
     - 3 %
     - 4 %
     - 7 %
     - 16 %
   * - 8
     - 10000
     - 3 %
     - 4 %
     - 8 %
     - 12 %
     - 16 %


.. _attenuation-mechanisms:

Relaxation mechanisms in the material file
------------------------------------------

A material file can also give the relaxation mechanisms themselves, for example those of another code or of a fit of your own.
At the angular frequency :math:`\omega`, a modulus :math:`M` with the unrelaxed value :math:`M_U` is then

.. math::

   M(\omega) = M_U \left( 1 - \sum_l Y_l \, \frac{\omega_l}{\omega_l + i \omega} \right)

The parameters are, for the mechanisms :math:`l = 1, 2, \ldots` up to ``NUMBER_OF_MECHANISMS``:

-  ``Yp_1``, ``Yp_2`` and so on: the shares :math:`Y_l` for the modulus :math:`\lambda + 2 \mu` of the P waves.
-  ``Ys_1``, ``Ys_2`` and so on: the shares :math:`Y_l` for the modulus :math:`\mu` of the S waves.
   A viscoacoustic material does not have them.
-  ``relaxation_frequency_1``, ``relaxation_frequency_2`` and so on: the relaxation frequencies :math:`f_l = \omega_l / (2 \pi)` in Hz, in any order.
   They are optional.
   Without them, the mechanisms have the frequencies that follow from ``FreqCentral`` and ``FreqRatio``.

.. code:: yaml

   !ConstantMap
   map:
     rho:                    2700.0
     mu:                     3.24e10
     lambda:                 3.24e10
     relaxation_frequency_1: 0.05
     relaxation_frequency_2: 0.5
     relaxation_frequency_3: 5.0
     Yp_1:                   0.016
     Yp_2:                   0.013
     Yp_3:                   0.017
     Ys_1:                   0.032
     Ys_2:                   0.025
     Ys_3:                   0.034

The parameters ``mu`` and ``lambda`` are still the moduli at the frequency ``FreqCentral``.
``Qp`` and ``Qs`` have no effect and can be left out.
If the file has them, SeisSol says how closely the mechanisms follow them; without them, it names the quality factors that result:

::

   From 0.05 to 5 Hz, the 3 relaxation mechanisms of the material file result in quality factors from 98 to 109 for the P waves and from 48.6 to 54 for the S waves.

The material has to lose energy, whatever the waves do.
So no share can be negative, those of the same waves have to add up to less than 1, and each mechanism has to take at least as much of a P wave as of the shear in it, :math:`Y^P_l (\lambda + 2 \mu) \geq \frac{4}{3} Y^S_l \mu`.
SeisSol warns where that is not the case.

The largest time step heeds the relaxation frequencies of the material file: in every cell, it is at most a quarter of the shortest period, :math:`0.25 / \max_l f_l`.

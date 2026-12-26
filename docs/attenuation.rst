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
-  Common choices are :math:`Q_s \sim 0.5 Q_p` and :math:`Q_s \sim 40-50V_s` (in km/s) (e.g.
   Olsen et al., 2009). :math:`Q_s = 100-200` for shallow sediments.
-  In damaged fault zones :math:`Q_s` would be expected to be as low as on the
   order of 10 and potentially smear out slip rate on the fault
   without affecting rupture speeds.

Implementation
--------------

-  Implementing attenuation in SeisSol follows the ideas of a general
   Maxwell or Zener body.
-  Each damping mechanism can be parametrized by its own relaxation
   frequency.
-  It aims at resolving a frequency-independent Q with an adequate
   number of anelastic functions and relaxation frequencies to cover the frequency range under interest.
   Usually, 3 Maxwell bodies are enough for 5% error.

Time step
---------

The mechanisms relax explicitly in time, and so the time step of a cell with attenuation has to resolve the
fastest one. SeisSol limits it to

.. math::

    \Delta t \leq 0.25 \, T_3, \qquad T_3 = \frac{1}{f_3} = \frac{1}{\mathrm{FreqCentral} \sqrt{\mathrm{FreqRatio}}}

or to :math:`0.25 / \mathrm{FreqCentral}` with a single mechanism. The limit holds for the cells with
attenuation only, and in addition to the ones for all cells: by the waves, and by the parameter ``FixTimeStep``
of the ``&Discretization`` namelist (see :ref:`time_step_width`). It becomes the lowest of them in large cells,
which local time stepping would otherwise let take longer time steps.

Without waves, the relaxation is stable up to :math:`0.32 \, T_3` at order 2, :math:`0.40 \, T_3` at order 3,
:math:`0.44 \, T_3` at order 4 and :math:`0.68 \, T_3` at order 8. A cell for which the waves have the same limit
needs some of that margin at the odd orders. :math:`0.25 \, T_3` leaves enough of it, down to quality factors
of 10. For a fluid with a quality factor of 5 at order 3, set ``FixTimeStep`` to :math:`0.22 \, T_3`.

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

..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _cohesive-zone:

The cohesive zone and the mesh at the faults
============================================

Behind the front of a rupture, the strength of the fault falls from its static to its dynamic level.
The strip in which it does so is the cohesive zone (or process zone).
The slip rate has its peak there, and the zone decides how fast the rupture runs: a mesh that does not resolve it gives a rupture at the wrong speed, even if everything around it is well resolved.
So the width of the zone sets the size of the faces of the faults, and thus much of what a run costs.

What a run reports
------------------

SeisSol says in the log how wide the zone is and how many faces of the faults that is: at the start of a run for the rupture that it expects, and at the end for the one that it has computed.

.. code-block:: none

   The cohesive zone of a rupture at 90 % of the shear wave speed would be 54.73 m wide, or 1.528 faces
   of the faults (medians over the 0.08 km^2 that can rupture); on 5 % of this area, it would be at
   most 54.73 m, or 1.528 faces.
   The faces of the faults resolve that in the order of their cells; those of up to 109.5 m do on
   95 % of the area.
   ...
   The cohesive zone was 76.06 m wide, or 2.124 faces of the faults (medians over the 0.08 km^2 that
   have ruptured); on 5 % of this area, it was at most 48.19 m, or 1.345 faces.
   The faces of the faults resolve that in the order of their cells; those of up to 96.38 m do on
   95 % of the area.

If more than 5 % of the area has larger faces than the order of their cells allows (see below), a warning takes the place of the second sentence.
It gives the share of that area, the place of the face that falls short most, and the size of the faces that would do.

Before the rupture, the width is an estimate from the parameters and the initial stress of the faults (see :ref:`cohesive-zone-expected`).
A warning at the start thus says that the mesh is probably too coarse, before the run has cost anything; the report at the end tells whether it was.

The :ref:`run summary<run-summary>` holds the same numbers under ``faults``, in ``expectedCohesiveZone`` and ``cohesiveZone``, with an entry for each of the simulations of the run.

.. _cohesive-zone-faces:

How many faces it takes
-----------------------

SeisSol compares with these numbers of faces per cohesive zone:

.. list-table::
   :header-rows: 1

   * - Order
     - 2
     - 3
     - 4
     - 5
     - 6
     - 7
     - 8
   * - Faces
     - 3
     - 1.7
     - 0.9
     - 0.6
     - 0.5
     - 0.4
     - 0.35

Those of the orders 3 to 6 are from the convergence study of Wollherr et al. (2018), each the larger one of its values with and without plasticity.
There, the errors of the rupture time, of the peak slip rate and of the final slip are then about 0.2 %, 7 % and 1 % or less, which Day et al. (2005) take for sufficient.
The others continue them along the errors of an antiplane rupture whose exact solution is known (``fault2d-antiplane`` of the :doc:`verification suite<verification-exact-solutions>`, also with half its slip-weakening distance).
At the numbers of the table, this rupture has peak slip rates within 5 % of the exact ones in all orders, and its rupture times are off by up to 4 % of the time that the zone takes to pass a point.

They are the least that a rupture needs, not a guarantee.
What matters in the end is whether the result still changes on a finer mesh or in a higher order.

The width that a run measures
-----------------------------

The width on a face is :math:`\Lambda = v \, (t_d - t_r)`:

* :math:`t_r` is the rupture time and :math:`t_d` the dynamic stress time of the points of the face (**RT** and **DS** of the :doc:`fault output<fault-output>`), whose difference SeisSol averages over the face.
* :math:`v` is the speed of the front, from the linear function that is closest to the rupture times on the face. Where the fault fails nearly at once, as in a nucleation, SeisSol takes no more than the speed of the P waves.

With the :ref:`viscous flow of the shear zone<viscous-flow>`, the dynamic stress is that of the friction alone, whatever the flow leaves of it.

Faces count once all of their points have reached the dynamic stress.
The size of a face is the edge of an equilateral triangle with its area, and the number of faces is the width over this size.

There is no report at the end for friction laws without a dynamic stress time: the imposed slip rates, and among the rate-and-state laws all but strong velocity weakening (:code:`FL=103`).
On a mesh that is much too coarse, the zone cannot get narrower than a part of a face, about a fifth in order 7 and a third in order 3.
The report then still warns, but the size it gives is too large: repeat the run with it.

.. _cohesive-zone-expected:

The width that it expects
-------------------------

At rest, the zone would have the width (Palmer and Rice, 1973; Day et al., 2005)

.. math::

   \Lambda_0 = \frac{9 \pi}{32} \, \frac{G \, D}{\tau_s - \tau_d} ,

with the shear modulus :math:`G` (the harmonic mean of those of the two sides), the strength :math:`\tau_s` that the rupture has to overcome, the strength :math:`\tau_d` that remains, and the slip :math:`D` over which a strength that falls linearly takes up the same energy between the two:

* With linear slip weakening, :math:`D` is the critical distance, and the strengths are those with the static and the dynamic friction coefficient, under the effective normal stress and with the cohesion.
* With rate and state, the strengths are those at a slip rate of 1 m/s, first with the state variable of the fault before the rupture, and then in the steady state. For the aging law, :math:`D = L \, (\tau_s - \tau_d) / (b \, \sigma_n)`, so that :math:`b \, \sigma_n / L` is the rate of the weakening (Rubin and Ampuero, 2005). For the other laws, whose strength falls exponentially over the distance :math:`L`, :math:`D = 2 L`.
* With the :ref:`viscous flow of the shear zone<viscous-flow>`, the strengths are what the flow leaves of these at 1 m/s. :math:`D` stays, although a strength near that of the flow falls later than the friction, so that the zone may be wider.

A rupture narrows its zone the faster it runs, and the longer it runs, the closer its front gets to the limiting speed.
SeisSol takes :math:`\Lambda = \Lambda_0 \sqrt{1 - v^2 / v_s^2}` at :math:`v = 0.9 \, v_s`, i.e. 44 % of :math:`\Lambda_0`.
This is the zone of a front that runs across the direction of the slip (mode III).
Along the direction of the slip (mode II), it is wider at rest by :math:`1 / (1 - \nu)`, but has nearly the same width at 90 % of the limiting speed there, which is that of the Rayleigh waves.

Only the places count at which a rupture can spread: where the initial shear stress :math:`\tau_0` is larger than :math:`\tau_d`, and :math:`(\tau_s - \tau_0) / (\tau_0 - \tau_d)` at most 5.
So barriers do not count, nor do parts of the faults that get stronger with the slip rate; the nucleation is not part of the initial stress.

There is no estimate for the imposed slip rates and for the approximation of thermal pressurization by a friction law (:code:`FL=1058`).
Thermal pressurization is not taken into account otherwise.

In the antiplane rupture above, SeisSol expects 55 m.
On 5 % of this fault, the zone is at most 48 m wide in the exact solution, and its median is 73 m.
So take the estimate as a guide to the first mesh, and the report at the end of its run as the one to the final mesh.

References
----------

- Day, S. M., Dalguer, L. A., Lapusta, N., and Liu, Y. (2005). Comparison of finite difference and boundary integral solutions to three-dimensional spontaneous rupture. *Journal of Geophysical Research*, 110, B12307.
- Palmer, A. C., and Rice, J. R. (1973). The growth of slip surfaces in the progressive failure of over-consolidated clay. *Proceedings of the Royal Society of London A*, 332, 527-548.
- Rubin, A. M., and Ampuero, J.-P. (2005). Earthquake nucleation on (aging) rate and state faults. *Journal of Geophysical Research*, 110, B11312.
- Wollherr, S., Gabriel, A.-A., and Uphoff, C. (2018). Off-fault plasticity in three-dimensional dynamic rupture simulations using a modal Discontinuous Galerkin method on unstructured meshes: implementation, verification and application. *Geophysical Journal International*, 214(3), 1556-1584.

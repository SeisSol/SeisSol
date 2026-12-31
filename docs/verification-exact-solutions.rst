..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Verification of dynamic rupture against exact solutions
=======================================================

The verification suite in ``tests/verification`` runs SeisSol on small meshes
that it generates itself (``minimesh.py``) and holds what the fault receivers
and the volume receivers record against solutions that are exact up to the
error of an independent integration, which is far below that of the case.
This page describes the cases that do so for dynamic rupture, the solutions
they are compared with, and how their thresholds come about.

Running the cases
-----------------

The cases are part of the tests of a build with ``TESTING=ON``. Each case is a
pair of tests per configuration, the run of SeisSol and the comparison, e.g.

.. code-block:: bash

   ctest -R "fault2d-antiplane<elastic-o6-f64>"

runs ``verification.fault2d-antiplane<elastic-o6-f64>`` and then
``verification.exact.fault2d-antiplane<elastic-o6-f64>``. All of them carry the
label ``convergence``; ``ctest -L convergence`` runs them, ``ctest -LE
convergence`` leaves them out. The meshes need ``h5py``, the spectral method
of the cases on ``fault2d-periodic`` needs ``scipy``; without it, these cases
are skipped, their runs as well as their comparisons. The cases run in the
configurations of the elastic and the anisotropic equations, the latter with an
anisotropic material that is isotropic in effect, and with media with tilted
axes of their own; those on ``fault1d-long`` run in the configurations of
the viscoelastic and the poroelastic equations, and, with plasticity, of the
elastic ones. With fused simulations, each
simulation runs the case, and
each is compared. The cases on ``fault2d-periodic``, which take minutes each,
run in double precision, in order 6, without fused simulations only, and carry
the label ``spectral`` as well; ``ctest -LE spectral`` leaves them out.

``fault1d.py self-test`` and ``antiplane.py self-test``
(``verification.fault1d.self-test`` and ``verification.antiplane.self-test``)
hold the exact solutions themselves against what is known in closed form or
computed otherwise, such as finite differences of a single mode.

The spectral solution of a case on ``fault2d-periodic`` is the same in every
configuration that runs it. Its comparisons keep it at the receivers in
``tests/verification/solutions`` of the build, 1.4 to 3.1 MB per case, under a
key of all that it is computed from: the inputs of the case, the versions of
numpy and scipy, and the scripts. The first comparison of a case computes it,
in one to three minutes, up to eight for the in-plane cases; the others, which run
one after another, and every repeated comparison read it. Removing the
directory makes the comparisons compute their solutions anew.

The meshes
----------

``fault1d``
   A column across the fault plane :math:`x = 0`, periodic along the fault
   and open across it. A fault that starts out uniform stays uniform: nothing
   is transferred along it, each side radiates a plane wave straight away
   from it, and every point of the fault solves the same ordinary
   differential equation. ``fault1d-bimaterial`` has another medium on either
   side.

``fault2d``
   The column drawn out along :math:`y` to 1200 m, for a forced rupture front
   that runs along it faster than the shear waves.

``fault2d-periodic``
   800 m along :math:`y` and :math:`266.7` m across the fault, periodic in all
   directions: what the fault sends out returns to it from the other side,
   which no outflow plane could take without reflecting part of what arrives
   inclined. A spontaneous rupture runs out on it from a nucleation along
   :math:`y`.

``fault2d-surface``
   The half :math:`y > 0` of ``fault2d-periodic``, with free surfaces at
   :math:`y = 0` and :math:`y = 400` m in place of the period. An antiplane
   rupture that nucleates about :math:`y = 0` is even in :math:`y` on
   ``fault2d-periodic``, so that both planes carry no shear traction there, as
   free surfaces do: the rupture breaks the surface, and the spectral method
   takes the mirrored mesh.

``fault2d-cross``
   Two faults, :math:`x = 0` and :math:`y = 0`, which cross in the middle of a
   square of :math:`533.3` m that is periodic in all directions. An antiplane
   rupture slips along the line the two share. Its field is even about
   the other fault if it runs out from this line, and so it leaves no shear
   traction there: if both faults rupture alike, each does so as if it were
   alone. The spectral method of a single fault holds for both, and in the
   volume, what the two send out adds up.

``fault3d-strip``
   A fault of 800 m by 400 m, periodic along :math:`z` and open elsewhere, for
   a rupture that runs along :math:`y` in a strip of it, and is locked beside
   it. Its cells of 50 m need no more than order 4.

``fault1d-dip60``, ``fault1d-dip30``, ``fault1d-flat``
   ``fault1d`` turned in space, for a fault that dips by 60 or 30 degrees and
   a horizontal one, none of which strikes along an axis, and whose lattice
   runs along neither its strike nor its dip. The runner turns the receivers,
   the reference point and the stresses of the fault with the mesh, and the
   exact solution the waves it predicts; the fault receivers report along the
   strike and the dip of the turned fault, which on the horizontal one are
   those of :doc:`left-lateral-right-lateral-normal-reverse`.

``fault1d-long``, ``fault1d-long-bimaterial``
   ``fault1d`` drawn out to 400 m across the fault, for anelastic and porous
   media, and for plasticity without a yield. The outflow planes absorb the
   shear wave of the unrelaxed impedance :math:`Z_U`, and reflect
   :math:`(Z_U - Z) / (Z_U + Z)` of one whose impedance relaxes to :math:`Z`:
   3 to 6 per cent below 50 Hz with the quality factors of the cases, 2.5 per
   cent below the frequency of Biot in their porous medium, and nearly all of
   what arrives well below :math:`1 / T_v` under plasticity, whose impedance
   relaxes to zero. Six cells on either side keep what they reflect away from
   the fault and the receivers for the time of the cases.

``fault1d-lts``
   ``fault1d`` with thin cells along the fault, whose time step is less than
   half that of the cells beyond: local time stepping at the rate 2 puts the
   fault in a cluster of its own, and its waves cross into the next cluster,
   of the volume receivers.

``fault1d-relabel``, ``fault2d-periodic-relabel``
   The meshes with their vertices numbered at random, which puts their fault
   faces on 11 and on all 14 pairs of the faces of their cells (see
   :doc:`verification-suite`). With a quadrature rule on the faces that is not
   fully symmetric, the points of a face lie elsewhere as well.

The exact solutions
-------------------

``fault1d.Problem``
   The 0D problem of a uniform fault: the traction is the load minus the
   radiation damping :math:`\eta V`, :math:`\eta = 1 / (1/Z_- + 1/Z_+)`, in an
   anisotropic medium a matrix, which couples the slip to the normal stress.
   It is integrated with steps far below the time step of the case, for linear
   slip weakening (FL=16), with a forced rupture time, and its proxy of thermal
   pressurization (FL=1058), both with a nonlinear radiation damping or
   without, for the rate-and-state laws FL=3, 4, 7 and 103, for all of these
   with the Prakash-Clifton regularization or without, and with the drag of the
   roughness or without, for all but the proxy with thermal pressurization or
   without, for those of rate and state with the dilatancy of the shear zone or
   without and with its viscous flow or without, for FL=103 with a slip rate of
   the weakening that falls with the temperature of the shear zone or without
   and with contacts that melt or without, and for the imposed slip rates FL=33
   and 34. The friction laws follow :doc:`dynamic-rupture` and
   :doc:`slip-rate-on-dr` and the publications they point to, not the code they
   are meant to check.

   A fault that opens (see :ref:`fault-opening`) adds the width of the gap to
   the unknowns. Across the gap, the jump of all three components of the
   velocity follows from the load less what the gap still takes, in an
   anisotropic medium with the whole matrix :math:`\eta`, and each side radiates
   a plane wave of compression as well. The steps end where the fault opens and
   where the gap closes: there the slip rate and the normal stress jump. This
   holds for elastic media, and for FL=16, 3, 4, 7 and 103.

   In an anelastic medium (:doc:`attenuation`), the shear modulus relaxes as
   :math:`M(s) = \mu_U (1 - \sum_l Y_l \omega_l / (s + \omega_l))` for the
   Laplace variable :math:`s`, with the mechanisms fitted to the quality
   factors as Emmerich and Korn (1987) fit them, and so does the impedance
   :math:`Z(s) = \sqrt{\rho M(s)}`. The fault takes :math:`\eta` of the
   unrelaxed media at once and the rest as a convolution with the slip rate,
   whose kernel, analytic but on cuts along the negative real axis, a
   quadrature on the cuts takes to a sum of exponentials that the integration
   carries along. The waves disperse on their way to the receivers: their
   propagator is a front at the unrelaxed speed, damped, and a tail, which an
   inversion on Talbot's contour samples.

   In a porous medium, as SeisSol poses Biot's equations, the pore fluid,
   which a shear wave first leaves behind, follows the skeleton as Darcy's
   friction drags it along: the density the wave moves relaxes from
   :math:`\bar\rho - \rho_f^2 / m`, :math:`m = T \rho_f / \phi` with the
   tortuosity :math:`T` and the porosity :math:`\phi`, to the density
   :math:`\bar\rho` of the mixture as :math:`\rho(s) = \bar\rho - \rho_f^2 s
   / (m s + \nu / \kappa)`, with the viscosity :math:`\nu` and the
   permeability :math:`\kappa` of Darcy's friction, and the impedance
   :math:`Z(s) = \sqrt{\mu \rho(s)}` with it,
   which the same quadrature and inversion take. The integration takes steps
   that resolve the frequency of Biot.

   The slip sends out shear waves alone, but P waves may reach a fault in a
   porous medium from elsewhere, and change its normal stress and its pore
   pressure. ``fault1d.PorousColumn`` has those that a pore pressure sends out
   which is out of balance at the start, a polynomial within each of several
   layers. For each frequency of a Fourier series, damped in time, both P
   waves, the fast and the slow one, run through every layer in both
   directions, next to a polynomial that balances the initial state; they meet
   at the boundaries of the layers, at the absorbing ends, and at the fault,
   across which the pore pressure jumps by :math:`q / k` for the filtration
   velocity :math:`q` and the conductance :math:`k` of its core. The strength
   takes the normal stress and the pore pressure that these waves bring to the
   fault as a part of its load.

   Under plasticity whose Drucker-Prager parameters have no cohesion, friction
   or initial stress, the yield is zero, and every deviatoric stress relaxes
   towards zero with the time :math:`T_v` (Wollherr et al., 2018), as in a
   Maxwell body: the shear modulus relaxes as :math:`\mu s / (s + 1 / T_v)`,
   the anelastic one of a single mechanism with the coefficient 1, to zero,
   and the same quadrature and inversion take its impedance. SeisSol splits
   each step into an elastic one and the relaxation, which leaves its
   stresses by about :math:`\Delta t / (2 T_v)` from those of the Maxwell
   body; a yield that is not zero makes the relaxation nonlinear, and has no
   exact solution here.

``fault1d.Front``
   A forced rupture front that runs faster than the shear waves outruns all it
   sends out: behind it, every point of the fault solves the problem of
   ``fault1d``, shifted to its rupture time, until the waves of where the front
   starts arrive.

``antiplane.Antiplane``, ``antiplane.Inplane`` and ``antiplane.Opening``
   The spectral boundary integral method of a fault between two halves of the
   same isotropic solid, periodic along :math:`y` and across the fault, for an
   antiplane rupture, which slips along :math:`z`, and for an in-plane rupture
   of mode II, which slips along :math:`y` (Perrin, Rice and Zheng, 1995;
   Geubelle and Rice, 1995; Lapusta et al., 2000). Each Fourier mode of the slip
   transfers stress along the fault through a convolution kernel, and the
   images of the fault across the period add the waves that return; in plane,
   the P waves arrive first, and the near field of P and S waves acts between
   their arrivals. Every point of the fault solves the friction law with the
   transferred stress, here with the laws of ``fault1d.Problem`` and the
   instantaneous healing of linear slip weakening (``lsw_healingThreshold``).
   A fault that opens, of mode I, and does not slip takes the bond of
   ``fault1d.FaultOpening`` in place of a friction law, and sends out the P waves
   that carry off what the opening radiates.
   The field off the fault follows from the propagators of the waves of each
   mode. The description of ``antiplane.py`` derives all kernels. Its self-test
   holds them against finite differences and against cracks that grow at a
   constant speed, whose traction is known in closed form (Kostrov, 1964, and
   Burridge, 1973, for a slip; Broberg, 1960, for an opening).

``run_case.Strip``
   A rupture that runs along a strip of the width :math:`W`, with the next
   strips at the distance :math:`P` on either side. Where it has passed and
   come to rest, the slip is that of a row of antiplane cracks,

   .. math::

      u(z) = \frac{2 \Delta\tau P}{\pi \mu}
             \operatorname{arcosh} \frac{\cos(\pi z / P)}{\cos(\pi W / (2 P))},

   with the stress drop :math:`\Delta\tau` and :math:`z` from the middle of the
   strip. For each area of the strip that the rupture takes, that releases

   .. math::

      G_0 = \frac{\Delta\tau^2 P^2}{\pi \mu W} \ln \frac{1}{\cos(\pi W / (2 P))},

   and linear slip weakening takes :math:`G_c = (\tau_s - \tau_d) D_c / 2` of it.
   Whatever is left goes into the waves. A rupture can only run on if
   :math:`G_0 > G_c`, however far it has come: there is a smallest width for it,
   which for a single strip is :math:`8 \mu G_c / (\pi \Delta\tau^2)`.

The cases
---------

On ``fault1d``, the cases cover every friction law above, each with an exact
solution of its own, in isotropic and in anisotropic media. Variants of them
hold what a production run does differently from a fault along an axis:

====================================================== =========================================================
Case                                                   What it adds
====================================================== =========================================================
``fault1d-lsw-oblique-*``                              a turned fault (``fault1d-dip60``, ``-dip30``, ``-flat``)
``fault1d-rs-fvw-tp-dip30``                            rate and state with thermal pressurization on it
``fault1d-rs-fvw-tp-equal``                            thermal pressurization with one diffusivity for the heat
                                                       and the fluid
``fault1d-lsw-traction``, ``-traction-*``              the stresses as tractions along the strike and the dip
``fault1d-lsw-unstressed``                             a fault without strength and traction at the start
``fault1d-rs-fvw-tp-warming``, ``-tp-overheated``      a slip rate of the weakening that falls while the shear
                                                       zone warms up, and vanishes in the second case, which
                                                       has the dilatancy and the Prakash-Clifton
                                                       regularization as well
``fault1d-rs-fvw-melting``, ``-tp-melting``            contacts that melt: a friction that falls as the inverse
                                                       of the root of the slip rate, also in a shear zone that
                                                       warms up
``fault1d-*-damping``                                  nonlinear radiation damping: slip weakening, in tilted,
                                                       anelastic and porous media as well, its proxy of thermal
                                                       pressurization, and its Prakash-Clifton regularization
``fault1d-*-rough``                                    the drag of the roughness: slip weakening under a load
                                                       that turns, in an anisotropic medium as well, and fast
                                                       velocity weakening with a drag that reaches its limit
``fault1d-lsw-tp``, ``fault1d-lsw-tp-damping``         slip weakening with thermal pressurization, alone and
                                                       next to the nonlinear radiation damping
``fault1d-lsw-bimaterial-tp``                          the Prakash-Clifton regularization with it
``fault1d-*-regularized``                              the Prakash-Clifton regularization with the other laws: the
                                                       proxy of thermal pressurization, the aging and the slip
                                                       law under a nucleation that takes compression away, and
                                                       the other two with thermal pressurization, also in a
                                                       porous medium
``fault1d-rs-*-dilatancy``                             pores that open in the shear zone: with all laws of rate
                                                       and state, without a flow of the fluid (aging law), with
                                                       one from the rock, and with thermal pressurization
``fault1d-rs-fvw-tp-dilatancy-regularized``            the same with the Prakash-Clifton regularization
``fault1d-rs-*-flow``                                  a shear zone that flows: with all laws of rate and state,
                                                       as a Newtonian fluid (aging law), with a power law, and
                                                       with a limit to the strength (slip law), as well as with
                                                       thermal pressurization and dilatancy
``fault1d-*-opening``                                  a fault that opens and closes again, with each of the
                                                       laws that can: in two media, with a bond that the slip
                                                       and the opening break, and with thermal pressurization,
                                                       dilatancy and flow; in anisotropic media, where the slip
                                                       and the opening act on each other
``fault1d-lsw-opening-forced``, ``-pressure``          a bond that the forced rupture breaks, and a gap whose
                                                       fluid loses its pressure
``fault1d-anisotropic-lsw-regularized``, ``-lsw-tp``,  a slip that changes the normal stress, which the
``-rs-aging-regularized``, ``-rs-aging-dilatancy``,    regularized strength and the pressurized one follow,
``-rs-fvw-tp-dilatancy-flow``                          and with it a shear zone that flows
``fault1d-lsw-lts``, ``fault1d-rs-fvw-tp-lts``,        local time stepping (``fault1d-lts``)
``fault1d-lsw-opening-lts``
``fault1d-lsw-relabel``, ``fault1d-rs-fvw-tp-relabel`` other faces of the cells (``fault1d-relabel``)
``fault1d-viscoelastic-*``                             anelastic media (``fault1d-long``): slip weakening,
                                                       two media with the Prakash-Clifton regularization, rate
                                                       and state with thermal pressurization, an imposed slip
                                                       rate
``fault1d-poroelastic-*``                              porous media (``fault1d-long``), the same, with the
                                                       frequency of Biot within the band of the rupture and a
                                                       pore pressure on the fault, and slip weakening with
                                                       that frequency at 17 kHz (``-stiff``)
``fault1d-poroelastic-*-inflow``, ``-inflow-skin``,    P waves that a pore pressure next to the fault sends
``-inflow-sealed``                                     across it: an open fault between two media, one whose
                                                       core and both of whose media hold back the pore fluid,
                                                       and a sealed one that takes the larger pressure
``fault1d-plastic-*``                                  plasticity without a yield (``fault1d-long``), with
                                                       :math:`T_v` = 1/16 s: slip weakening and rate and state
====================================================== =========================================================

On ``fault2d``, ``fault2d-supershear`` holds a forced supershear front. On
``fault2d-periodic``:

=========================================== ====== ==========================================
Case                                        FL     What it adds
=========================================== ====== ==========================================
``fault2d-antiplane``                       16     a spontaneous antiplane rupture
``fault2d-antiplane-rs-*``                  3-103  the rate-and-state laws
``fault2d-antiplane-rs-fvw-tp``             103    thermal pressurization
``fault2d-antiplane-lsw-bimaterial``        6      the Prakash-Clifton regularization
``fault2d-antiplane-lsw-tpapprox``          1058   the proxy of thermal pressurization
``fault2d-antiplane-lsw-tp``                16     slip weakening with thermal pressurization
``fault2d-antiplane-lsw-healing``           16     instantaneous healing
``fault2d-antiplane-imposed-*``             33, 34 an imposed slip that runs out along y
``fault2d-inplane``                         16     a spontaneous in-plane rupture
``fault2d-inplane-supershear``              16     its transition to supershear
``fault2d-inplane-normal-*``                16     the first one with the normal stress of a
                                                   face as a whole
``fault2d-opening``                         16     an opening that spreads on its own, without
                                                   a slip
``fault2d-opening-closes``                  16     a load that closes the gap again
``fault2d-antiplane-relabel``               16     other faces of the cells
``fault2d-antiplane-surface``               16     a rupture that breaks a free surface
``fault2d-antiplane-cross``                 16     two faults that cross
=========================================== ====== ==========================================

On ``fault3d-strip``, a rupture with linear slip weakening starts all over the
first 200 m of a strip:

=========================== ====== ================= =====================================
Case                        FL     :math:`G_0 / G_c` What it has to do
=========================== ====== ================= =====================================
``fault3d-strip-wide``      16     1.37              run on to the end of the fault
``fault3d-strip-narrow``    16     0.72              stop
=========================== ====== ================= =====================================

These two run in order 4, in double precision and without fused simulations only.

The imposed slip rate FL=35 imposes all of the slip within the sub-step of the
onset: its slip rate, and the field it sends out, depend on the time step and
converge to no function; it has no comparison. A fault between two different
media in plane, where the slip changes the normal stress, has none either: the
spectral method takes one medium on both sides, and on a mesh periodic across
the fault, the second interface between the media, halfway to the next fault,
reflects what arrives there.

What is compared
----------------

The fault receivers report the slip rate, the normal stress and the direction
of the slip at their own position, from the velocities there; the other
quantities come from the Gauss point of the fault nearest to them: the
traction, which takes the friction coefficient and the initial stress of the
Gauss point, the slip and the accumulated slip, the peak slip rate, the
friction coefficient and the state variable, the pore pressure and the
temperature of thermal pressurization, and the rupture time and the dynamic
stress time (see :doc:`fault-output`). On ``fault2d-periodic``, the fault
receivers lie on Gauss points of the fault of the quadrature of order 6, so
that all of this holds at their position; the comparison checks that they do,
for the quadrature of the build, and compares the quantities of the Gauss
points only where they do. Where none of them does, as with Stroud's rules,
whose points depend on the order of the vertices of a face, the thresholds of
those quantities are not applied either. The volume receivers report the
velocity and the stress, and where P waves run through a porous medium also the
filtration velocity and the pore pressure; these two are compared relative to
the receiver where they are largest, as next to nothing of the pore fluid moves
behind a fault that seals.

Each quantity is compared as its largest deviation over time, relative to the
largest value of the exact solution, the events as their deviation relative
to their time. Where the receivers report something else than the physical
quantity, they are compared with what they report: the traction of an imposed
slip rate is that of the Godunov state, i.e. of the welded fault; with thermal
pressurization, the normal stress is the effective one, and the pore pressure
a stress, negative where it pushes the faces apart; in a porous medium, the
normal stress is the one without the pore pressure of the medium. Where slip weakening
heals, the slip rate, the traction and the friction coefficient jump; the time
it heals, where the friction coefficient first rises, is compared as an event,
and the jumps themselves are left out. The jump of the slip rate runs along the
fault faster than shear waves, and sends out a jump of the field, which the
method resolves only over the time the healing takes through a cell; the volume
receivers are compared up to the time the fault first heals. The sides of a fault
that has opened meet at a speed when it closes. The slip rate, the opening rate and
the traction jump then, and send out waves that jump, next to which the method
rings for a while: in these cases, the rates, the tractions, the static frictional
work and the waves are compared by the mean of their deviation over time instead
of its largest value.

The rupture velocity of a fault receiver (``Vr``) is the speed of the front
over its face, from the gradient of the rupture times of the Gauss points of
the face, once all of them have ruptured. It is compared with the speed of a
forced front, and on ``fault2d-periodic`` with the slope of the rupture time of
the spectral method, but where the front is faster than the fastest wave, as
where the rupture nucleates: the fault fails there all at once, and the
gradient of the rupture times is rounding.

On ``fault3d-strip``, the comparison takes from the fault model whether the
rupture has to run on or to stop, and fails if it does the other. Of a rupture that
runs on, it compares the slip at the end of the run with :math:`u(z)`, relative to
:math:`u(0)`, at the receivers that are a width of the strip away from the start and
from the end of the fault (``slip``). Of one that stops, it takes the largest slip of
the receivers that are two widths beyond the start, relative to :math:`u(0)` as well
(``slip-ahead``).

On ``fault1d``, the cases compare the elementwise output as well, on faces
split in four, under the names of the quantities of the receivers prefixed
with ``elementwise-``. It takes its values from the degrees of freedom at the
end of a step, where the receivers take them from the expansion of the step in
time, so that the two are not the same, yet both close to the exact solution.
The energy output (:doc:`energy-output`) is compared there too, prefixed with
``energy-``: the fault slips uniformly over its area :math:`A`, and sends out
the traction :math:`-H V` of the radiation damping of its slip rate :math:`V`,
which the energy output takes, rather than the stress the fault is loaded
with. The potency is :math:`A` times the accumulated slip, the seismic moment
that times the harmonic mean of the shear moduli of the two sides along the
slip, the total frictional work the integral of :math:`A V \cdot H V` over
time, the static frictional work :math:`A V \cdot H u / 2` with the slip
:math:`u`; the kinetic and the strain energy, and the momentum, are those of
the waves within the column, which leave it through its ends. The momentum is
compared relative to the integral of :math:`\rho |v|`, as the momenta of the
two sides cancel where their media are alike.

In media that relax, the traction of the waves is :math:`-\eta V - g * V`,
which the frictional work takes, and the energies of the volume follow from
the propagators of the strain, the strains of the springs of the mechanisms
and the velocity of the pore fluid, which multiply the one of the velocity
(see ``fault1d.Problem.relaxing_fields``): an anelastic medium stores
:math:`2 \mu_r \epsilon^2` in its relaxed stiffness, with the tensor
components :math:`\epsilon` of the shear strain, and :math:`2 \mu_U Y_l
e_l^2` in the spring of each mechanism, whose dashpot dissipates
:math:`4 \omega_l \mu_U Y_l e_l^2` (:doc:`energy-output`); a porous medium
moves the kinetic energy :math:`(\bar\rho v^2 + 2 \rho_f v w + m w^2) / 2`
with the velocity :math:`w` of the fluid relative to the skeleton, and
Darcy's friction dissipates :math:`\nu / \kappa\, w^2`; under plasticity
without a yield, the stress turns into plastic strain at the rate
:math:`\sigma / (2 \mu T_v)`, whose magnitude :math:`\eta` accumulates, and
whose integral :math:`\mu \eta` is the plastic moment. The energies of the
volume are compared until the first front reaches an end of the column: the
outflow planes reflect what has relaxed, which the column holds from then
on.

Thresholds
----------

``tests/verification/cases/thresholds-fault1d.json`` holds a threshold per
case, quantity and key ``case/equations/o<order>/<precision>``. A key without
thresholds passes, and prints the deviations. The thresholds are 1.5 times the
largest deviation over the configurations of the key, rounded up to two digits,
and no less than a millionth for the direction, the peak slip rate and the
momentum, which may deviate by no more than the rounding, and than a billionth
for the others: they catch a change of the numerics, not only a gross error. On ``fault2d-periodic``, the four builds of order 6,
elastic and anisotropic, in double and in single precision, deviated alike when
the thresholds were taken, to a few per cent where the deviations exceed the
rounding; the two builds in double precision, which run these cases, share the
thresholds of the largest deviation among the four. The comparison prints its
deviations in the form of the table with ``--record``, or with
``SEISSOL_RECORD_THRESHOLDS`` set; a change that moves them has to say so in
the thresholds.

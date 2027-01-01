..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _damage:

Damaged material
================

What it is for
--------------

An elastic material carries a wave and is unchanged by it. A damaged material
is changed: the same strain that carries the wave also breaks the rock it
travels through, the broken rock is softer, and the softer rock carries the
next wave differently. The continuum damage-breakage rheology describes that
feedback with two internal variables and a stress that depends on them.

The rheology is not SeisSol's. The damage variable, the strain invariant ratio
the model measures loading by, and the modulus :math:`\gamma_R` that couples the
two are due to Lyakhovsky, Ben-Zion and Agnon (1997, *JGR*, "Distributed damage,
faulting, and friction"); the breakage variable, the granular branch and the
transition between the two come from Lyakhovsky and Ben-Zion (2014, *Pure and
Applied Geophysics*, "A continuum damage-breakage faulting model and
solid-granular transitions"). What is described here is how those equations are
discretized, what the implementation covers, and where it stops.

It is meant for what happens *around* a fault rather than on it -- the
off-fault damage zone, the softening of the medium during rupture, and the
question of how much of an earthquake's energy goes into breaking rock instead
of radiating away. On a fault itself, the friction laws of :doc:`dynamic
rupture <dynamic-rupture>` describe the same physics in a different way; the two
can be run together, with the friction law reading a traction the constitutive
relation forms (see `What is supported`_).

Quantities
----------

The model is written in strain rather than stress, and it adds two scalars, so
a cell carries eleven quantities:

+-------------------------+---------------------+------------------------------------------------+
| Quantity                | Count               | Meaning                                        |
+=========================+=====================+================================================+
| :math:`\epsilon_{ij}`   | 6                   | strain, in Voigt order                         |
+-------------------------+---------------------+------------------------------------------------+
| :math:`v_i`             | 3                   | particle velocity                              |
+-------------------------+---------------------+------------------------------------------------+
| :math:`\alpha`          | 1                   | damage, between 0 and 1                        |
+-------------------------+---------------------+------------------------------------------------+
| :math:`B`               | 1                   | breakage, between 0 and 1                      |
+-------------------------+---------------------+------------------------------------------------+

Strain rather than stress is not a presentational choice. The stress of this
material is a nonlinear function of the state, so it cannot *be* the state: it
has to be evaluated, and the state has to be what it is evaluated from.
:math:`\alpha` measures how much the solid has been damaged, and
:math:`B` how much of it has lost its solid character altogether and
behaves granularly.

The equations
-------------

Write :math:`I_1 = \mathrm{tr}\,\epsilon`, :math:`I_2 = \epsilon : \epsilon`
and :math:`\xi = I_1 / \sqrt{I_2}`. The last is the *strain invariant ratio*
and it is what the model measures the kind of loading by: it is negative in
compression, positive in extension, and bounded by
:math:`\pm\sqrt{3}`.

The stress is a blend of a solid and a granular branch, weighted by the
breakage:

.. math::

   \sigma = (1 - B)\left[
       \left(\lambda_0 I_1 - \gamma_R \alpha \sqrt{I_2}\right)\mathbf{1}
       + \left(2\mu_0 - 2\gamma_R \xi_0 \alpha - \gamma_R \alpha \xi\right)\epsilon
     \right]
     + B\left[
       \left(a_1 \sqrt{I_2} + 2a_2 I_1 + 3a_3 \xi I_1\right)\mathbf{1}
       + \left(2a_0 + a_1 \xi - a_3 \xi^3\right)\epsilon
     \right]

Both branches are gradients of a free energy rather than constitutive laws
written down directly: the solid one of the energy of Lyakhovsky, Ben-Zion and
Agnon (1997), the granular one of :math:`F = P(\xi)\,I_2` with
:math:`P` the cubic in the invariant ratio whose coefficients are
:math:`a_0 \dots a_3`. That is why the factors the :math:`a_i` carry above are
not the ones the polynomial carries -- they are what differentiating puts there.

At :math:`\alpha = 0` and :math:`B = 0` the first branch is Hooke's law with
the Lamé parameters :math:`\lambda_0` and :math:`\mu_0`, which is the check
the implementation is verified against. At :math:`B = 1` with
:math:`a_1 = a_3 = 0` the second is Hooke's law too, with :math:`2\mu = 2a_0`
and :math:`\lambda = 2a_2`, which is the other check. As :math:`\alpha` grows, the shear
modulus degrades through :math:`\gamma_R`, and the coupling term
:math:`\gamma_R \alpha \sqrt{I_2}` makes the stress depend on the *kind* of
loading and not only on its size.

The internal variables follow rate equations. Damage grows where the loading
exceeds the onset ratio :math:`-\xi_0` and heals where it does not, at rates
:math:`C_d` and :math:`C_h`, until a point has no damage left; breakage grows
out of damage once :math:`\alpha` approaches a critical value
:math:`\alpha_{cr}`, with :math:`\beta_\alpha` setting how sharp that
transition is. With the drive :math:`D = \gamma_R (1 - B)\, I_2\, (\xi + \xi_0)`,

.. math::

   \partial_t \alpha =
   \begin{cases}
     C_d\, D & \text{where it grows,} \\
     C_h \min(D, 0) & \text{elsewhere, where } \alpha > 0, \\
     0 & \text{otherwise,}
   \end{cases}
   \qquad
   \partial_t B =
   \begin{cases}
     C_B\, D \,/\, \left(1 + e^{(\alpha_{cr} - \alpha)/\beta_\alpha}\right)
       & \text{where it grows,} \\
     0 & \text{otherwise,}
   \end{cases}

and a point grows where :math:`\xi + \xi_0 > 0` until its cell reaches the bound of
the damage or a breakage of one (see :ref:`damage-saturation`). Both are sources
rather than fluxes: they do not propagate, they are made where the strain is.
:math:`\gamma_R` is part of the drive, which is why the three rates
:math:`C_d`, :math:`C_h` and :math:`C_B` are given per pascal and second.

The onset enters as :math:`\xi + \xi_0`, so ``xi0`` is the onset ratio
negated. In the notation of Lyakhovsky, Ben-Zion and Agnon (1997) the onset
ratio is negative; their :math:`-0.8` is ``xi0 = 0.8`` here. With a positive
``xi0`` the damage softens the shear modulus of the solid branch,
:math:`2\mu_0 - \gamma_R \alpha (2\xi_0 + \xi)`, wherever
:math:`\xi > -2\xi_0`.

Momentum and the strain rate are as usual --
:math:`\rho \partial_t v = \nabla \cdot \sigma` and
:math:`\partial_t \epsilon = \tfrac{1}{2}(\nabla v + \nabla v^{T})` -- so
what makes the system nonlinear is entirely the constitutive relation and the
two sources.

.. _damage-saturation:

Where the damage stops growing
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The damage saturates at the critical value :math:`\alpha_{cr}` rather than at one.
One is where the variable runs out of room; the critical damage is where the solid
branch stops describing anything, and it is the smaller of the two. Past it the
tangent of the stress need no longer be positive, and a medium there carries no
waves -- a uniform state then grows roundoff at a rate that does not depend on
the timestep, because what it has lost is well-posedness rather than accuracy.
For a mild :math:`\gamma_R` the critical damage is one and the two bounds
coincide.

The critical damage depends on the direction of the strain alone:

.. math::

   \alpha_{cr} = \min\left(\alpha_1,\ \frac{2\mu_0}{\gamma_R (\xi + 2\xi_0)},\ 1\right),

where the second is the damage at which the shear modulus of the solid branch
vanishes, and :math:`\alpha_1` is the smaller root of

.. math::

   g^2 \left(3\xi^2 - 3 + 6\xi_0\xi + 4\xi_0^2\right) \alpha^2
   - g \left((8 + 6\ell)\,\xi_0 + \ell\,\xi^3 + 6\xi\right) \alpha
   + 4 + 6\ell = 0,
   \qquad g = \gamma_R / \mu_0,\quad \ell = \lambda_0 / \mu_0,

the damage at which the energy of the solid branch stops being convex in the
plane of :math:`\mathbf{1}` and :math:`\epsilon` -- its Hessian there has the
determinant :math:`\mu_0^2 (3 - \xi^2)` times the left-hand side. A candidate
that is not positive stands in as one.

The direction that bears the least damage is the isotropic extension,
:math:`\xi = \sqrt{3}`. There, the shear modulus of the solid branch vanishes at
the first, and the bulk modulus at the second of

.. math::

   \frac{2\mu_0}{\gamma_R (\sqrt{3} + 2\xi_0)}
   \qquad \text{and} \qquad
   \frac{3\lambda_0 + 2\mu_0}{2 \gamma_R (\sqrt{3} + \xi_0)},

and :math:`\alpha_{cr}` is the smaller of the two, or one. For rock, that is the
first: the second is smaller only for a :math:`\lambda_0` below some
:math:`0.4\,\mu_0`. So with

.. math::

   \gamma_R \leq \frac{2\mu_0}{\sqrt{3} + 2\xi_0},

which is :math:`0.6\,\mu_0` for :math:`\xi_0 = 0.8`, the critical damage is one in
every direction, and the solid branch carries waves however the strain turns.
With a larger modulus the direction matters. For :math:`\lambda_0 = \mu_0` and
:math:`\xi_0 = 0.8`, the solid branch bears a :math:`\gamma_R \alpha / \mu_0` of
1.16 at the onset, 0.86 at :math:`\xi = 0` and 0.60 in isotropic extension. A
rupture turns the strain next to its fault within a fraction of a second, so
that a cell which has saturated before may have a damage above the critical one
of the new direction. Its velocities grow until they overflow. A smaller modulus
avoids that, and so does a bound that holds for every direction.

``damagesaturation`` chooses the bound of the damage:

``critical``, the default
    The critical damage of the momentary strain at the point. It moves with the
    strain: a point grows on where it rises, and keeps its damage where it falls.
    So a strain that turns can leave a cell past it, as above.

``convex``
    The smallest critical damage of all directions, the one of the isotropic
    extension, which is a number of the material. The solid branch carries waves
    below it, however the strain turns. A rock that is sheared or compressed
    stops at less damage than it would bear at that moment.

``one``
    One, which is where the implementation of Niu et al. stopped the sources. The
    damage then runs past :math:`\alpha_{cr}`, and the breakage that grows out of
    it there, at the rate the sigmoid gives past its midpoint, is what keeps the
    blend of the two branches carrying waves. That holds where the breakage is
    quick against the damage, as with :math:`C_B = 100\, C_d`; where it is slow,
    the damage passes the critical damage long before the breakage takes over, and
    the run loses well-posedness as above. Under the other two, the breakage stops
    with the damage: a cell that saturates keeps the breakage it has.

With a modulus that is mild in the sense above, the three are the same.

``damagestop`` chooses what stops there:

``cell``, the default
    The whole cell, as soon as the largest damage at its nodes has reached the
    bound of a point, or the largest breakage one. A single point past the
    critical damage is enough to lose the well-posedness, and the damage of the
    points does not grow by itself: the cell carries polynomials, so what grows at
    one of its nodes moves the damage at the others along, those that have reached
    the bound included. (The mean of the cell would be no measure either. The
    damage varies inside a cell next to a fault or at the front of a wave, and the
    mean is far below the bound when the first point passes it.) The price is the
    growth of the points that are not there yet: the cell keeps the distribution
    that it has when its first point arrives. Where the damage varies strongly,
    as next to a fault, neighboring cells therefore end with different means, and a
    finer mesh, whose cells vary less, ends with more damage.

``point``
    Every node on its own, exactly at its bound. As no polynomial follows a field
    that has stopped at some nodes and grows at others, every node keeps its own
    damage and breakage next to the polynomials, and the stress in the step is
    that of the nodes. The polynomials are the projection of the damage at the
    nodes, drawn towards the mean of the cell by as much as it takes for them to
    stay between zero and the bound at every node. They are what a cell shows to
    everything else: the outputs, the energies and the faults. Between the nodes,
    they can still pass the bound, by up to a fifth at order 3.

``limiter``
    Every node on its own as well, but the cell keeps only the limited polynomials.
    What the limiter takes off the nodes at the bound grows again in the next
    step, while what it adds to the others stays there. So in a cell that is loaded
    in a part of it only, the damage fills up the other part with time.

``point`` and ``limiter`` take two more numbers for every node of a cell, which is
about 1 KB per cell at order 4 in double precision, and some ten percent more time
for the step of a damaged cell.

A node that stops on its own needs a bound that does not move with its strain.
Under ``critical``, the nodes of a cell follow their bound, each at its own time,
and even a uniform state at rest does not stay uniform: its velocities grow, slowly
but without end. The program therefore takes ``point`` and ``limiter`` with
``convex`` or ``one`` only.

Material parameters
-------------------

Per cell, from the :ref:`easi <easi>` material file:

+------------------------------------------+---------------------+------------------------+-------------------------+
| Parameter                                | SeisSol name        | Abbreviation           | Unit                    |
+==========================================+=====================+========================+=========================+
| Density                                  | ``rho``             | :math:`\rho`           | :math:`kg \cdot m^{-3}` |
+------------------------------------------+---------------------+------------------------+-------------------------+
| :math:`1^{st}` Lamé parameter, undamaged | ``lambda0``         | :math:`\lambda_0`      | :math:`Pa`              |
+------------------------------------------+---------------------+------------------------+-------------------------+
| :math:`2^{nd}` Lamé parameter, undamaged | ``mu0``             | :math:`\mu_0`          | :math:`Pa`              |
+------------------------------------------+---------------------+------------------------+-------------------------+
| Damage modulus                           | ``gammaR``          | :math:`\gamma_R`       | :math:`Pa`              |
+------------------------------------------+---------------------+------------------------+-------------------------+
| Negated onset strain invariant ratio     | ``xi0``             | :math:`\xi_0`          |                         |
+------------------------------------------+---------------------+------------------------+-------------------------+
| Damage rate                              | ``Cd``              | :math:`C_d`            | :math:`Pa^{-1}s^{-1}`   |
+------------------------------------------+---------------------+------------------------+-------------------------+
| Initial strain                           | ``eps_xx0`` ...     | :math:`\epsilon^0_{ij}`|                         |
|                                          | ``eps_xz0``         |                        |                         |
+------------------------------------------+---------------------+------------------------+-------------------------+

The initial strain is the background state the constitutive relation is
evaluated at: the cell's strain is added to it before the stress is formed, so
the simulated strain is a perturbation of a pre-stressed medium. The six
components are named in Voigt order, as elsewhere.

Per model, from the ``[equations]`` section of the :ref:`parameter file
<parameter-file>`:

+------------------------------------------+----------------------+------------------------+------------------+
| Parameter                                | SeisSol name         | Abbreviation           | Default          |
+==========================================+======================+========================+==================+
| Breakage rate                            | ``breakagerate``     | :math:`C_B`            | :math:`0`        |
+------------------------------------------+----------------------+------------------------+------------------+
| Healing rate                             | ``healingrate``      | :math:`C_h`            | :math:`0`        |
+------------------------------------------+----------------------+------------------------+------------------+
| Width of the damage-breakage transition  | ``betaalpha``        | :math:`\beta_\alpha`   | :math:`1`        |
+------------------------------------------+----------------------+------------------------+------------------+
| Granular branch coefficients             | ``ab0`` ... ``ab3``  | :math:`a_0 \dots a_3`  | :math:`0`        |
+------------------------------------------+----------------------+------------------------+------------------+
| Boundaries hold the background stress    | ``heldbackground``   |                        | :math:`0`        |
+------------------------------------------+----------------------+------------------------+------------------+
| Bound of the damage                      | ``damagesaturation`` |                        | ``critical``     |
+------------------------------------------+----------------------+------------------------+------------------+
| What stops growing there                 | ``damagestop``       |                        | ``cell``         |
+------------------------------------------+----------------------+------------------------+------------------+

The defaults reproduce a run with damage but without breakage or healing,
which is the configuration the model is usually first compared against. Such a
run has a definite end: the damage grows to the critical damage of the cell's
strain direction and stops there, because there is no breakage to take over. The
last two are described in :ref:`damage-saturation`.

``betaalpha`` divides and must be positive; the two rates must not be
negative. A positive breakage rate with every granular coefficient at zero is
warned about: a cell that has broken all the way then has no moduli at all, so
it carries no stress and no waves, and nothing later in a run says so. All
three are checked when the parameter file is read.

``heldbackground`` decides what a boundary does to the background stress of the
initial strain, :math:`\sigma^0 = \lambda_0 \operatorname{tr}(\epsilon^0)
\delta + 2 \mu_0 \epsilon^0` of the undamaged material. Off, a free surface
frees the total stress: a background with a traction on the surface, such as a
uniform one whose vertical normal stress is not zero, is then not at rest
there, and the surface releases it as waves from the first timestep on, and so
does an absorbing boundary, or a plane of symmetry with a background that shears
along it. On (``heldbackground = 1``), the stress a cell
transports is its perturbation of :math:`\sigma^0`: a free surface frees the
perturbation, the background stays there as if an outer load held it, and a
fault takes it as its initial stress, on top of the one of its fault file
(which then carries none of the background). That is how the implementation
of Niu et al. treated its boundaries, which applied the flux to the perturbation
alone. The two agree wherever :math:`\sigma^0` is at rest anyway, the interior
of a medium in equilibrium included; they differ where the damage reaches a
held boundary, which holds the undamaged :math:`\sigma^0` rather than the
softened stress of the damaged background. The energy output puts the
background back into the stored energies, and the work of a fault is the one of
its traction without the background either way, as the work of a fault leaves
out its initial stress.

How it is solved
----------------

The material is built with the ``nonlinearck`` solver, which differs from the
linear ADER-DG scheme in three ways a user may notice.

**The stress is evaluated, not transported as a state variable.** Within a
timestep the predictor samples the cell at a set of time nodes, evaluates the
constitutive relation and the two sources at each of them, and integrates. The
time rule includes both endpoints of the step, so the internal variables march
from the start of the step to its end without a gap.

**In space, the build decides where.** At every time node the step reads the
state at the points of a quadrature rule of the tetrahedron, evaluates the
constitutive relation and the two sources there, and projects the result back
onto the basis with the weights of the rule; the stress of an instant, which
the fault output and the energy output ask a cell for, is formed the same way.
Both rules ``DAMAGE_POINTS`` offers are fully symmetric, with positive weights
and every point inside the cell. ``DAMAGE_POINTS=sq3``, the default, integrates
the product of three basis functions exactly: degree :math:`3(N-1)` for a
scheme of order :math:`N`, and at least :math:`2N+1`, with 59 points at order 4
and 213 at order 6. The source of the damage is of second order in the strain,
which against a basis function is degree :math:`3(N-1)`, so its quadratic part
projects exactly. ``DAMAGE_POINTS=sq`` integrates the product of two basis
functions exactly, degree :math:`2(N-1)`, with 24 and 79 points; it projects
exactly where the stress is linear in the state -- in the elastic limit -- and
the mean of the source over the cell, but not its higher modes. Measured at
order 4 with the plane wave of SeisSol through a periodic cube of :math:`n^3`
hexahedra cut into six tetrahedra each (two shear waves, the damage growing
wherever the rock is strained, up to 0.16 within the run), against ``sq3`` at
:math:`n = 16`: the strains and the velocities at four receivers are as
accurate with either rule, the damage there two to three times as accurate with
``sq3`` (1.2 against 2.6 percent at :math:`n = 8`, 0.29 against 0.87 percent at
:math:`n = 12`). A run with ``sq`` takes two thirds of the time of one with
``sq3``. The initial state and the error norms are computed at the points of
the conical-product rule either way.

**A cell hands its neighbors more than its state.** What crosses a face is
the integrated state, the integrated stress, and two scalars from which the
dissipation of the numerical flux is scaled. The stress of a cell is a
question about that cell's material and its damage, so the cell answers it --
a neighbor never rebuilds it.

**The numerical flux carries a state-dependent speed.** All fluxes of the
parameter file are available, as for any other material (see
:ref:`numerical_flux`), and their dissipation is scaled by the larger of the two
sides' wave speeds. Those speeds follow the damage: a softened cell carries
slower waves and gets a smaller correction. The speed is accumulated over the
step rather than taken at an instant, so it is well defined for a neighbor
reading a part of the step.

The compressional speed is a bound on the fastest wave the tangent of the
stress carries, and not the speed of its isotropic part alone. In a direction
:math:`e` along an eigenvector of the strain direction :math:`n`, with
:math:`a = e \cdot n e`, the acoustic tensor has the eigenvalue

.. math::

   \rho c^2 = \lambda + 2\mu + X \left(2a - \xi a^2\right),

and twice :math:`\mu`, with :math:`\lambda` and :math:`\mu` the isotropic pair
of the blended tangent and :math:`X` the weight of its mixed group,
:math:`-\gamma_R \alpha` on the solid branch. Over the strain directions of one
ratio :math:`\xi` the fastest wave is one of these. The bound takes the largest
of the first over the values :math:`a` can have for that ratio,
:math:`[(\xi - r)/3, (\xi + r)/3]` with :math:`r = \sqrt{2(3 - \xi^2)}`, and
never less than :math:`\mu`. For an undamaged solid :math:`X` is zero and the
bound is the isotropic pair; for a shear strain at a damage of one half and
:math:`\gamma_R = \mu_0`, the isotropic pair alone is about a quarter below the
fastest :math:`\rho c^2`.

The Godunov flux dissipates with the absolute value of the flux Jacobian of the
face normal. For a system whose state is a strain that is

.. math::

   |A| = \mathrm{diag}\!\left(S\,\Gamma^{-1/2}\,T,\ \Gamma^{1/2}\right),

with :math:`\Gamma` the acoustic tensor of the face normal, :math:`T` the map
from a strain to the traction it carries over the density, and :math:`S` the
lift of a vector back onto a strain. Written that way the strain rows read the
*transported stress* rather than the cell's own strain, so no material crosses
a face here either, and the form is positive semi-definite for the energy of
the system whatever pair of speeds it is given -- which is what keeps it sound
once the damage has made the tangent anisotropic. The shares of the damping
(``fluxdamping``) weigh its parts: those of the normal jumps the part of the
compressional waves, those of the tangential jumps the part of the shear waves,
each with one share for the velocity and one for the traction. A face at a
boundary takes the Rusanov flux where ``numflux`` asks for it, and the Godunov
flux with any other, as a boundary needs the full damping to hold its condition.

At a face between two materials, the damping has the weights that the Godunov
flux between the two undamaged materials gives it: with the impedances
:math:`Z = \rho c` of a wave family on the two sides, a jump of the traction adds
:math:`[\sigma] / (Z^+ + Z^-)` to the velocity at the face, and a jump of the
velocity :math:`Z^+ Z^- / (Z^+ + Z^-) [v]` to the traction. Both cells so find the
same traction and the same velocity there, without which the scheme gains energy
at a contrast.

The Rusanov flux damps the jumps of the strain and of the velocity instead, all
of them with the speed of the P waves. Where the moduli jump, the exact strain does
so as well, so that this damping would send a wave off a stress at rest, and feed
others that grow. Between two materials, the flux therefore has the form of the
Godunov flux above, and on top comes what the Rusanov flux of a material damps
beyond its Godunov flux: for the shear waves, :math:`(c_p - c_s) / (2 \mu)` times
the jump of the shear traction to the velocity at the face, and :math:`\rho (c_p -
c_s) / 2` times that of the tangential velocity to the traction, each from the side
where it is smaller. Both cells find the same state at the face here as well.
The strain in the plane of the face, which does not jump in the exact solution,
is damped as within a material, but with the same stress on both sides, the smaller
one of the two. The flux so takes energy out of any jump between any two materials,
and becomes the one within a material as the contrast vanishes. It keeps the normal
traction of a fault from drifting where the material varies from cell to cell, as it
does where it is uniform. A flux that has a part of the Rusanov flux (``'mixed'`` with
``fluxrpart``, ``'godunov-shearcentered'``) takes this part in the same form.

**An outflow face absorbs.** It takes the state at rest as the other side of its
flux, as any face without a neighbour reads it, so what reaches it leaves through
the dissipation of the flux, as at the absorbing boundary of a linear medium; with
the background held (``heldbackground``), the state at rest is the background.
The cell's own state on both sides instead would dissipate nothing, and a scheme
of order 6 grows from such a face.

The timestep is bounded by the stiffest state the cell can reach, over both
branches of the constitutive law and over :math:`\alpha \in [0, 1]`. A run does
not have to be restarted when a cell softens, and a granular branch stiffer
than the solid one is accounted for rather than run past.

What is supported
-----------------

+-------------------------------------------+--------------------------------------------------+
| Boundary conditions                       | regular, periodic, outflow (absorbing), free     |
|                                           | surface, walls and planes of symmetry (see       |
|                                           | :ref:`boundary_damaged_solids`)                  |
+-------------------------------------------+--------------------------------------------------+
| Sponge (see :doc:`sponge`)                | yes; it takes the waves, not the damage          |
+-------------------------------------------+--------------------------------------------------+
| Local time stepping                       | yes, and as accurate as for a linear material    |
+-------------------------------------------+--------------------------------------------------+
| GPU                                       | yes                                              |
+-------------------------------------------+--------------------------------------------------+
| Single precision                          | yes, on the host and on the GPU                  |
+-------------------------------------------+--------------------------------------------------+
| Fused simulations                         | no; a build with them stops at the configuration |
+-------------------------------------------+--------------------------------------------------+
| Dynamic rupture                           | yes; the impedance of a point of the fault is a  |
|                                           | matrix, formed from the state there in every     |
|                                           | timestep (see below)                             |
+-------------------------------------------+--------------------------------------------------+
| Plasticity                                | no -- the rheology already carries the           |
|                                           | inelastic part                                   |
+-------------------------------------------+--------------------------------------------------+
| Energy output                             | momenta, kinetic and free energy, the energy the |
|                                           | strain would store undamaged and the energy the  |
|                                           | damage released (its onset and its root part),   |
|                                           | mean damage and breakage, and those of the       |
|                                           | faults (frictional and static work, seismic      |
|                                           | moment)                                          |
+-------------------------------------------+--------------------------------------------------+
| Receivers, wavefield and surface output   | as for any other material                        |
+-------------------------------------------+--------------------------------------------------+
| Point sources                             | yes; a moment acts as the strain that goes with  |
|                                           | it in the undamaged solid (see below)            |
+-------------------------------------------+--------------------------------------------------+
| Other configurations in the build         | possible, none needed (e.g.                      |
|                                           | ``CONFIGS=damage-o4-f64``); a damaged cell can   |
|                                           | meet a cell of any other material, and of        |
|                                           | another order or precision (see below)           |
+-------------------------------------------+--------------------------------------------------+
| A material that varies inside a cell      | yes, with ``MATERIAL_NODAL``, except for the     |
|                                           | density (see below)                              |
+-------------------------------------------+--------------------------------------------------+
| Curved cells                              | yes, with ``CURVILINEAR``, faults included (see  |
|                                           | below)                                           |
+-------------------------------------------+--------------------------------------------------+

Seven of those entries deserve their reason.

*Dynamic rupture* needs a mechanical traction at the fault, and here the
traction is derived from the state rather than being part of it: the
constitutive relation is evaluated on the fault's quadrature points and the
friction laws read the result. The impedance a node scales its Riemann problem
with is a matrix and not four scalars, because the tangent of this stress is not
isotropic -- the normal mode couples to the shear modes and the two shear modes
to each other -- and it belongs to a point and an instant rather than to the
face. It is formed from the tangent of the blended stress, with the damage and
the breakage of the node. The friction laws and the fault output solve with that
same matrix, as they do on an anisotropic face: the slip need not run along the
traction that drives it, and it moves the normal traction as it goes. The
frictional work in the energy output weighs the tractions of the two sides with
it as well. In the elastic limit the matrix is the isotropic one of the face,
and the rupture reproduces the linear elastic one on the same mesh and with the
same clustering to better than 0.2 percent in rupture time, peak slip rate and
final slip. A rupture through a solid that it damages comes out the same bit for
bit on one rank and on four, with linear slip weakening
(``bitwise-damage-rupture-mpi4``) as well as with a friction that has a memory
of its own, rate and state with thermal pressurization
(``bitwise-damage-rupture-rs-fvw-tp-mpi4``).

A scenario that states the fault background twice will count it twice. The
friction law compares the fault file's initial stress plus the interpolated
traction against the strength, and an initial strain in the material already
contributes to the second of those. Either the fault file or the material may
carry the background, not both.

*Point sources* are forces, which act as in any other material, and moments, among them those
of a slip (see :doc:`point-source-older-implementation`). A moment :math:`M` raises the stress of
a linear material. A damaged cell keeps its strain, so there it raises that, by the strain that
goes with the moment in the undamaged solid,

.. math::

   \frac{1}{2 \mu_0} \left(M - \frac{\lambda_0}{3 \lambda_0 + 2 \mu_0}
   \operatorname{tr}(M)\, I\right),

whatever its damage is by then. As long as the solid is undamaged, it radiates what an elastic
one of its moduli does (``source-damage-periodic162``).

*Local time stepping* works by reconstructing a part of a neighbor's step.
For the state that is the usual Taylor sum; for the stress it is a second
expansion, projected onto a Legendre basis in time and stored alongside. What
that reconstruction costs is the same as for a linear material: on a graded
periodic box the difference between a run with global time stepping and one at
a cluster ratio of two agrees with the linear solver's own difference to within
ten percent, and both fall at first order in the timestep. The second expansion
is therefore not what limits it -- the clustered scheme is, for either
material. One thing a linear material keeps and a damaged one does not: the
momentum across a face between two clusters, to rounding. Each cell scales the
dissipation of its flux with a bound of the wave speeds over a step, the one
with the larger step with the larger of the two bounds that its neighbor had
meanwhile. So the two hand each other the same only up to the change of these
bounds from one step to the next times the jump at the face: in
``patchwork-balance-lts-*`` (see :doc:`verification-suite`), some 1e-8 of the
momentum within 128 steps, and 3e-7 with a point source in every cell, around
which the jumps are larger. With one step for all cells it is kept to rounding,
and so it is as long as the solid is undamaged, whose wave speeds do not depend
on its strain.

*Other materials* can surround a damaged region, so that only the cells that
need the rheology pay for it (a damaged cell costs several times an elastic
one). A mesh group computes in a damaged configuration with ``ConfigMap`` (see
:ref:`several_configurations`), e.g. the damage zone around a fault in an
elastic medium, in water or in a porous one. At a face between the two, each side
reads the traction and the velocity of the other, and both take the Godunov flux
between the two materials, with the impedances of the undamaged damaged solid (see
:doc:`interface-flux`). As long as the solid is undamaged at the face, that is the
exact flux of its waves; the boundary of the region should therefore lie where the
damage does not reach. The two sides apply the same flux whatever the damage does,
so none of them gains energy from the face. The stress of a damaged cell is the total
one, the background of its initial strain included, while the other materials carry
the perturbation of a background: the face takes the background stress of the damaged
solid off for its neighbor, at each of its points, and puts it back for the damaged
cell. So a pre-stressed damaged solid stays at rest next to any other medium, also
where its material and its background stress vary inside its cells
(``damage-rest-beside-*``, below 1e-12 m/s for a background of 40 MPa). Two damaged
configurations of different orders or precisions exchange all that a damaged cell
transports, and their faces are the ones of one damaged solid.

A fault can lie between a damaged solid and another one too (see
:ref:`fault_between_configurations`). It solves its friction law in the configuration
of the other solid, with the undamaged moduli of the damaged one in the impedance of
that side. What the friction law sees of the damaged side is its velocity and its
traction without the background of its initial strain; that background joins the
initial stress of the fault instead, at every point of the fault and whatever
``heldbackground`` is, on top of the stress of the fault file. So the rule above holds
here as well: either the fault file or the material carries the background, not both.
The change that the friction law makes to the traction and the velocity goes back to
the damaged cell. As at a face without a fault, both sides take the same traction
whatever the damage does, while the split of the waves into those that leave the fault
and those that arrive is the exact one where the solid is undamaged at the fault.

*A material that varies inside a cell* computes in the companion
``<name>-nodal`` of a build with ``MATERIAL_NODAL`` (see
:doc:`build-parameters`). Its cells sample the material at the points of
``DAMAGE_POINTS``, where the step evaluates the stress and the two sources, and
read every parameter and the initial strain there. The derivative recursion of
the predictor applies the tangent of each point as well -- at the mean of the
state of the cell, as a cell of the configuration takes it, with the material of
the point -- in the conservative form: it forms the stress of a derivative at the
points, projects it and takes its divergence. A tangent of the cell applied to
the gradient of the strain would leave out the gradient of the moduli, and the
scheme would fall to first order. The verification case ``damage-varying``, a
plane wave through a pre-strained solid whose moduli vary by a quarter inside
its cells, converges at the order of the scheme: at order 4, to 1.2e-3, 9.2e-5
and 4.7e-6 of its amplitude on 6, 12 and 24 cells along the wave, at order 6 to
2.8e-5 and 6.9e-7 on 6 and 12; with the material of the cell instead, the
pre-stress jumps from cell to cell and drives waves of 3400 and 200 times the
amplitude of the case on 6 and 24 cells. A fault
forms the impedance of each of its points with the material of the two sides
there, and the faces scale their dissipation with the bounds of the points of
their cells. The density is the
one of the cell, the mean of its samples: a density that varies inside a cell
would weigh the momentum equation the way a weight-adjusted cell of a linear
material does (see :doc:`weight-adjusted-cells`), which is not done here. The
energy output takes the moduli and the initial strain of each point as well (see
below). Where the material does not vary, the companion computes what its
configuration does, to rounding.

*Curved cells* compute in the companion ``<name>-curved`` of a build with
``CURVILINEAR`` (see :doc:`curvilinear-elements`), which samples the material as
the one of ``MATERIAL_NODAL`` does. The metric of a curved cell varies inside it,
so the cell carries it at the points of ``DAMAGE_POINTS``: the recursion of the
predictor takes the derivative of each reference direction there and turns it
into the derivative of each physical direction with the inverse Jacobian of the
point, and the volume term integrates the flux against the gradient of the test
functions with the cofactor of the map there, in the weak form as on a
straight-sided cell. The cell is tested with the basis and weighed with its
Jacobian determinant :math:`J`: what its volume term and its faces lift is read
at the same points, multiplied by :math:`1/J` there and projected back, the
inverse of the weighted mass matrix applied as :math:`M^{-1} M_{1/J} M^{-1}`, as
a curved cell of a linear medium applies it. A face takes its flux at the points
of the rule it is integrated with, with its normal and its surface Jacobian
there: half of the flux of the normal applied to the two sides, and the
dissipation that the flux of the run forms from that normal; at a
free surface the other side is the own trace with the traction of its strain and
of its stress negated in the frame of the point, and at a wall it has the velocity
negated along the directions in which the wall holds the solid. The flux is linear in what a cell
transports, so the split of the volume term that the linear media need on a
curved cell is not needed here. A uniform pre-strain whose background stress a
periodic box of curved cells carries in full stays at rest to 7e-15 m/s
(``damage-rest-curved``): the volume term and the faces of a cell take a uniform
stress off where the rules integrate the divergence theorem of the cell exactly,
which they do for cells of the second order. A body that turns as a whole keeps
its strain only from order 5 on (``turning-*``, see :doc:`verification-suite`):
its velocity has the second degree in the coordinates of the reference cell, as
the normal of a face has, so the points of a face need a rule of the degree
:math:`O + 3`, and theirs has :math:`2 (O - 1)`. Over the 20 steps of the case,
the strain changes by 3.3e-4 of the velocity over the wave speed at order 3 and
by 3.8e-6 at order 4. (A linear medium takes the strong form, which leaves a
rotation alone from order 3 on.) On the periodic cube of :math:`n^3` hexahedra
cut into six tetrahedra each, its nodes moved by up to 3 of its 100 (the curved
meshes of ``tests/verification/minimesh.py``), the plane wave of
``damage-anisotropy-30`` converges at the order of the scheme: at order 4 its
strain at three receivers deviates from the exact wave by 3.9e-3, 5.2e-4
and 3.7e-5 of its amplitude for :math:`n` = 3, 6 and 12, against 5.6e-3,
4.3e-4 and 7.3e-5 on the straight-sided cube. A straight-sided cell of the
companion computes what a cell of its configuration does, to rounding, at about
2.3 times the operations per step. On a GPU, its largest kernel takes 92 KiB of
shared memory for a cell of order 6 in double precision, where an RTX 3080 or an
A5000 has 99 KiB. At order 7, the volume term needs 151 KiB, so that a build for
such a GPU stops at the generation of its kernels; those of straight-sided cells,
also of a material that varies inside them, fit.

A fault face of the companion is taken at the points of its rule as well. Each
point has the frame of the face there -- the normal of the map of the face, and
the first tangent of the fault turned into the plane of that normal -- into which
the face rotates what the two sides transport, in which the friction solves and
the initial stress and a held background are given, and out of which it lifts the
flux of the imposed state, scaled with its surface Jacobian and without the
:math:`1/J` that the cell applies with the rest of what its faces lift. A plane
face has the frame of the fault at every point, so a straight-sided cell of the
companion computes its rupture as the configuration does, to rounding (2e-11 of
the slip rate and the stresses of ``damage-fault1d-background-*``). On a mesh
whose fault bends with its cells, a locked fault in a uniform stress that the
cells carry in full stays at rest to 8e-15 m/s (``damage-fault-locked-curved``,
on a box without a boundary), and the rupture of ``damage-fault1d-background``
comes out the same, to 1e-13, with the background in the fault file and with the
background held (``identity-damage-fault1d-background-curved``, on
``fault1d-curved``). An on-fault receiver on a curved face reads the impedance of
the quadrature point next to it, which is given in the frame of that point.

*The stored energy* is taken of what a cell transports. Both branches of the
free energy are homogeneous of degree two in the strain, so the free energy is
half the stress contracted with the total strain,
:math:`F = \tfrac12 \int \sigma : (\epsilon + \epsilon^0)`, and with the stress
the cell transports that is exact in the basis of the element. What the same
strain would store undamaged is
:math:`U_0 = \int \tfrac{\lambda_0}{2} I_1^2 + \mu_0 I_2`, and
:math:`U_0 - F` is what the damage has released. Of that, the onset part
:math:`\gamma_R \xi_0 \int \alpha I_2` is integrated with the damage as a
weight, through a trilinear moment of the basis, so it is exact and not a cell
mean. The rest is the root part: :math:`\gamma_R \int \alpha I_1 \sqrt{I_2}`
where there is no breakage, and where there is, also whatever the granular
branch makes of the difference. A cell whose material varies inside it, and a
curved one, sum the same energies over the points of a quadrature instead, each
point with the moduli, the initial strain and the Jacobian determinant there.
The points integrate the product of two fields exactly, and the trilinear moment
up to order 4. The columns are ``damage_kinetic_energy``,
``damage_free_energy``, ``damage_undamaged_energy``,
``damage_released_energy``, ``damage_released_onset_energy`` and
``damage_released_root_energy``, beside the momenta, ``mean_damage`` and
``mean_breakage``.

Numerical notes
---------------

At :math:`I_2 = 0` -- an undeformed cell -- the ratio :math:`\xi` is
:math:`0/0`. The implementation puts a floor under :math:`I_2` that is tied to
the working precision, and sets :math:`\xi` to zero below it. An undamaged,
undeformed cell therefore behaves exactly elastically rather than producing a
NaN, which matters because it is the initial state of most runs.

The strain invariant ratio is bounded by :math:`\pm\sqrt{3}` for any strain,
and the wave-speed bound the timestep uses is taken over that range, over
:math:`\alpha \in [0, 1]`, and over both branches of the constitutive law. If a
run reports a strain invariant ratio outside those bounds, the state has left
the model's range of validity, not merely its range of accuracy.

The bound is a bound on the tangent, and a tangent is not always positive. The
critical damage the growth saturates at caps against the damage at which the
effective shear modulus vanishes, which keeps that modulus positive; the
compressional family can reach zero earlier for a strain direction that cap does
not look at. At :math:`\gamma_R = 6\times 10^{10}` and :math:`\xi = 0` it does so
at :math:`\alpha \approx 0.46`, above the critical damage that binds there. A
uniform state that will not stay uniform, at a rate independent of the timestep,
is what leaving that range looks like from the outside.

The two variables grow explicitly in time, by their rate at the state of the
moment, and the bound only decides whether they go on. So a damage that grows by
a tenth within one timestep can pass the bound by as much. That takes a rate far
beyond those of rock, but the timestep does not know of it: such a run needs a
smaller one than its CFL number gives. (With ``damagestop = point`` or
``limiter``, a node takes no more in a step than it has room for, and ends at the
bound itself.)

Single precision holds the moduli, of order :math:`10^{10}`, and their squares,
but not their cubes. Two places would form those in the moduli themselves: the
quadratic whose smaller root is the critical damage, with a discriminant of
order :math:`10^{44}`, and the admittance of a fault node, whose invariants
reach the product of three eigenvalues of :math:`\rho` times a modulus, of
order :math:`10^{42}`. Both are computed relative to a modulus instead -- the
quadratic in :math:`\gamma_R / \mu_0` and :math:`\lambda_0 / \mu_0`, the
admittance on the matrix divided by the mean of its eigenvalues -- which leaves
every root where it is and keeps every intermediate of order one in either
precision.

With that, single precision agrees with double to single precision: the five
uniform scenarios to the digits single precision carries, the plane wave down
to a floor of about :math:`10^{-6}` relative, which it reaches at six cells per
direction, and TPV5 in its elastic limit, with dynamic rupture and local time
stepping, in the tractions, the rupture times, the peak slip rates and the final
slip to a few :math:`10^{-6}` relative. (Measured on the host. On the GPU, the
runs in single precision agree with those of the host to the digits it carries:
the uniform scenarios, the plane wave and the wave with global and with local
time stepping in their waves to about :math:`10^{-6}` relative.)

..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

The flux of a face in its interface variables
=============================================

A cell whose material varies inside it computes in the companion ``<name>-nodal``
of its configuration, a curved one in ``<name>-curved`` (see
:doc:`build-parameters`). The flux of its faces is then one of every point of a
face. For an isotropic medium on a plane face that flux is a handful of scalars
in the coordinates of the face (see :doc:`weight-adjusted-cells`). For the other
cases there are no such scalars: an anisotropic or a poroelastic solid, a curved
face, whose coordinates turn along it, and a neighbor of another kind of medium,
which a damaged solid can have in any of its configurations. These faces state
their flux in the *interface variables*: the traction on the face and the velocity
it does work with. This page says what they are, what a face keeps and applies,
which faces take this form, and what holds it to account.

What a flux reads of a state
----------------------------

The coefficient matrix of a direction is the inverse weight of the medium times
one without material, :math:`A_d = W^{-1} B_d` (see
:doc:`weight-adjusted-cells`). With the scaled outward normal :math:`N` of a
point of a face -- the outward normal times the surface Jacobian there -- the
flux without the material reads the state :math:`q` through a few variables
alone, and writes a few quantities:

.. math::

   \sum_d N_d B_d\, q = L(N)\, y , \qquad y = P(N)\, q .

:math:`y` are the interface variables of the cell, first the ones like a
traction, then, in the same order, the ones like a velocity:

.. list-table::
  :header-rows: 1
  :widths: 34 34 18 14

  * - Medium
    - like a traction
    - like a velocity
    - variables
  * - Solid (elastic, viscoelastic, anisotropic, damaged)
    - :math:`t = \sigma N`
    - :math:`v`
    - 6
  * - Fluid (acoustic, viscoacoustic)
    - the pressure :math:`p' = \operatorname{tr}\sigma / 3`
    - :math:`v \cdot N`
    - 2
  * - Poroelastic solid
    - :math:`\sigma N`, :math:`-p`
    - :math:`v`, :math:`w \cdot N`, :math:`w` the filtration
    - 8

:math:`L(N)` gives the rate of the strain, the symmetric part of :math:`N v^T`,
from the velocities, and the rate of the momentum from the tractions; a
relaxation mechanism takes the rate of the strain as well, without its relaxation
frequency. :math:`P` and :math:`L` have no entry of the material and need no
tangents of the face: they are fixed structures of the kernels times the three
components of the normal (``codegen/kernels/interfaceflux.py``).

The state at the face
---------------------

What the Riemann problem of a face makes of the variables of both of its sides is
one matrix per side,

.. math::

   y^* = G_- \, y_- + G_+ \, y_+ ,

whatever the two media are (``model::interfaceState``). It follows from the
impedances of the two half spaces in the global coordinates: for an isotropic
solid :math:`Z_s I + (Z_p - Z_s)\, n n^T`, for an anisotropic one
:math:`\sqrt{\rho\, \Gamma(n)}` with its Christoffel matrix :math:`\Gamma`, for a
poroelastic one the matrix with the pore pressure and the filtration on top. A
fluid is a side without shear impedance, whose pressure meets the normal traction
of a solid and the pore pressure of a poroelastic solid; a solid without pores
seals the face to a poroelastic one, and a skin of finite conductance lies between
two of them where the material asks for it (see :ref:`poroelastic`). At a free
surface, :math:`y^*` has no traction and no pore pressure.

The materials are those at the point of the face, on both sides, and the state is
the Godunov state of the two: like the faces of every weight-adjusted cell, these
take no Rusanov flux, whatever ``numflux`` says.

What a face applies
-------------------

A face lifts the flux without the material, and the cell applies its inverse
weight once all of its faces are in. So every cell with such a face is
weight-adjusted, whatever its material does. In the strong form a cell takes for
its volume term, the corrector of a face lifts the flux of the state at the face
less the one of the cell's own trace:

.. math::

   L(N)\, z , \qquad z = y^* - y_- .

A curved cell takes the rows of the momentum in the weak form
(see :doc:`curvilinear-elements`), so for those rows, whose flux reads the
variables like a traction, :math:`z = y^*`.

**Between two cells of the same kind of medium** (``faceCorrector``), a continuous
state gives no flux, :math:`G_- + G_+ = I`, and one matrix per point does,
:math:`z = G_+ (y_+ - y_-)`. A skin on a poroelastic solid breaks that rule for
the filtration of the cell itself, for which the face keeps one column more
(``InterfaceSkin``); and a curved cell adds its own variables like a traction,
which its weak form wants.

**Towards another kind of medium** (``coupledCorrector``), the two sides do not
have the same variables, so the face keeps both matrices,
:math:`z = (G_- - I)\, y_- + G_+ y_+`, for a curved cell without the :math:`I` in
the variables like a traction. The trace of the neighbor arrives in the
neighbor's own quantities, converted into the order and the precision of the cell
alone, in the canonical form of its family that every face between configurations
exchanges (see :doc:`face-traces`).

A face keeps, at each of its points, the three components of :math:`N` and those
matrices: 36 reals for a solid, 64 for a poroelastic one, 4 for a fluid within
its family. At order 4, with 12 points on a face, that is 15 kB per cell of a solid
in double precision. A face towards another kind of medium keeps its two matrices
apart from the others (``LTS::Coupling``), and only such faces have room for it.

Next to a damaged solid
-----------------------

A damaged solid (see :doc:`damage`) takes the corrector towards another kind of
medium in every one of its configurations, not in a companion alone: the flux of the
faces among its own cells follows the state of the step and is no matrix of the state
of one side. It meets the other medium as the solid of its undamaged moduli, so both
sides find the same state at the face, with matrices that the setup forms once. Any
two impedances would take energy out of a jump there, as long as both sides use the
same ones.

What its cells apply differs in three points. Their volume term is in the weak form in
all rows, so :math:`z = y^*`, without the :math:`I`. Their state is the strain and the
velocity rather than the stress, so what the face lifts goes there directly, and the
rows like a traction of the matrices have the density of the cell; nothing is
weight-adjusted for it, and a curved cell applies its :math:`1/J` to this face as to
its others. And they transport the total stress, the background stress
:math:`\sigma_0` of their initial strain included, which no other medium carries. With
the interface variables :math:`y_0` of the damaged cell at rest and the interval
:math:`\Delta t` that the traces integrate over, the damaged cell takes

.. math::

   z = G_- \, (y_- - \Delta t\, y_0) + G_+ \, y_+ + \Delta t\, y_0 ,

and a companion on the other side

.. math::

   z = (G_- - I) \, y_- + G_+ \, (y_+ - \Delta t\, y_0) .

So a face next to a damaged solid keeps one vector more per point, what is in front of
:math:`\Delta t`. The setup takes :math:`y_0` from the trace that the damaged cell writes
on the face at rest, with the kernels of a step (``initializer::backgroundTrace``), so
that a solid at rest gives no flux, to rounding, whatever its initial strain does along
the face. With ``heldbackground``, the damaged cells leave :math:`\sigma_0` out
themselves, and the vector is zero.

A cell of another medium that is in no companion takes the trace of the damaged one as
that of any other family, with a matrix for the face; that matrix has a row more, which
takes the background stress of the damaged cell off. One value suffices for the face:
where the damaged material varies inside its cell, the neighbor is in a companion.

Which faces take it
-------------------

.. list-table::
  :header-rows: 1
  :widths: 34 33 33

  * - Configuration
    - towards its own family
    - towards another one
  * - the ones a run names
    - a matrix per side of the face
    - a matrix per side, the trace converted by the coupling of the two materials
  * - ``-nodal``, elastic, viscoelastic, acoustic, viscoacoustic
    - scalars at the points of the face; towards an anisotropic solid the interface
      variables
    - interface variables
  * - ``-nodal``, anisotropic, poroelastic
    - interface variables
    - interface variables
  * - ``-curved``
    - interface variables
    - interface variables
  * - damaged, also ``-nodal`` and ``-curved``
    - the flux of the damaged solid (see :doc:`damage`)
    - interface variables

The families are the solids, the fluids, the poroelastic solids and the damaged ones
(see :ref:`several_configurations`). The neighbors of a cell whose material varies
compute in a companion as well, whatever their medium, so both sides of such a face
take both materials at its points. A curved face is one of two curved cells. Where a
cell of a companion meets one of a configuration the run names, the face between them
is plane and the material on either side of it is constant.

A cell of an isotropic ``-nodal`` companion with a face of this form is
weight-adjusted, which its other faces follow with their scalars. Its time step is
the one of its wave speeds, except where its impedances spread by more than 1.5
over its samples: from there on it is shortened as the one of any weight-adjusted
cell (see :doc:`weight-adjusted-cells`), also where the run lets no cell be
weight-adjusted for its material (``weightadjustedratio = 0``).

**Boundary conditions.** A free surface and an outflow are states of the interface
variables. A condition that gives a state outside of the cell -- the free surface
with gravity, a Dirichlet and an analytical one -- applies a matrix per face to
that state in a ``-nodal`` companion, from the one material of the cell; so such a face
takes the material of the cell for the cell's own part as well, and a state that is the
same on both sides gives no flux.

A curved cell takes that state into the flux at the points of the face, as the one of a
neighbor: the corrector reads zeros in place of a neighbor, and the matrix :math:`M` of
the face is applied to the interface variables outside on top. The free surface with
gravity and a Dirichlet condition give them as an affine map of the state inside,
:math:`y_\text{outside} = A_\text{face} q + s\, b_\text{face}`, with :math:`s` the length
of the step, or the pressure of the displaced surface integrated over it. The face holds
:math:`A_\text{face}` and :math:`b_\text{face}` at its points, where a condition in the
coordinates of the face has the axes there; they carry nothing of the material. The
analytical solution is evaluated at the points. Its faces and those of a Dirichlet
condition have the material at the points. The surface with gravity takes the one
material of the cell, as the equation of its displacement does.

**Dynamic rupture.** A fault gives each of its sides the traction and the velocity it
imposes, whatever the medium on the other side, also where the two sides compute in
different configurations (see :ref:`fault_between_configurations`). The lift of a
fault has a frame per face, or per point of a curved one, as before; a face of a
companion lifts it without the material.

Checks
------

Unit checks: the flux without the material is :math:`L(N) P(N)` for every medium,
exactly, against the matrices the materials write themselves; the state at the face
is the one of the Riemann solver of the elastic, the anisotropic, the acoustic and
the poroelastic medium in the coordinates of the face, and between two families the
one the coupling of the configurations gives; a face between equal materials passes
the state on, and the free surface has no traction. The correctors of the generated
kernels, for every pair of media in the build, are what these matrices give at the
points of the face, projected onto the basis by the rule of the face. Next to a damaged
solid whose background stress varies inside its cells, the face lifts nothing into a
companion at rest, and into the damaged cell the flux of that background alone.

End to end, in the verification suite (see :doc:`verification-suite`), for the pairs of
``SEISSOL_INTERACTION_PAIRS``: a run whose cells are all in the companions against the
run in the configurations themselves, with a material that is constant in every cell; the
planar waves that cross the face between two matching media without an error; and, across
curved faces, two states that stay as they are in any medium, a uniform pressure in a
medium that moves as a whole and a rigid rotation without stress. A pre-stressed damaged
solid stays at rest next to any other medium (``damage-rest-beside-*``), also where its
background stress varies along the plane between them and where that plane is curved.

What is not done
----------------

- The matrices of a point have 21 independent entries in a solid (the state at a
  face is the same function of either side, and the impedances are symmetric);
  the kernels read all 36.

..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Curvilinear elements
====================

A build with ``CURVILINEAR=ON`` lets a cell be curved. This page says what the
scheme does with a curved cell, where that needs data per point -- per point
the operator is formed at, per point of a face -- and where it does not, which
parts of the code had to learn about it, and what is not done yet. The
measurements behind the choices are summarised here; the commit messages of the
series carry the details.

Building and feeding it
-----------------------

``CURVILINEAR=ON`` builds a companion configuration ``<name>-curved`` for every
configuration. The companion samples the material as the one of
``MATERIAL_NODAL`` does, and assembles its operator at the samples. A material
that does not vary is carried as samples that agree. A curved face can lie
between any two media, as a plane one (see :doc:`interface-flux`). On a GPU, the
companions need ``DEVICE_CODEGEN=tensorforge``, as with ``MATERIAL_NODAL``.
A damaged medium has a companion as well, whose scheme is its own: its flux is
linear in what a cell transports, the volume term stays in the weak form, and a
face takes its flux at its points with the normal there, a fault face included
(see :doc:`damage`). The rest of this page is about the other media.

A run names the configurations as before. A curved cell of the mesh computes in
the companion of its configuration, and so does the cell on the other side of a
fault face of it; every other cell computes in its configuration, or in its
``-nodal`` companion where its material varies inside it (see
:doc:`weight-adjusted-cells`). A mesh group can name the companion itself, to
have all of its cells compute in it.

Which cells are curved, the mesh decides. PUMGen writes a mesh of gmsh whose
cells are of a higher order (from its master at ``662398c`` on, msh 2 and 4)
as it writes any other mesh -- the vertices in ``/geometry``, the cells by their
vertices in ``/connect`` -- and adds the other nodes of every cell:
``/geometry_ho``, in the order gmsh numbers them (its attribute
``node-ordering`` says ``gmsh``), ``/geometry_ho_offsets``, where those of every
cell start, and ``/order``, the order of every cell. The PUML reader reads them
as a cell array of its own length per cell, which PUML moves with its cell
through the partitioning (from its master on, which the series moves to).

Before the partitioning, the time step of a cell comes from its curved map
(``CellToVertexArray::fromPUML``). After it, the reader puts the nodes into the
vertex order it keeps and onto the lattice of the highest order of the mesh --
a cell of a lower order is the same map written with more nodes -- and hands
them over through ``MeshReader::setCurvedGeometry``: the nodes of every local
cell on the equispaced lattice of the geometry order
(``IsoparametricTransform::latticeNodes``; order two adds the six edge midpoints
to the vertices), the vertices first. The call checks that the vertices are the
cell's and that the cell is not turned inside out anywhere on a lattice of twice
its order. The nodes of a cell next to another rank go there with the metadata
of its ghost cell (``MeshReader::ghostCellNodes``), so that the material a face
between two ranks reads on its far side is asked for on the face where it is.

Whether a cell is curved is decided with its time step (``isCurved``: its
Jacobian differs from the one of the straight-sided cell through its vertices
somewhere on a lattice in it), and carried through the partitioning with it. A
curved cell is weight-adjusted and forms its volume term itself (see below),
which the load balance counts: a cell weighs what a step of its companion costs
against one of the configuration of the run (see :ref:`several_configurations`).

A build without ``CURVILINEAR`` takes such a file only where all cells are
straight-sided -- their nodes within :math:`10^{-8}` of their longest edge of
where the straight-sided cell has them -- and then leaves the nodes aside; a
mesh with a curved cell it refuses before anything is partitioned.

On a straight-sided mesh no cell computes in the companion, and a
``CURVILINEAR`` build computes what the build without it computes. A
straight-sided cell that computes in the companion computes what it would in its
configuration: a plane wave through a cube of cells all in the companion gives
the same error norms to :math:`10^{-12}` and the same energies to
:math:`10^{-15}`; on a cube whose cells at :math:`x < 0.5` are curved (four by
four by four cubes, elastic, order 4), a run whose cells take the companion
where they need it gives the receivers and the energies of a run of all cells in
the companion to :math:`10^{-14}`, the fault output as well with a fault between
the two halves, on one rank and on two.

At order 4 a cell carries 1.7 kB of metric at the 24 points the operator is
formed at, against 72 B for a straight-sided cell, 0.4 kB for :math:`\det J` and
:math:`1/\det J` there, and 15 kB for its faces (elastic): at each of the 12
points of a face the normal and the matrix its flux applies there (see
:doc:`interface-flux`).

The scheme on a curved cell
---------------------------

A cell is a map :math:`x(\xi)` from the reference tetrahedron, its Jacobian
:math:`J = \partial x / \partial \xi` varies inside it, and so does the metric
:math:`J^{-1}`, whose rows are the gradients of the reference coordinates. For
an isoparametric map of order :math:`g`, :math:`\det J` has the degree
:math:`3(g-1)` and the cofactor matrix :math:`\det(J)\,J^{-1}` the degree
:math:`2(g-1)`.

**The volume term is the strong form.** The predictor and the volume term of the
corrector both differentiate the field in reference coordinates, evaluate that
at the points the operator is formed at, apply the operator there --
:math:`\sum_j (J^{-1})_{ej}(\xi_n) A_j(\xi_n)`, the metric at the point together
with the material at the point, folded once per kernel -- and project back.
That is what a nodal material build did already for the predictor; the corrector
used the weak derivative instead, and with an operator that varies inside a cell
that is not consistent: the weak derivative is the derivative less the lift of
the cell's own trace, the operator inside the cell multiplies that lift, and the
face flux takes the trace off again with the operator at the face. The two only
cancel where they are one operator. Measured on one cell (scalar advection,
order 4, relative error of :math:`\partial_t q`):

.. list-table::
  :header-rows: 1
  :widths: 28 18 18 18 18

  * - :math:`h`
    - 0.4
    - 0.2
    - 0.1
    - 0.05
  * - curved, weak form
    - 7.7e+1
    - 7.1e+0
    - 5.9e+0
    - 5.5e+0
  * - curved, strong form
    - 1.0e-1
    - 9.4e-4
    - 1.2e-4
    - 1.5e-5
  * - varying material, weak form
    - 7.4e-1
    - 6.5e-1
    - 6.1e-1
    - 5.9e-1
  * - varying material, strong form
    - 4.4e-4
    - 4.3e-5
    - 4.7e-6
    - 5.4e-7

So the strong form is not a choice for curved cells, and it is the fix for the
nodal material as well: through the whole code, a constant state in a smoothly
varying medium drifted by 2 to 18 percent within 0.1 s with the weak form, and
by about as much on a mesh twice as fine; with the strong form it stays
constant to :math:`10^{-14}`. The corrector of every face takes off the
normal flux of the cell's own trace (``toCorrectorForm``), a fault face
included, where it is that subtraction alone. The weak form a curved cell takes
for its momentum rows (below) is consistent: it takes the operator without
material, which is one operator inside the cell and on its faces, and the
material comes in through the weight.

**A predictor on a GPU keeps no operator.** The operator of a direction at a
point has as many entries as the material reaches in any direction, and the
predictor of the host folds metric and material into it once per cell. That of
every medium on a GPU, and that of a porous medium everywhere, applies the two
one after the other instead, every time (``metricAtPoints``): the derivatives in
the reference directions get the metric at the points, and what comes out the
material. That takes about as many operations, and nothing has to be kept
between them. The folded operators of an elastic cell of order 6 take 154 KB in
double precision, and a block of threads of an RTX 3080 shares 101 KB.

The metric of a cell with straight sides is one matrix, and the host folds it
into the constant part of the operator of a ``-nodal`` cell. A GPU multiplies by
the zeros of every matrix that it computes, but not by those of a constant one.
There, constant matrices bring the derivative in each reference direction to the
groups the operator reads, each of them times one entry of the metric. On an RTX
3080 the derivative kernel of an elastic cell of order 4 takes 34 percent less
time than with the folded matrices, that of a porous cell of order 3 as well, and
that of an acoustic cell of order 4 takes 9 percent less, all in double precision.

**The predictor keeps the degrees a constant operator gives.** A constant
operator drops a degree with every time derivative, so for a scheme of order
:math:`N` the k-th derivative of the predictor has the degree :math:`N-1-k`.
An operator that varies inside the cell -- through the metric or the material --
raises the degree again. But the field is accurate to order :math:`N` and its
k-th derivative to order :math:`N-k`, which the degree :math:`N-1-k` resolves
already: the modes above it are of the size of that error, and the predictor
weighs them with :math:`\Delta t^k`. With ``MATERIAL_NARROW_DERIVATIVES=ON``,
the default, the k-th derivative keeps the modes up to the degree
:math:`N-1-k`, projected onto those alone; a solver with a source term keeps
every mode, since the source keeps the degree. A plane wave through the
periodic cube :math:`[0,2]^3` of :math:`n^3` hexahedra cut into six tetrahedra
each, its vertices moved by the map of the cubes below scaled to its size and
its cells curved, at order 4: the L2 errors with and without differ by less
than 0.06 percent for :math:`n = 4 \dots 16` and converge at the same rate, the
time series of four receivers differ by :math:`9 \cdot 10^{-5}` at
:math:`n = 8` and :math:`6 \cdot 10^{-6}` at :math:`n = 16`, about a
twenty-fifth of the error, and the run takes 18 percent fewer operations (the
derivative kernel 39 percent). On straight-sided cells the errors agree to all
digits printed.

**The predictor forms the volume term.** The volume term of the corrector is
the operator applied to the time integral of the predictor,
:math:`\sum_k w_k A\,\partial Q^{(k)}` with the weights :math:`w_k` of the time
integral, projected onto every mode. The chain forms :math:`A\,\partial
Q^{(k)}` at the points for every derivative but the last, and where it
narrows, the last one is constant. So the derivative kernel sums what it forms
at the points with those weights and projects the sum once (``volumeFused``),
and the corrector of the cell adds it to the field instead of reading the time
integral at the points again. That takes 11 to 16 percent off the operations
of a cell and step at orders 4 to 8. The predictor on a device forms the volume
term as well. The one of a curved cell does not, on neither: such a cell takes
its volume term in the split form and through its weight (see below), which
needs the whole time integral.

**A curved cell is weight-adjusted with the weight J W.** A straight-sided cell
tests with the basis functions and keeps the mass matrix of the reference cell,
its Jacobian determinant a constant. A curved cell tests with the basis
functions as well and weighs with :math:`\det J` times the weight :math:`W` of
its medium (see :doc:`weight-adjusted-cells`): it applies the inverse of its
mass matrix :math:`M_{JW}` as :math:`M^{-1} M_{1/(JW)} M^{-1}`, what its faces
lift into its buffer read at the points the operator is formed at, times
:math:`W^{-1}/\det J` there (``weightScale``), and projected back. Its faces
lift their flux without material and with the surface Jacobian :math:`|n|`
alone at every point, and so does its side of a fault; a weight-adjusted cell
that is straight-sided takes its scales the same way, with a constant
:math:`\det J`. A point source in a curved cell is
:math:`M^{-1} M_{1/J} M^{-1} \varphi(\xi_s)`, the initial state the projection
of its values at the quadrature points. Nothing that has the inverse mass
matrix folded in -- ``kDivMT``, ``projectFaceQuadTo3m``, ``project2nFaceTo3m``,
``M3inv``, ``V3mTo2nTWDivM`` -- changes, and no cell carries a dense mass
matrix.

Testing a curved cell with the basis functions divided by :math:`\det J`
instead, with the mass matrix of the reference cell, would need no weight. But
its energy balance has the remainder
:math:`\tfrac12 \int q \cdot B_k q\, \partial_k (1/\det J)\,dx`, which is no
boundary term and has no sign, and it grows with every face rule: on the curved
box of the measurements below (acoustic, order 4, a velocity without
divergence), the energy of that form rises by 35 percent from its minimum to
:math:`t = 1000`, at a rate of 1.8e-3.

**The volume term of a curved cell is split.** With the weight :math:`J W`, the
strong form has its energy balance only where the rules integrate the divergence
theorem of the cell exactly: what is left is
:math:`D = Q_V[\nabla \cdot F] - Q_F[F \cdot N]`,
:math:`F = \varphi\, \mathrm{cof}(J)\, \sigma`, the error of the volume rule on
the divergence and of the face rule on the flux, which vanishes on a
straight-sided cell and grows with the curvature. Measured in a prototype that
gives SeisSol's energies to round-off, the strong form held at orders 3, 4 and 6
with SeisSol's rules, but grew at order 5 (at a rate of 3.4e-4 on the box at the
curvature of 0.03; in SeisSol as well, see **The split on curved cells** below)
and at order 4 with another face rule of the same degree. So a
curved cell takes the rows of the momentum in the weak form -- the stress
against the gradient of the test functions, the traction on its faces -- and the
others in the strong form. In the energy, the shear components counted twice as
the strain energy counts them, the two volume terms cancel at every point of the
volume rule, whatever the rule, and the faces leave the dissipation of the
upwind flux: the semi-discrete scheme is stable in the energy of
:math:`M^{-1} M_{1/(JW)} M^{-1}`.

A curved cell forms that volume term itself, from its time integral read at the
points the operator is formed at, with :math:`\det J` times the operator without
material there, into its buffer (``splitVolume``), and leaves out the one the
predictor forms. The corrector of a face takes the normal flux of the cell's own
trace off in the rows of the strong form alone; the weak form of the momentum rows
wants the flux itself. On a fault face the fault does that, see below. A constant
state gives nothing, and on a straight-sided cell the split form is the strong
form. The predictor of a curved cell keeps the strong form.

**A source term needs no weight.** The rate that the drag of the fluid in a
poroelastic solid or the relaxation of an attenuating medium gives at a point is
one of the medium there, whatever the cell looks like: :math:`\det J` weighs both
sides of it. So a curved cell projects that rate from its sample points as a
straight-sided one does, and adds it to its field, not to its buffer. The memory
variables take the rate of the strain as the stress does, in the strong form and
through :math:`1/\det J`, times their relaxation frequency.

**A curved face has its normal per point.** Its flux is integrated with the
symmetric rule of degree :math:`2(N-1)` on the face (4 in order 2, see below), and
its normal turns along it.
The flux reads the traction and the velocity of a state, and writes the rates of
the strain and of the momentum, through the normal alone; so a face keeps the
normal at each of its points, times the surface Jacobian there, and the matrix
that the Riemann problem of the two materials at the point gives in these
variables, whatever the media are (see :doc:`interface-flux`).

**A constant stress stays constant in quadratic cells, and in cubic ones from order 5
on.** It leaves a cell at rest where the rules integrate the weak form of the momentum
rows and the traction on the faces exactly. The normal of a face has the degree
:math:`2(g-1)`, so the traction against a function of the basis has the degree
:math:`N-1+2(g-1)`, and the volume term, against the derivative of one, a degree less.
The rules have the degree :math:`2(N-1)`, which is enough for :math:`g \le (N+1)/2`.
For quadratic cells, order 2 needs the degree 3 on a face, and its rule has the degree
2; so it takes the points of order 3 (``codegen/kernels/facerule.py``).

A run takes cells of a higher order as well, and its log tells so. In those, a
constant stress :math:`\sigma`, such as the initial one of a damaged solid, makes an
error of the order of the scheme: the largest acceleration, in units of
:math:`\sigma/(\rho h)` with :math:`h` the longest edge of the cell, on the unit cube
of :math:`n^3` hexahedra cut into six tetrahedra each, whose nodes are displaced by up
to 0.03 in every direction, along a wave of the length 1.4:

.. list-table::
  :header-rows: 1
  :widths: 40 20 20 20

  * - :math:`n`
    - 2
    - 4
    - 8
  * - order 3, cubic cells
    - 1.7e-2
    - 2.2e-3
    - 2.8e-4
  * - order 4, cubic cells
    - 2.9e-3
    - 2.5e-4
    - 1.6e-5
  * - order 5, quartic cells
    - 5.7e-3
    - 2.0e-4
    - 6.5e-6
  * - order 6, quartic cells
    - 8.9e-4
    - 1.9e-5
    - 3.0e-7
  * - order 2, quadratic cells, with 3 points per face
    - 7.6e-3
    - 2.7e-3
    - 6.9e-4

Within the bound, it vanishes up to rounding. A field that is linear in space, such as
the velocity of a body that turns, is a function of the basis for :math:`g \le N-1`, so
in quadratic cells from order 3 on.

**The momentum of curved cells is kept from order 4 on, among cells of one order.** The two
sides of a face then form the same flux at the same points, whatever their media are, and
what a cell gets of it changes its momentum by just that where :math:`\det J` is a function
of its basis, as :math:`M^{-1} M_{1/(JW)} M^{-1}` projects through it: in a quadratic cell,
it has the degree 3. In order 3, and on a curved face between two orders, whose sides
integrate the flux with rules of their own, the momentum changes by an error of the order of
the scheme. On a periodic mesh of 216 cells whose nodes are displaced by up to 3 percent of
its size, 128 steps change it by a share of 4e-9 in order 3, of 1e-6 where cells of the
orders 3 and 4 are mixed, and of 3e-8 with the orders 4 and 5; two media in order 4 change it
by rounding (see ``patchwork-balance-*`` in :doc:`verification-suite`).

**The time step** of a curved cell is the one of its vertices times its
relative thickness (``relativeThickness``): the smallest singular value of the
Jacobian over the one of the straight-sided cell, where it is smallest. A cell
squeezed to 5 percent of its straight Jacobian determinant blew up with any CFL
down to 0.1 before this.

**A curved fault has its frame per point.** Its normal is the one of the face
at the point, and its first tangent the one of the fault -- along the first edge
of the plane through its vertices -- turned into the plane the face has there
(``faultFrameAt``); both sides of a fault come to the same frame that way, on
one rank to the bit and across ranks to round-off. The fault rotates the state
of either side into the frame of every point and its imposed state back out of
it (``TinvTPoints``, ``TPoints``, which replace ``TinvT`` and ``T`` in a
``CURVILINEAR`` build) and lifts it with the scale of the side at the point,
:math:`\mp|n|/\det J`. Its initial stress and the slip it is made to have are
those of the frame of their point, and its parameters are queried at the points
on the curved face. Its output gives what it evaluates at an output point in
the frame there, and turns what it reads off the nearest quadrature point -- the
initial stress, the slip -- out of the frame of that point. The resampling is
not touched: it maps between the points of the reference face and does not know
the geometry.

**A curved fault subtracts the trace of a side itself.** In the strong form the
corrector of a fault face is the subtraction of the normal flux of the cell's
own trace, which it takes at the points of the face rule, while the fault lifts its
imposed state at its points. On a curved face the scale :math:`|n|/\det J` is
not a polynomial, the two quadratures differ, and a constant state across a
locked fault drifted by :math:`2.4 \cdot 10^{-5}` within 0.2 s. So in a
``CURVILINEAR`` build the fault lifts the imposed state less the side's own
trace, both integrated in time with the same weights, and the corrector leaves
fault faces alone (``FaultSubtractsOwnTrace``); the constant state then stays
constant to :math:`10^{-14}`, as across a plane fault. Of the own trace of a
curved side the fault subtracts the velocity alone, which the rows of the stress
read: the rows of the momentum, in the weak form, take the flux of the imposed
state alone.

Where it has to be per point
----------------------------

.. list-table::
  :header-rows: 1
  :widths: 22 14 64

  * - Part
    - Per point?
    - Why
  * - Face flux
    - yes, per point
    - The normal of a curved face turns along it, so the operator of the face is
      not one matrix of the face times one matrix of the quantities. This is the
      one place where it has to be pointwise in any formulation.
  * - Volume operator, predictor and corrector
    - yes, per operator point
    - The metric multiplies the derivative at the point. One could integrate it
      into per-cell matrices instead (``davschneller/config`` does), which are
      dense and 40.6 kB per cell at order 4; with the nodal operator already
      formed at points, the metric rides along in the assembly. A
      straight-sided cell has one metric, which goes into a constant part of
      the operator that combines the derivatives of the three directions before
      the field is read at the points, the material coming after; a curved cell
      reads the derivative of every direction at the points, since its metric
      differs from point to point.
  * - Mass matrix
    - the weight, per operator point
    - The reference mass matrix stays, and a curved cell weighs with
      :math:`\det J` at the points the operator is formed at, see above. The
      Galerkin mass matrix :math:`M_J` would be dense per cell and folded into
      six matrix families.
  * - Volume term of a curved cell
    - yes, per operator point
    - :math:`\det J` times the operator without material, in the split form.
  * - Point sources
    - through the weight
    - :math:`M^{-1} M_{1/J} M^{-1} \varphi(\xi_s)` in a curved cell, formed
      once.
  * - Energies, error norms
    - per quadrature point
    - :math:`\det J` weighs every point.
  * - Material, initial state, receivers, output
    - through the map
    - Points are placed through the cell's map, those of the outputs of the
      wave field and of the free surface as well; a receiver or a point source
      finds its cell, and its reference point there, by Newton's method, and
      derived output takes the metric at each point.
  * - Plasticity
    - no
    - It acts on values at points and does not differentiate.
  * - Dynamic rupture
    - yes, per point
    - The frame of a curved fault turns along it, so the rotation into it and
      out of it, the scale of the lift and the subtraction of the own trace are
      per point, see above, and so are the frames of the initial stress, of an
      imposed slip and of the output, and the weights of the fault energies.
      A point of the output reads the fault at the nearest quadrature point,
      whose frame is not quite its own: it gives the initial stress on its own
      normal, but for a traction along the normal, the strike and the dip in the
      fault files, which keeps these three components, as the slip does.
      A receiver on the fault takes the curved face nearest to it, on which it
      then lies at the nearest point.
  * - Boundary conditions with a ghost state
    - yes, per point
    - Free surface and outflow are part of the flux. The surface with gravity and
      a Dirichlet condition are maps in the coordinates of the face, which turn
      along it, and so stand at every point; the analytical solution is evaluated
      there (see :doc:`interface-flux`). The displacement of the surface with
      gravity follows the normal at every node.
  * - The layer in front of the absorbing boundary
    - yes
    - Its cells are as curved as the faces that they stand on, and take the
      medium from there (see :doc:`sponge`).

What is not done
----------------

- Curved cells from the readers other than the one of PUML, and from a mesh of
  several kinds of cells (which PUMGen writes in the layout of VTKHDF).
- Curved triangles in the elementwise fault output of order zero: its points are
  on the curved face, but the triangles are plane between their corners.
- ``MATERIAL_OPERATOR=factored`` on the host, which would apply the metric every
  time, as on a GPU.

Checks
------

Unit checks, in either build where they apply: a straight-sided cell evaluated
at every point carries what it carries as one cell; the isoparametric map passes
through its nodes, its Jacobian is its derivative, its cofactor matrix is free
of divergence and gives the face normal (Nanson); on a curved cell the normal of a
face at its points, with the surface Jacobian, agrees with differencing the map,
and the weight carries :math:`1/\det J`; the volume term of the predictor
differentiates a linear field exactly on a curved cell -- with the metric of one
point for the whole cell, a mode that has to vanish comes out at a sizeable
fraction of the derivative; for every medium, on a straight-sided cell the split
volume term and the traction the faces lift, through the weight, and the source
term that comes with it are the volume term of the predictor, with a material
that varies inside the cell; on a curved cell the split volume term does no work
in the energy, and a constant state stays constant where the material varies, in a
cell of the highest order the rules integrate exactly as well; the
strong form with its face terms is the weak form for one
material per cell, a fault face included; the time derivatives of the predictor
are the ones of the matrices for one material per cell, and where the material
varies from point to point they are the chain formed at the points by hand, each
derivative cut to the modes it keeps. On a fault: the lift of every point is the
flux of the normal there, with the rotation and the scale of the point; the frame
of a plane face is the one of the fault at every point, and the one of a curved
face is the normal there with the tangent of the fault turned into it; the fault
subtracts the trace of a side integrated in time, of a curved side the velocity
alone; and the output finds the point of a curved face nearest to a point it is
given. On a boundary: a face keeps a condition as it is stated at every point, in the
coordinates of the face there or in the global ones; the state outside adds the flux it
has as the trace of a neighbor; the state at a surface with gravity has the pressure of its
displacement, which follows the series of its equation of motion along the normal of
every node. In the code generator, the two parts of the split make the operator
without material, and so do the two parts of a face, what it reads of a state and
what it lifts, for the direction of its normal; and the rule of a face integrates two
functions of its basis, and one along with the normal of a quadratic face, exactly.

In the verification suite (see :doc:`verification-suite`), on meshes whose cells
``minimesh.py`` bends: a uniform pressure in a medium that moves as a whole, and a
rigid rotation without stress inside free surfaces, stay as they are, in every
medium and across the curved face between any two of them; a planar wave converges;
a run on four ranks is the one on one rank; a rupture on a plane fault between
curved cells is held against its exact solution; and so are the ocean on a sphere that
oscillates between rigid walls under its surface with gravity, a ring of two media
whose waves cross the curved face between them all the time, and the two layers of a ring
that slide past each other along a closed fault.

The runs of the cubes and of the curved fault below were made with the curved
cells tested with the basis divided by :math:`\det J` and in the strong form
throughout; the ball and **The split on curved cells** at the end with the weight
and the split. A plane wave through curved cubes has the same errors with both
to 0.3 percent (see there).

End to end, with a hook that is not part of the series: a cube of
:math:`n^3` hexahedra cut into six tetrahedra each, its vertices moved by the
smooth map :math:`x + \varepsilon \sin(\pi x)\sin(\pi y)\sin(\pi z)\,(1, 0.7,
-0.5)` with :math:`\varepsilon = 0.06`, which leaves its boundary where it is,
and either straight edges between them or the edge midpoints where the map puts
them, curving the cells. A Gaussian pulse runs for 0.15 s with outflow on the
boundary; four receivers inside are compared with a straight-sided mesh of
:math:`24^3` hexahedra, as the relative L2 difference of their time series
(largest over the receivers):

.. list-table::
  :header-rows: 1
  :widths: 20 20 20 20 20

  * - :math:`n`
    - straight edges, constant material
    - curved, constant material
    - straight edges, varying material
    - curved, varying material
  * - 4
    - 1.9e-2
    - 2.2e-2
    - 2.0e-2
    - 2.3e-2
  * - 8
    - 1.5e-3
    - 1.4e-3
    - 1.6e-3
    - 1.6e-3
  * - 12
    - 3.1e-4
    - 3.1e-4
    - 3.4e-4
    - 3.6e-4

Both converge at the rate of the order, and the curved cells are as accurate as
the straight ones. The mesh, the parameters and the hook are with the
measurement scripts that accompany the series.

The full order is there against an exact solution as well, the layer of
:doc:`physical-models` whose moduli fall towards its free surfaces, with curved cells
between the two (``graded-layer-bent`` in the :doc:`verification-suite`): on 3, 6 and 12
cells over its height, the relative L2 error of the velocity is 8.6e-2, 1.5e-2 and 1.8e-3 at
order 3, 2.0e-2, 1.3e-3 and 7.2e-5 at order 4, and 2.2e-3, 6.0e-5 and 1.9e-6 at order 5.
That is at most 1.8 times the error on straight cells; at order 6, it is up to five times
as large, 1.3e-4 and 2.5e-6 on 3 and 6 cells.

The same cubes written as PUMGen writes cells of a higher order and read by the
PUML reader give the same differences to the reference (2.2e-2 for
:math:`n = 4`, 1.5e-3 for :math:`n = 8`); with the time step the reader takes for
them -- shorter by the relative thickness of the cells -- the series differ from
the ones of the hook by less than a fifth of that, and with one fixed time step
for both they agree to 1e-15.

**A curved boundary.** The unit ball meshed by gmsh at order two and converted by
PUMGen, its surface a free surface, oscillating in its fundamental torsional mode
:math:`{}_0T_2` (:math:`\mu = \rho = 1`, the frequency the root
:math:`x \approx 2.5011` of :math:`j_2(x) = x\, j_3(x)`) for two periods, the mode
handed to easi as a Lua function; five receivers against the mode, as the
relative L2 difference of their time series (largest over the receivers), with
the cells of order one -- the same vertices, plane faces between them -- and of
order two (216, 387 and 867 of them curved):

.. list-table::
  :header-rows: 1
  :widths: 25 25 25 25

  * - mesh size
    - cells
    - order one
    - order two
  * - 0.5
    - 256
    - 1.8e-1
    - 2.7e-3
  * - 0.35
    - 503
    - 1.2e-1
    - 1.2e-3
  * - 0.25
    - 1435
    - 5.1e-2
    - 1.9e-4

With plane faces the ball is the polyhedron inside the sphere, which is too
small, and the difference falls with the square of the mesh size (1.8 from the
coarsest mesh to the finest); with the cells of order two it falls faster than
with its cube (3.8). Over the two periods the energy falls by 1.4e-4, 4.0e-5
and 5.7e-6 of itself with the cells of order two, and by 1.8e-2, 1.2e-2 and
5.0e-3 with plane faces.

**A curved fault.** The cubes again, in the layout PUMGen writes, with the faces
of a coordinate plane through the middle of the unmoved cube a fault, which the
map bends. Locked (cohesion :math:`-10^{10}`), in a periodic cube of
:math:`4^3` bent further (:math:`\varepsilon = 0.1`), a constant state stays
constant to :math:`2.5 \cdot 10^{-14}`
within 0.2 s, as across the same fault left plane (:math:`3.8 \cdot
10^{-14}`); with the subtraction of the own trace at the nodes of the face it
drifted by :math:`2.4 \cdot 10^{-5}`. The Gaussian pulse of the cubes above,
started on the fault (the plane :math:`z = 1/2` bent) and run across it, gives
the same differences to the reference as without the fault:

.. list-table::
  :header-rows: 1
  :widths: 25 25 25 25

  * - :math:`n`
    - without the fault
    - across the locked fault
    - between the two
  * - 4
    - 2.2e-2
    - 2.2e-2
    - 1.0e-3
  * - 8
    - 1.5e-3
    - 1.5e-3
    - 1.4e-4
  * - 12
    - 3.1e-4
    - 3.1e-4
    - 1.7e-5

With the plane :math:`x = 1/2` bent into the fault, so that strike and dip are
well defined, three receivers on it give the tractions; against the ones of the
stress of the reference at the same points, on the normal of the bent plane
there, the relative L2 difference is 3.9e-2, 1.8e-3 and 2.7e-4 for the normal
traction (1.5e-2, 1.4e-3, 1.2e-4 along strike; 1.2e-2, 9.8e-4, 1.7e-4 along
dip) for :math:`n = 4, 8, 12`. (The receivers on a fault evaluate the cells at
the start of the step whose end they write as the time; the comparison takes
that into account. It is so for a plane fault as well.) Under a uniform stress
the fault starts out under, the total tractions they give differ from the ones
on the normal of the bent plane by 7.1e-3, 2.0e-3 and 5.0e-4 -- what the faces
of order two make of its normal -- while the wavefield stays zero. On four ranks
the series are the ones of one rank, to the bit where ParMETIS keeps the fault
inside the partitions, and to :math:`10^{-15}` where the fault is the boundary
between two of them.

With slip the fault is made to have -- a Gaussian patch of width 0.2 on the
fault bent from :math:`x = 1/2`, its slip rising smoothly over 0.8 s from the
start -- and one time step for all meshes (0.5 ms), the four receivers of the
meshes of :math:`6^3`, :math:`8^3`, :math:`12^3` and :math:`16^3` differ from
the ones of :math:`24^3` by 1.6e-1, 5.7e-2, 3.1e-2 and 8.0e-3, and the slip
rates on the fault by 3.1e-2, 1.5e-2, 5.7e-3 and 2.1e-3, after 0.25 s -- as
much as with the same slip on the plane fault, since a receiver on a fault
takes the slip rate of the quadrature point nearest to it. Where the slip is
done within the run, the potency of the fault is the integral of the slip over
the bent plane to :math:`2.6 \cdot 10^{-6}`, on every mesh alike -- what is
left is the time integration of the slip rate.

**A fault that slips along itself.** Two layers of a ring slide past each other along
the cylinder between them, without a gap, so that the normal stress of this fault
stays what it was. Plane faces cannot do that: each slips into its neighbor, by the
slip times the angle between the two, which leaves the stress of a dislocation at the
edge between them. With a slip :math:`s` along the curvature, of radius :math:`R`, the row
of these dislocations changes the normal stress of a face of the width :math:`h` by about

.. math::

  \Delta \sigma_n = \frac{G s}{2 (1 - \nu) R} \cot \frac{\pi x}{h}

at the distance :math:`x` from its edge. At a quarter of the width, that is 2 MPa per meter
of slip for a radius of 10 km and a shear modulus of 30 GPa. (With an imposed slip on the
ring, the normal stress correlates with this shape to 0.99, and is 1.1 to 1.5 times as
large, on two meshes alike.) On a finer mesh, the angle is smaller, but the edge is closer
by as much, and the stress at the same place of a face stays as large. Its mean over the
face is zero; what holds the slip back is the energy of the strain around the edges, which
goes down with the width of the faces, but slowly.

On curved faces, the normal stress and the slip both converge. The table gives the
deviations from the exact solution at order 4 (``ring-slip-lsw``, see
:doc:`verification-exact-solutions`): the largest one of the normal stress on the fault,
relative to the normal stress, and that of the mean slip, relative to its final value.

.. list-table::
  :header-rows: 1

  * - Faces around the ring
    - Normal stress, plane faces
    - Normal stress, curved faces
    - Mean slip, plane faces
    - Mean slip, curved faces
  * - 12
    - 1.0
    - 7.4e-3
    - 2.5e-1
    - 9.5e-4
  * - 24
    - 1.2
    - 1.7e-3
    - 1.6e-1
    - 3.2e-4
  * - 48
    - 1.2
    - 3.9e-4
    - 1.0e-1
    - 1.7e-4

**The split on curved cells.** The curved box -- the periodic box of
:math:`3 \times 4 \times 4` cubes of edge 1/3 cut into six tetrahedra each (288
cells), its vertices shifted at random and its cells curved by a smooth periodic
map, :math:`\det J` varying inside a cell by up to a factor of 2 at the
curvature 0.03 and of 12 at 0.08 -- starts from a rough state the equations
keep: a velocity without divergence (acoustic), a stress without divergence and
no velocity (elastic). What the projection adds to it runs off and is damped by
the flux, so the energy falls; with the weight and the split it falls at every
output. At order 4: acoustic to
:math:`t = 1000` at 0.03 (from 0.1250 to 0.0831) and to :math:`t = 300` at 0.08
(to 0.0812), elastic to :math:`t = 400` at 0.03 (from 0.401 to 0.188) and to
:math:`t = 100` at 0.08 (from 0.385 to 0.157). Tested with the basis divided
by :math:`\det J`, the acoustic box at 0.03 falls to 0.0888 by :math:`t = 104`
and rises from there, by 35 percent to :math:`t = 1000`. At order 5, at 0.08,
the energy falls at every output to :math:`t = 114` with the split (from 0.1421
to 0.1079); with the weight and the strong form alone, with which the prototype
grows, it falls to 0.1127 by :math:`t = 9` and rises from there, by 6.8 percent
to :math:`t = 100` and 9.0 percent to :math:`t = 130`.

The plane wave through the periodic cube :math:`[0, 2]^3` of :math:`n^3`
hexahedra cut into six tetrahedra each, its vertices moved by the map above and
its cells curved (elastic, order 4, to :math:`t = 0.2`), has the same L2 errors
with the weight and the split as tested with the basis divided by
:math:`\det J`, to 0.3 percent, at every :math:`n` from 4 to 12 and for every
quantity, and converges at the same rate
(the first stress 3.06e-2, 7.02e-3, 2.28e-3 and 4.69e-4 for
:math:`n = 4, 6, 8, 12`); on the same cubes with straight edges, where no cell is
curved, the errors are the same to the last digit printed.

A constant state across the locked fault of the cube of :math:`4^3`, bent by the
map with :math:`\varepsilon = 0.1` (every cell curved, 32 fault faces), stays
constant to :math:`3 \cdot 10^{-16}` in its energies within 0.2 s, on one rank and
on two, as across the same fault left plane (:math:`1.5 \cdot 10^{-16}`). On the
curved box above with a material that varies by a factor of three across it,
the energies of a run on two ranks are the ones on one rank to
:math:`1.1 \cdot 10^{-15}` over two time units (with the ghost cells sampled
through their straight-sided map, to :math:`2.9 \cdot 10^{-5}`). The first slab of
:doc:`weight-adjusted-cells`, on the cube of :math:`6^3` whose cells are all
curved, 406 of them cut by the slab, keeps its kinetic energy between 0.40 and
1.05 to :math:`t = 1`.

What ``davschneller/config`` holds
-----------------------------------

A prototype of the per-cell-matrix formulation: a generated ``bootstrap`` kernel
that assembles a cell's ``M``, ``k``, ``kT``, ``r`` from quadrature weights times
a point-sampled metric, and the collocation data it needs. With the reference
mass matrix kept and the metric applied at the operator points, none of it is
needed here; it remains the reference for that formulation, should its flop
count win on some machine.

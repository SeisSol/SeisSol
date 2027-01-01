..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _face-traces:

Face traces
===========

The corrector of a cell works from what its faces carry: after its predictor, a
cell writes the trace of its time integral on each of its faces, and the
corrector of a face reads that trace and the one the neighbour wrote on the same
face, applies the flux to the two and lifts the result into the cell. It reads no
field of the volume of either cell. This page says what a trace is, how the two
cells of a face agree on one, what local time stepping, dynamic rupture and the
device make of it, and what it was measured at.

The trace
---------

A face has a modal basis of its own, of the degree of the cell: 10 modes at
order 4, 21 at order 6, 36 at order 8. The trace of a field on face :math:`i` is
its restriction there, :math:`r_T(i)\,I` in the basis of the face (``rT``), exact,
since the face basis is orthogonal and ordered by degree. What the corrector of
the face does with the field of the cell, it can do with that.

Every cell writes its traces in its own parametrisation of the face,
:math:`r_T(i)\,I` (``faceTraceMatrix``). The two cells sharing a face
parametrise it differently: each sees the parametrisation of the other
reflected, by :math:`R = M_2^{-1} f_P(0)`, which is its own inverse; the
canonical vertex order makes the face orientation index zero on every interior
face, which the setup checks (``checkFaceOrientations``). So the corrector of a
face reads the neighbour's trace through :math:`R` (``traceReflection``), one
constant for every face of every cell, and goes on in the cell's own
parametrisation. A cell does not need to know which of the two cells of a face
it is, here or across ranks.

The corrector
-------------

Where a face carries its flux as a handful of scalars at its points -- in the
companion ``-nodal`` of an isotropic medium, elastic, viscoelastic, acoustic or
viscoacoustic (see :doc:`build-parameters`) -- the corrector forms the jump of the
two traces, the
neighbour's reflected less the cell's own, reads it at the points of the face
(``traceToFace``), turns it into the coordinates of the face, applies the
scalars there, turns the result back, integrates it against the face basis with
the weights of the rule the points are of, and lifts it into the cell. One set
of scalars does for both traces: in the strong form the corrector takes, the
part of the Godunov state of the cell's own trace is the part of the
neighbour's negated (``correctorScalars``). A face without a neighbour -- a
boundary or a fault -- reads a trace of zeros as the neighbour's
(``LTS::ZeroFaceTrace``) and takes its own part negated. A boundary whose ghost
state is a map of the cell's own state -- Dirichlet, and the free surface with
gravity -- folds that map into the matrix of the cell's own side, which no scalar
of the face carries: there the setup keeps the folded part alone in that matrix,
and the local integral lifts it from the time integral of the cell
(``appliesFoldApart``, ``foldedBoundaryFlux``).

That part takes the one material of the cell, as the offset of the condition does,
and so does the cell's own part on such a face (``buildsExteriorState``), where the
other faces of the cell take the material at their points. Were the one of the cell
and the other of the points, the two would not cancel for the identity map where the
material varies along the face, by the difference of the two materials.

An anisotropic or a poroelastic companion, a companion with curved cells, and any
companion on a face towards another kind of medium read the traces at the points of
the face as well, but as the traction on the face and the velocity, the interface
variables of the face, to which a matrix per point applies (see
:doc:`interface-flux`).

Where the flux is one matrix per side -- in the configurations a run names, whose
material is constant in every cell -- the corrector applies the one of the cell's own
side to the jump of the two traces, :math:`(t_O - R\,t_N)\,A^+`: in the strong form,
the matrices of the two sides are each other's negated (``toCorrectorForm``). The lift
goes through ``traceLift``, :math:`\mathrm{rDivM}(i)\,M_2`. In the Bernstein basis
(``BASIS=bernstein``), this matrix is a product of sparse ones (Chan and Warburton 2017):
the modes of a cell lie in layers over the face, and what is lifted into one of them
follows from the layer below with three entries per row. An NVIDIA GPU takes these
factors (``factorsLift``), the other GPUs and a CPU the one matrix, which is faster
there. A face of a boundary reads the trace of
zeros as the neighbour's, a face of a fault the traction that the fault imposes, and, on
a device, a face of a free surface with gravity the pressure of what it displaces (see
below).

One part of a flux is not in that jump: what a skin between two poroelastic cells
(``interface_conductance``, see :doc:`physical-models`) keeps back of the filtration
through the face. Such a face takes the corrector twice: for the jump of the traces with
the matrix of the neighbour's side, negated, and for the cell's own trace with the sum of
the two matrices (``splitGodunovStates``).

The local integral writes the traces of a cell, the neighbour integral applies
the correctors of all of its faces; on the device, one kernel writes the traces
of the four faces of a cell, and one applies their four correctors, with the
same operators for every cell. The device can also apply the correctors in one
kernel with the predictor of the next step, for the cells that nothing else works
on in between (``SEISSOL_JOIN_STEPS``, see :ref:`gpu-time-stepping`).

In the Bernstein basis, a trace holds the modes of the cell that do not vanish on the
face, and no others. So the device does not need the traces in memory: the correctors
of a cell can pick them out of the time integrals themselves, of the cell and of its
neighbours (``integralCorrectors``). Which modes these are in a neighbour, and in which
order, follows from the face that the neighbour has there: one of four selections, with
the reflection :math:`R` in it, and every cell of a launch brings along the numbers of
the ones it takes. The time integral of the neighbour has to be there for that, over the
step of the cell, until the correction. With another time step, the neighbour leaves it
as it would leave the trace (see below): summed over its own steps, or over each of the
steps of the cell within its own (``substepIntegrals``), once for the whole cell instead
of once per face. ``IntegralExchange`` says which cells read integrals, and which of these
their neighbours leave for them. It takes a neighbour of the same configuration on the same
rank on each face, or no neighbour where the corrector reads zeros in its place; the cells
at a fault, at another rank or configuration, at a free surface with gravity, or at a
neighbour that leaves its time derivatives take the correctors that read traces. And a cell
that reads integrals, as all of its neighbours do, writes no traces at all, unless its layer
writes them along with all other outputs in one kernel (see below). On an NVIDIA B200, a layer
of 65536 elastic cells takes 0.7 to 0.9 ns per cell for these correctors at order 4, in
the place of 0.45 ns for the traces and 0.9 ns for the correctors that read them; at order
6, 1.8 to 2.4 ns in the place of 0.9 and 2.1 ns (the kernels alone, in single precision and
with ``FACTORED_FLUX=ON``, see :doc:`build-parameters`; the less, the closer to each other
the neighbours lie in memory). ``SEISSOL_NEIGHBOR_INTEGRALS`` says where they are taken
(see :ref:`gpu-env`).

Local time stepping
-------------------

What a cell writes on a face for the neighbour across it follows from how their
time steps relate (``LtsSetup::faceBuffer``):

- the same step: its trace of the step, which is its own trace;
- the neighbour takes a larger step: the traces of its steps, summed until the
  step of the neighbour is complete;
- the neighbour takes a smaller step, and up to four of them (``MaxSubsteps``) within
  the one of the cell: the trace of the time integral over each of these, one after
  the other (``faceSubsteps``), of which the neighbour reads one per step. On a
  device, the kernels that write them come twice: for two of these steps, as
  there are with the usual rate of 2, and for four;
- the neighbour takes more steps within the one of the cell, or the face is one of a
  fault: the traces of the time derivatives, which the neighbour or the fault
  evaluates over its own interval. The :math:`k`-th derivative of the predictor of a
  cell of degree :math:`N` has the degree :math:`N-k` where the chain narrows them,
  and its trace the modes of that degree (``faceDerivatives``): over all derivatives
  as many modes as the cell has;
- a boundary face: nothing, except for the traces of the time derivatives on a free
  surface with gravity, on a device (see below).

A step that a synchronization point cuts off leaves the integrals over those steps of
the neighbour that begin before it, the last one of them cut off as well.

Few cells need their time derivatives after the predictor: those with a neighbour
of a smaller step, those at a fault, and those at a free surface with gravity
(``needsDerivatives``). For the others, the derivatives are temporaries of the
kernel, and only the time integral goes to the memory: the kernel has two members,
and on a device, each runs over its cells of a layer. That takes TensorForge, and
the elastic, the acoustic or the anisotropic medium; otherwise, all cells write
their derivatives. In a layer with cells of both kinds, those that keep them take
a launch of their own; ``SEISSOL_KEEP_DERIVATIVES`` can ask for a number of them
(see :ref:`gpu-env`).

Across ranks, the cells exchange these per face: what a rank sends of a cell is
what the cells of the other rank read of it. The buffers that cross to a rank
lie together, region by region, so a cell copies the trace of a step into the
buffer of a face whose neighbour at the same step is on another rank; a
neighbour on the same rank reads the trace where the cell wrote it.

The four traces of a cell lie one after the other. On a device, each of them begins
at a block of the memory (32 bytes) and has it to itself up to the last one, and so
do the traces of each time derivative and of the integral over each step of a
neighbour, where TensorForge knows how to make use of that (its feature ``padded``):
a store that fills a block costs much less than one that leaves a part of it.
Otherwise, the four traces are a block of the face modes, the quantities and the
faces, without padding: the shape a kernel writes the four in at once, as one
product of the time integral with the four trace matrices stacked.

On the device, a layer of many cells takes a kernel for each of these outputs, which
runs over the faces that need it: the traces of the step, on all faces; those of the
time derivatives; those over the steps of a neighbour; the copies into the buffers
that cross to another rank; the sums; and the displacement of the faces of the
surface, which follows from the trace as well (``FaceOutputs``). But with local time
stepping, most kernels run for layers with few cells, in which the launch of a kernel
takes longer than its work. Where TensorForge generates the kernels, in a version that takes
a bit of a number as a condition, a layer of up to 16384 cells therefore writes all of its
outputs in one kernel (``faceOutputs``), and a number of each cell says which it has. That
kernel finds the time derivatives of a cell by its number, so it needs a layer whose cells
all write theirs out (see ``SEISSOL_KEEP_DERIVATIVES`` in :ref:`gpu-env`). On an
NVIDIA B200, that takes 4 to 10 µs for a layer of up to 2000 cells, in the place of 13 to
19 µs (one of ten faces with time derivatives, one of twenty with a copy, one of
fifty with a displacement; orders 3 to 6, in single precision). For ten times as many
cells, the two are as fast as each other.

Configurations
--------------

A face between cells of two configurations of the executable converts the trace
of the neighbour, and nothing else. The neighbour's trace for the interval of
the cell is formed in the neighbour's configuration, as for a neighbour of the
same one; then it goes into the canonical form of the neighbour's family
(``toCanonical``: the modes padded to the highest order of the family, the
quantities of its Riemann problem, in double precision if a configuration of
the executable computes in it), and from there into a trace of the cell's
configuration (``fromCanonical``, which keeps the modes of the cell's order).
Between two families, the coupling matrix of the face takes the quantities of
the neighbour's Riemann problem to those of the cell (``fromCoupledCanonical``):
to the state that stands for the neighbour there, i.e. the one with which the
Godunov state of the face against the cell's own state is that of the two media
(``coupledNeighborMap``). Next to water, a solid takes the pressure as the
stress along the normal and the velocity as it is; water next to a solid takes
that stress as its pressure and the velocity along the normal. So the corrector
applies the flux of the cell to the jump of the two traces as on any other face.
A cell of a companion keeps the quantities of the neighbour's medium instead and
puts both traces into a corrector of its own (``coupledCorrector``, see
:doc:`interface-flux`). In either case, the converted trace stays in the
neighbour's parametrisation, which the corrector reflects as any: the conversions
commute with the reflection, which keeps the degree of a mode, as the
:math:`L_2` projection between two orders commutes with a symmetry of the face.

Dynamic rupture
---------------

The two sides of a fault face write the traces of their time derivatives, each
in its own parametrisation of the face, and the fault evaluates them at its
points in time and in space. Its points are given in the parametrisation of the
plus side, so it reads the plus side with the face basis there, :math:`W`, and
the minus side through :math:`W R` (``traceToDR``, a pair over the side). The
static work of the energy output reads the same traces the same way; the fault
receivers read each side with the face basis at the point in its own
parametrisation.

A friction law needs no more of the waves than the Riemann problem of its face:
the traction there if the fault did not slip, and the jump of the velocity across
it. Both are linear in the states of the two sides, and the same function of them
at all points. So the setup writes one matrix per side with the rotation into the
fault and the impedances of both sides in it (``faultLoadMatrix``). One kernel
(``projectFaultLoad``) forms the six columns from the traces of both sides, adds
the two up as traces, and evaluates the sum at the points: first in space, every
time derivative from as many rows of its trace as it has degrees of freedom, and
then in time. The energies of the fault follow from the same six columns. Where a
fault imposes more than a traction (see below), it reads the whole state of either
side instead (``projectTracesToDR``, a kernel per side).

What the friction law imposes on a face comes back the same way. The law changes
the state of a side by waves that enter its cell, so what it changes of the
velocity follows from what it changes of the traction, and the flux into the cell
is the one of a free surface under the imposed traction. The fault writes that
traction, integrated over the step, as two traces with nothing else in them
(``tractionTraces``), the one for the cell of a side in the parametrisation of the
other side, as its neighbour would write one: the modes of its values at the
points, :math:`M_2^{-1} W^T w` with the weights :math:`w` of the points, so that
the lift of a trace is the one of the values at the points themselves, which the
generator checks. The corrector of a fault face is then the one of any other face:
it applies the operator of a free surface to the jump of the cell's own trace and
the one of the fault, in the place of the neighbour's.

That takes one operator for the whole face, and a flux that follows from the
traction. Where the material varies inside a cell, and in a porous medium, whose
flux reads the filtration as well, the fault hands its cells the whole state it
imposes instead (``FaultHandsTraction``): there the corrector of a fault face
subtracts the normal flux of the cell's own trace alone, and a kernel of its own
lifts the flux of the imposed state from the points of the fault
(``nodalFlux``).

A side in another configuration than the face enters and leaves by the same two
kinds of traces, converted as those of any other face. Its trace is formed at each
point in time of the friction law; the two sides of such a face then add to the six
columns one after the other (``faultLoadOfSide``). What it gets back is the trace of
the traction. If the face has the lower order, the side adds the traction of the wave
out of its cell in the part of its own trace that the face does not see
(``outgoingTraction``). A fault that imposes states forms the trace of their traction
for such a side (``tractionTraceOfState``), and a side that lifts states forms its own
one under the traction (``stateOfTractionTrace``); see
:ref:`fault_between_configurations`.

Free surface with gravity
-------------------------

The height of the surface, :math:`\eta`, follows from the velocity and the pressure on
the face over the step, and the fluid it displaces presses on the cell. That pressure is
the trace of a neighbour as well: one with the stress :math:`-\rho g \int \eta\,dt` in the
normal components and nothing else in it, of which the operator of the face makes the flux.
So on a device, the surface hands its cell this trace (``SurfaceHandsPressure``), as a
fault does with its traction, and the corrector of the face is again the one of any other.
The surface reads the traces of the time derivatives that the cell leaves there, as a fault
does, and works with the modes of the face throughout: one kernel (``fsgTrace``) moves the
surface and writes the traces, on all of these faces of a layer at once.

A CPU works face by face, with the time derivatives of the cell at hand: one kernel moves
the surface (``fsgKernel``), and another one lifts the flux of the pressure (``fsgFlux``),
next to a corrector that reads the trace of zeros. So does a device where the material
varies inside a cell, where cells are curved, in a porous medium, and in a build whose
kernels come from GemmForge.

Measured
--------

In a harness with the kernels of the production build (libxsmm and PSpaMM,
AVX2, one core), the two flux phases of a cell -- writing its traces and
applying its correctors -- against the volume form of the same flux, a local
flux from the time integral of the cell and a neighbour flux from the one of the
neighbour:

.. list-table::
  :header-rows: 1
  :widths: 40 15 15 15 15

  * -
    - order 4, DRAM
    - order 4, cache
    - order 6, DRAM
    - order 6, cache
  * - volume form
    - 4440 ns
    - 3740 ns
    - 19700 ns
    - 16900 ns
  * - traces and corrector
    - −27 %
    - −33 %
    - −40 %
    - −43 %

End to end, in SeisSol, with the kernels of a build that generates them through
Eigen (AVX2, one core): a planar wave through a constant elastic medium on 10368
cells, order 4, 627 steps, the time spent in the compute kernels, the median of
three runs each:

.. list-table::
  :header-rows: 1
  :widths: 40 20 20 20

  * -
    - volume form
    - traces and corrector
    -
  * - without ``MATERIAL_NODAL`` (one matrix per side)
    - 67.6 s
    - 61.4 s
    - −9 %
  * - ``MATERIAL_NODAL`` (scalars per point)
    - 128.4 s
    - 99.1 s
    - −23 %

The runs of each build spread by less than 2 % among themselves.

The traces and correctors give what the volume form gives, to round-off, on the
cubes of up to 1296 cells at order 4, on one rank and on two, with global and
with local time stepping: the energies to 1e-15 of their size for the elastic
medium in the default build and with ``MATERIAL_NODAL``, free surfaces and four
dynamic rupture runs included, whose fault receivers agree to 8e-14 and whose
fault output agrees to 1.1e-14; to 8e-16 for the acoustic medium, 4e-15 for the
poroelastic one and 1.8e-15 for the anisotropic one; and in the builds without
``MATERIAL_NODAL``, a Dirichlet face with an offset and the free surface with
gravity included, to 5.5e-16. Where the plain lift grows on a jump inside a
cell, a slab of curved cells and a viscoelastic one, the difference grows with
it, to 1.8e-14 and 4.3e-14 by :math:`t = 0.1`.

The comparisons above were made before the traces moved onto the
configurations of the executable. Since, the verification suite holds the
snapshots it keeps of the volume form (see :doc:`verification-suite`) to 6e-14,
for the elastic medium and its faces with the acoustic, the anisotropic and the
poroelastic one in another configuration, plasticity, a Dirichlet face and the
dynamic rupture cases included; to 2.4e-11 for the rate-and-state fault with
thermal pressurization, whose friction carries round-off further.

On a GPU (CUDA, TensorForge), every medium passes the verification suite, with the
receivers of the host (see the checks in :doc:`weight-adjusted-cells`), and the
dynamic rupture benchmark TPV5 at order 6 in single precision gives what it gives
on the CPU, for the elastic and for the viscoelastic medium.

What is not done
----------------

- The four traces of a cell as one product on the device. The kernel writes
  them as four outputs into the block of the cell, as TensorForge takes them in
  its fastest forms so far; the stacked product, which writes the block at once,
  waits for TensorForge to store a stacked product as that block.
- The map of a Dirichlet face and of the free surface with gravity at the points
  of the face. It takes the material of the cell (see above); a trace the map
  makes of the cell's own trace on such a face, which the scalars of the face
  would then take point by point as the trace of a neighbour, would take the
  material there, for a buffer per such face.

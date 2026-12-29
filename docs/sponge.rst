..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _sponge:

Sponge
======

An absorbing boundary (see :doc:`boundary-conditions`) lets a wave out that meets it
head-on. Of a wave that comes in at an angle, it sends a part back into the domain. A
sponge is a layer of cells in front of the boundary, in which the waves decay: on their
way out, and what the boundary sends back once more on its way in.

What it does
------------

In the cells of a sponge, all unknowns decay at one rate :math:`\sigma(\mathbf{x}) \geq 0`,
besides what the waves do to them:

.. math::

   \frac{\partial q}{\partial t} + \dots = -\sigma q

The unknowns are the stress and the velocity, or the pressure and the velocity in a
fluid, and with them the memory variables of an attenuating medium, and the pressure and
the velocity of the fluid in a porous one. In a :doc:`damaged rock <damage>`, they are the
velocity and the strain that the waves add to the initial one; its damage is no part of the
waves, and stays. As all of them decay alike, the impedance of the medium stays what it is.
So a wave that goes straight into the layer sends nothing back, however quickly the rate
grows. A wave that enters at an angle does, and the less so the more gently the rate begins.

The decay follows every timestep of a cell, by the factor :math:`\exp(-\sigma \Delta t)`.
It takes energy out of a cell whatever the rate is, and needs no smaller timestep.

Setting it up
-------------

Along the absorbing boundary, SeisSol can set up the sponge by itself, and also make the cells for
it: see :ref:`absorbing-layer`. For any other one, the equations block names an :doc:`easi` file:

.. code-block:: Fortran

  &equations
  SpongeFileName = 'sponge.yaml'
  /

The file supplies ``damping``, the rate :math:`\sigma` in 1/s, which may depend on the
position and on the group. Where it is zero, there is no sponge. SeisSol takes the rate at
the vertices of the cells and interpolates linearly in between; a cell belongs to the sponge
if the rate is positive at one of its vertices. So the layer need not follow the faces of
the mesh.

For a box that reaches from -50 km to 50 km along x and y and down to -50 km, with a sponge
in its outermost 10 km:

.. code-block:: YAML

  !LuaMap
  returns: [damping]
  function: |
    function f (p)
      -- how deep in the layer: 0 where it begins, 1 at the boundary
      local depth = math.max(0.0, math.abs(p["x"]) - 40000.0, math.abs(p["y"]) - 40000.0,
                             -p["z"] - 40000.0) / 10000.0
      return {damping = 3.6 * depth * depth}
    end

How thick, and how strong
-------------------------

A wave of the speed :math:`c` that goes straight through a layer of the thickness :math:`L`,
whose rate grows as :math:`\sigma = \sigma_{max} (d / L)^2` with the depth :math:`d` in the
layer, is left with :math:`\exp(-\sigma_{max} L / (3 c))` of its amplitude at the boundary.
For the exponent :math:`a`, that takes

.. math::

   \sigma_{max} = \frac{3 a\, c_p}{L}.

The boundary behind the layer takes the waves that come head-on, so the sponge only has to
take those that come at an angle, for which a weaker one is better: :math:`a = 2` is a good
choice. The example above has it for :math:`c_p` = 6 km/s.

The thickness counts for more. The following shares of the amplitude of a plane wave come
back from layers of the given thickness, in wavelengths of this wave, measured with SeisSol in
a homogeneous elastic medium of :math:`c_p = \sqrt{3} c_s` for :math:`a = 2`. Of a wave that
comes head-on, less than 0.1 % comes back, with a sponge or without.

.. list-table::
   :header-rows: 1

   * - Wave, angle to the normal
     - No sponge
     - Half a wavelength
     - One wavelength
     - Two wavelengths
   * - P wave, 30°
     - 1.8 %
     - 0.9 %
     - 0.3 %
     - 0.1 %
   * - P wave, 45°
     - 6.5 %
     - 4.6 %
     - 2.6 %
     - 0.2 %
   * - P wave, 60°
     - 19 %
     - 17 %
     - 13 %
     - 3.0 %
   * - P wave, 75°
     - 44 %
     - 45 %
     - 42 %
     - 27 %
   * - S wave, 30°
     - 19 %
     - 13 %
     - 8.1 %
     - 1.0 %
   * - S wave, 45°
     - 17 %
     - 8.6 %
     - 3.4 %
     - 0.4 %
   * - S wave, 60°
     - 34 %
     - 25 %
     - 17 %
     - 4.6 %
   * - S wave, 75°
     - 59 %
     - 54 %
     - 47 %
     - 31 %

A layer of less than a wavelength changes little. It should be as thick as the longest wave
that matters is long, better twice that, where :math:`c_p` gives the length of the waves.

.. _absorbing-layer:

A layer at the absorbing boundary
---------------------------------

For a layer along the absorbing boundary, there need not be a file, and the mesh need not have the
cells for it: SeisSol can put them in front of the boundary when it reads the mesh.

.. code-block:: Fortran

  &AbsorbingLayer
  Thickness = 10000.0
  /

Every absorbing face (the boundary tag 5, unless the face map says otherwise) then moves out along
its normal by the thickness, and the absorbing boundary is at the outer end of the layer. Where
absorbing faces meet at an edge, the layer fills it, so that a box stays a box. Where another
boundary meets the absorbing one, it goes on along the layer: the free surface stays one, at the
height that it has at the edge of the mesh, and a periodic mesh stays periodic.

A new cell has the group of the cell that it stands on, and with it the order and the precision,
and it has the material that the model gives at the place on the old boundary right below it. So
the model need not reach any farther than the mesh does. Above a curved face (see
:doc:`curvilinear-elements`), the new cells are as curved as it is.

The waves decay in the layer as described above: the rate grows with the square of the depth, up
to :math:`\sigma_{max}` for the P wave speed of each cell. If there is a ``SpongeFileName`` as
well, its rate comes on top.

.. list-table::
   :header-rows: 1

   * - Parameter
     - Default
     - Meaning
   * - ``Thickness``
     - 0
     - How thick the layer is, in the units of the mesh. There is none for 0.
   * - ``Cells``
     - 0
     - How many steps of cells it has, one on top of the other. For 0, as many as make the
       first of them about as high as the absorbing faces are wide.
   * - ``Growth``
     - 1
     - How much higher each step is than the one below it.
   * - ``Strength``
     - 2
     - The exponent :math:`a` from above. For 0, nothing decays in the layer: the mesh is
       merely larger.
   * - ``Output``
     - 0
     - Whether the volume and the surface output have the cells that SeisSol makes.
   * - ``Extrude``
     - 1
     - Whether SeisSol makes cells for the layer. For 0, the layer is in the mesh, and takes the
       cells that are there (see below).

Not every absorbing face needs the same layer. The file of the face map (``facemapfile`` in
``&MeshNml``, see :ref:`face-map`) can give the faces with some tags a layer of their own:

.. code-block:: yaml

  regular: 0
  freeSurface: 1
  dynamicRupture: 3
  outflow:
    - 5
    - tags: 105, 110-112
      layer: {thickness: 6000, strength: 2, output: true}
    - tags: 120
      layer: none

``thickness``, ``strength``, ``output`` and ``extrude`` mean the same as in the table; what a
``layer`` leaves out is as ``&AbsorbingLayer`` says. Here, the faces with the tag 5 get the layer of
``&AbsorbingLayer``, if there is one, those with the tag 120 none, and the others one of 6000 m.
``Cells`` and ``Growth`` hold for all layers, as their cells have to fit together. For
``Cells = 0``, it is the first step of an average absorbing face that is about as high as the face
is wide.

Where the faces of two tags meet at an edge of the mesh, each side moves out by its own thickness,
so that a box stays a box. Where they lie on one plane, one thickness passes into the other within
the faces next to the line between them. A face without a layer goes on along the layer next to it
with its tag, as the free surface does.

Each step has three cells for every absorbing face. SeisSol logs their number, and how small they
are against the cells below them, which tells whether they need smaller time steps. The check of a
run (``--check``) counts them as well, but its other numbers are those of the mesh file.

What comes back is the same as from a sponge in the mesh with cells of that size. ``Growth`` saves
cells in a thick layer, and sends a little more back: in the setup of the table above, with a
layer of one wavelength, two steps with a ``Growth`` of 2 instead of three equal ones return 3.1 %
instead of 2.6 % of a P wave at 45 degrees, and 4.7 % instead of 3.4 % of an S wave.

An example of a whole run: a caldera collapses in the middle of a box of 68 000 cells, 15 km wide
and 9 km deep, with local time stepping. The velocities at 294 receivers all over the box, over 4 s,
are compared with those of a run whose domain reaches 12 km farther, from where nothing comes back
in that time. The cells of the layer are among the largest of the mesh and take long time steps, so
they cost far less than their number suggests.

.. list-table::
   :header-rows: 1

   * - Layer
     - Further cells
     - Further computing time (GPU)
     - Deviation, median of the receivers
     - Nine in ten receivers below
   * - none
     -
     -
     - 18 %
     - 49 %
   * - 3 km
     - 40 %
     - 6 %
     - 4.3 %
     - 22 %
   * - 6 km
     - 71 %
     - 9 %
     - 1.2 %
     - 9 %

- The layer cannot be thicker than the space in front of the boundary allows: where the boundary
  turns inwards, it would fold over itself. SeisSol stops then.
- Along a periodic axis, the mesh needs three cells at least.
- A fault that reaches the absorbing boundary ends there.
- A checkpoint only fits a run with the same layer.

A mesh that reaches far enough has the cells for the layer already. With ``Extrude = 0``, or
``extrude: false`` for the faces with some tags, SeisSol makes none, and the waves decay in the
cells of the mesh that are close to the boundary:

.. code-block:: Fortran

  &AbsorbingLayer
  Thickness = 10000.0
  Extrude = 0
  /

The rate goes by the distance :math:`r` of a vertex from the closest absorbing face with this layer,
as :math:`\sigma_{max} (1 - r / L)^2`. Unlike a file, that also follows a boundary that is round or
lies at an angle. Where several layers reach a vertex, the largest of their rates counts. ``Cells``,
``Growth`` and ``Output`` do nothing here. Faults, sources and receivers do not belong in this
layer, as the waves decay there; they should be farther away from the boundary than it is thick.

What to keep in mind
--------------------

- A sponge takes whatever the unknowns hold: also the static stress that an earthquake
  leaves, as far as it reaches the layer, just as an absorbing boundary does. The
  displacements in the layer mean nothing. An initial condition that is meant to stay, such
  as a pressure at rest, decays there too. The background stress of a fault and of the
  off-fault plasticity is none of the unknowns, and stays.
- A rupture on a fault in the layer would lose its waves. SeisSol warns about such faces.
- The elevation of a surface with gravity belongs to its faces. It does not decay, so the
  sponge takes the acoustic waves out of an ocean, but not its tsunami.
- With :doc:`local-timestepping`, what a cell sends to its neighbors within a step has not
  decayed yet. That makes a difference of the order of :math:`\sigma \Delta t`, which is
  small: a wave takes many steps to cross the layer.
- On GPUs, the sponge needs TensorForge, which generates its kernel.

The energies
------------

The :doc:`energy-output` counts the energies of the medium and those of the sponge apart:
the quantities without a prefix hold the cells outside of the sponge only, and
``sponge_elastic_kinetic_energy`` and the like those in the sponge. What goes into the sponge
is thus gone from the medium at once, and not only when it has decayed. The plastic
moment leaves out the cells of the sponge.

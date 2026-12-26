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
the velocity of the fluid in a porous one. As all of them decay alike, the impedance of the
medium stays what it is. So a wave that goes straight into the layer sends nothing back,
however quickly the rate grows. A wave that enters at an angle does, and the less so the
more gently the rate begins.

The decay follows every timestep of a cell, by the factor :math:`\exp(-\sigma \Delta t)`.
It takes energy out of a cell whatever the rate is, and needs no smaller timestep.

Setting it up
-------------

The sponge is on if the equations block names an :doc:`easi` file for it:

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

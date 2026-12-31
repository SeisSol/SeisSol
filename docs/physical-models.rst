..
  SPDX-FileCopyrightText: 2020 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Physical Models
===============

Overview
--------

SeisSol includes various physical models to simulate realistic earthquake scenarios.
By default, SeisSol takes one material per cell.
For that, it averages the elastic, the acoustic and the attenuating materials over the whole cell (c.f. https://mediatum.ub.tum.de/node?id=1664043).
You can turn this feature off, by setting :code:`UseCellHomogenizedMaterial = 0` in the :ref:`parameter-file` to fall back to sampling at the barycenter of the cell.
Anisotropic and poroelastic materials are never averaged and always sampled at the barycenter.

With the build parameter ``MATERIAL_NODAL`` (see :ref:`build_parameters`), the material may vary inside a cell.
Where the points of a cell do not all have the same material, SeisSol then takes the one at each point.

With one material for each cell, a higher order helps little where the material changes from cell to cell.
What the one material leaves out falls with the size of the cells only, and with the same rate in every order.
With the material at the points, the error falls with the order.
An example is a layer that swings between two free surfaces, while its moduli fall smoothly from its middle to 41 % of that at the surfaces (``graded-layer`` in the :doc:`verification-suite`).
The table gives the error of the velocity along the layer over all cells (L2), relative to the velocity:

.. list-table::
  :header-rows: 1
  :widths: 46 18 18 18

  * - cells over the height
    - 3
    - 6
    - 12
  * - order 3, one material for each cell
    - 9.1e-2
    - 3.7e-2
    - 7.5e-3
  * - order 4, one material for each cell
    - 6.3e-2
    - 3.6e-2
    - 7.4e-3
  * - order 6, one material for each cell
    - 6.7e-2
    - 3.7e-2
    - 7.7e-3
  * - order 3, the material at the points
    - 8.5e-2
    - 1.4e-2
    - 1.7e-3
  * - order 4, the material at the points
    - 1.8e-2
    - 1.1e-3
    - 6.5e-5
  * - order 6, the material at the points
    - 4.4e-5
    - 5.1e-7
    - 7.2e-9

Elastic
^^^^^^^

This is the standard model in SeisSol and it implements isotropic elastic materials.
The constitutive behaviour is :math:`\sigma_{ij} =  \lambda \delta_{ij} \epsilon_{kk} + 2\mu \epsilon_{ij}` with stress :math:`\sigma` and strain :math:`\epsilon`.
Like all solids, elastic materials can yield (see :ref:`off-fault-plasticity`).

.. _anisotropic:

Anisotropic
^^^^^^^^^^^

This is an extension of the elastic material, where direction-dependent effects also play a role.
The stress strain relation is given by the :math:`\sigma_{ij} = c_{ijkl} \epsilon_{kl}`.
Whereas isotropic materials are described by two material parameters, the tensor :math:`c` has :math:`81` entries.
Due to symmetry considerations there are only :math:`21` independent parameters, which have to be specified in the material file:
:code:`c11`, :code:`c12`, :code:`c13`, :code:`c14`, :code:`c15`, :code:`c16`, :code:`c22`, :code:`c23`, :code:`c24`, :code:`c25`, :code:`c26`, :code:`c33`, :code:`c34`, :code:`c35`, :code:`c36`, :code:`c44`, :code:`c45`, :code:`c46`, :code:`c55`, :code:`c56`, :code:`c66`.
For more details about the anisotropic stiffness tensor, see: https://en.wikipedia.org/wiki/Hooke%27s_law#Anisotropic_materials.
All parameters have to be set, even if they are zero.
If only the two Lamé parameters are provided, SeisSol assumes isotropic behaviour.

Example of an material file for a homogeneous anisotropic fullspace. The material describes the tilted transversally isotropic medium from chapter 5.4 in
https://link.springer.com/chapter/10.1007/978-3-030-50420-5_3.

.. code:: yaml

  !ConstantMap
    map:
      rho:  2590
      c11:  6.66000000000000e10
      c12:  2.46250000000000e10
      c13:  3.44750000000000e10
      c14: -8.53035022727672e9
      c15:  0.0
      c16:  0.0
      c22:  6.29062500000000e10
      c23:  3.64187500000000e10
      c24:  4.05949408023955e9
      c25:  0.0
      c26:  0.0
      c33:  4.95562500000000e10
      c34:  7.50194506028270e9
      c35:  0.0
      c36:  0.0
      c44:  7.91875000000000e9
      c45:  0.0
      c46:  0.0
      c55:  1.40375000000000e10
      c56:  5.43430940874735e9
      c66:  2.03125000000000e10

Dynamic rupture in anisotropic materials is tested on planar faults that slip uniformly (see :doc:`verification-exact-solutions`), and plasticity on a uniform stress that relaxes; its yield criterion is the one of an isotropic solid (see :ref:`off-fault-plasticity`).
You can also define a dynamic rupture fault embedded in an isotropic material and have anisotropic regions elsewhere in the domain.

.. _poroelastic:

Poroelastic
^^^^^^^^^^^

In poroelastic materials a fluid and a solid phase interact with each other.
The material model introduces the pressure :math:`p` and the relative fluid velocities :math:`u_f, v_f, w_f` to the model, so that we observe 13 quantities in total.
A poroelastic material is characterised by the following material parameters:

+------------------------------------------+-----------------------+-------------------+-------------------------+
| Parameter                                |  SeisSol name         | Abbreviation      | Unit                    |
+==========================================+=======================+===================+=========================+
| Solid Bulk modulus                       |  ``bulk_solid``       | :math:`K_S`       | :math:`Pa`              |
+------------------------------------------+-----------------------+-------------------+-------------------------+
| Solid density                            |  ``rho``              | :math:`\rho_S`    | :math:`kg \cdot m^{-3}` |
+------------------------------------------+-----------------------+-------------------+-------------------------+
| Matrix :math:`1^{st}` Lamé parameter     |  ``lambda``           | :math:`\lambda_M` | :math:`Pa`              |
+------------------------------------------+-----------------------+-------------------+-------------------------+
| Matrix :math:`2^{nd}` Lamé parameter     |  ``mu``               | :math:`\mu_M`     | :math:`Pa`              |
+------------------------------------------+-----------------------+-------------------+-------------------------+
| Matrix permeability                      |  ``permeability``     | :math:`\kappa`    | :math:`m^2`             |
+------------------------------------------+-----------------------+-------------------+-------------------------+
| Matrix porosity                          |  ``porosity``         | :math:`\phi`      |                         |
+------------------------------------------+-----------------------+-------------------+-------------------------+
| Matrix tortuosity                        |  ``tortuosity``       | :math:`T`         |                         |
+------------------------------------------+-----------------------+-------------------+-------------------------+
| Fluid bulk modulus                       |  ``bulk_fluid``       | :math:`K_F`       | :math:`Pa`              |
+------------------------------------------+-----------------------+-------------------+-------------------------+
| Fluid density                            |  ``rho_fluid``        | :math:`\rho_F`    | :math:`kg \cdot m^{-3}` |
+------------------------------------------+-----------------------+-------------------+-------------------------+
| Fluid viscosity                          |  ``viscosity``        | :math:`\nu`       | :math:`Pa \cdot s`      |
+------------------------------------------+-----------------------+-------------------+-------------------------+

At the boundary of its mesh group, towards cells of other groups, a poroelastic material may have a skin of the hydraulic conductance :math:`k`, the optional parameter ``interface_conductance`` (:math:`m \cdot Pa^{-1} \cdot s^{-1}`): the relative fluid velocity normal to a face of the boundary is :math:`k` times the jump of the pore pressure across it.
At a face between two groups, the conductances of both sides add up in series, :math:`1/k = 1/k_1 + 1/k_2`.
Zero seals the boundary.
Without the parameter, or with ``.inf``, the pore pressure is continuous across the boundary, as it is between the cells of a group.
A material without pores (elastic, viscoelastic, anisotropic) seals a face to a poroelastic one in any case.
Towards a fluid (acoustic, viscoacoustic), the skin of the poroelastic side alone decides: without one, the fluid takes the pore pressure as its pressure and moves with the solid plus the relative fluid velocity normal to the face.
Cells of different materials are face neighbors through several configurations in one run (see :ref:`several_configurations`).

With the build parameter ``MATERIAL_NODAL``, the permeability may vary inside a cell like the other parameters, by any factor.
At a boundary between rocks whose permeabilities differ by more than a few times, the faces of the mesh should follow the boundary all the same: in a cell that contains both rocks, the velocity of the fluid relative to the solid is inaccurate at an instant (see :ref:`drag_in_a_porous_cell`).

The implementation of poroelasticity is tested for point sources, material interfaces and free-surfaces.
Dynamic rupture is tested on planar faults that slip uniformly (see :doc:`verification-exact-solutions`); its friction acts on the effective normal stress, and the fault file has to give the pore pressure on the fault (see :ref:`faults-in-porous-media`).
Plasticity acts on the effective stress (see :ref:`off-fault-plasticity`); it is tested on a uniform stress that relaxes under a pressure in the pores.



Viscoelastic
^^^^^^^^^^^^

Viscoelasticity is used to model the dissipation of wave energy over time.
A full documentation can be found in :ref:`attenuation`.

Damaged
^^^^^^^

In a damaged material the strain that carries a wave also breaks the rock it
travels through, and the broken rock carries the next wave differently.
The continuum damage-breakage rheology describes that feedback with two
internal variables, damage and breakage, and a stress that depends on them;
the model is written in strain rather than stress, because a stress that is a
nonlinear function of the state cannot be the state.
It is meant for the damage zone around a fault rather than for the fault
itself.
A full documentation can be found in :ref:`damage`.

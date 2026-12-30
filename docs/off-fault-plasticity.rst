..
  SPDX-FileCopyrightText: 2026 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _off-fault-plasticity:

Off-fault plasticity
====================

A solid can yield where the stress exceeds a strength that grows with the pressure on it. SeisSol
takes the yield criterion of Drucker and Prager for that, with a limit in tension if one is given, and
lets the stress beyond the yield relax (`Wollherr et al., 2018
<https://doi.org/10.1093/gji/ggy213>`_). :ref:`tpv-13` is an example.

The yield
---------

The waves change the stress from an initial one. With the sum :math:`\sigma` of both, where
compression is negative, its mean, its deviator and the norm of the deviator,

.. math::

   \sigma_m = \tfrac{1}{3} \sigma_{ii}, \qquad
   s_{ij} = \sigma_{ij} - \sigma_m \delta_{ij}, \qquad
   \tau = \sqrt{\tfrac{1}{2} s_{ij} s_{ij}},

a point yields where :math:`\tau` exceeds

.. math::

   \tau_c = \max(0,\; c \cos\phi - \sigma_m \sin\phi)

with the cohesion :math:`c` and the angle of friction :math:`\phi`. In every time step
:math:`\Delta t`, after the waves, the part of :math:`\tau` beyond :math:`\tau_c` falls by the factor
:math:`\exp(-\Delta t / T_v)`, or goes away as a whole for :math:`T_v = 0`; the mean stress stays.
The released stress :math:`\Delta\sigma` turns into plastic strain,
:math:`\Delta\epsilon^p = -S : \Delta\sigma` with the compliance :math:`S` of the solid, i.e.
:math:`-\Delta\sigma / (2\mu)` in an isotropic one. The accumulated plastic strain :math:`\eta` grows
by :math:`\sqrt{\tfrac{1}{2} \Delta\epsilon^p_{ij} \Delta\epsilon^p_{ij}}`.

SeisSol does so at points of each cell; the build parameter ``PLASTICITY_METHOD`` chooses them (see
:ref:`build_parameters`).

.. _plasticity-tension:

The limit in tension
--------------------

By the criterion above, a solid without shear stress bears any tension, and one with a cohesion bears
shear stresses up to a tension of :math:`c \cot\phi`, mostly far more than a rock does. The parameter
``tensionCutoff`` gives the largest mean stress :math:`T \geq 0` that the solid bears: 0 if it bears no
tension at all, or a third of its strength in uniaxial tension, since a pull along one direction has
a third of it as its mean stress. Where :math:`\sigma_m` exceeds :math:`T`, the point yields as well,
and

- :math:`\sigma_m - T` falls by the same factor :math:`\exp(-\Delta t / T_v)` in every time step,
- the shear stress goes back to the strength under the mean stress that is left, :math:`\tau_c =
  \max(0,\; c \cos\phi - \min(\sigma_m, T) \sin\phi)`.

The solid opens: the plastic strain then is no deviator any more, and a mean stress :math:`\Delta
\sigma_m` that is released adds :math:`\Delta\sigma_m / (3 K)` to its normal components, with the bulk
modulus :math:`K` of an isotropic solid. It counts for :math:`\eta` and the plastic moment as every
other plastic strain. SeisSol does not remember that the solid has opened: once it is compressed
again, the pressure on it rises at once, without closing it first, and its strength in tension stays
the same.

Setting it up
-------------

The section ``equations`` of the parameter file has the parameters

- ``Plasticity``: 1 turns the plasticity on.
- ``Tv``: the relaxation time :math:`T_v` in seconds; 0.1 if not given.
- ``PlasticityFileName``: the easi file with the parameters below. Without it, they come from
  ``MaterialFileName``.
- ``PlasticityPointwise``: 0 takes the parameters below at the barycenter of a cell, instead of at
  each of its points.
- ``PlasticityDisabledGroups``: the groups of the mesh, separated by commas, whose cells do not
  yield.
- ``AttenuationStrain``: ``'total'`` (the default) or ``'elastic'``, for viscoelastic cells; see
  below.

The easi file gives the cohesion ``plastCo`` in Pa, the coefficient of friction ``bulkFriction``,
which is :math:`\tan\phi`, and the initial stress ``s_xx``, ``s_yy``, ``s_zz``, ``s_xy``, ``s_yz``
and ``s_xz`` in Pa. It may give the ``tensionCutoff`` in Pa too; without it, or where it is ``.inf``,
there is no limit in tension.

The solids
----------

The cells of all solids can yield. Those of a fluid (acoustic, viscoacoustic) take no part, and their
material file need not define the parameters of the plasticity.

**Anisotropic.** The yield criterion is the one above, and the relaxation scales the deviator of the
stress down as in an isotropic solid. The plastic strain follows from the released stress by the
compliance of the anisotropic solid, the inverse of its stiffness; it need not be a deviator, even
without a limit in tension. The plastic moment of the :doc:`energy-output` takes the mean shear modulus.

**Poroelastic.** The solid yields by its effective stress :math:`\sigma_{ij} + p \delta_{ij}`: the
pressure :math:`p` of the fluid in the pores carries a part of the load, and the strength falls as it
rises. SeisSol adds the pressure of the waves; the initial stress of the easi file has to be an
effective one, which contains the initial pressure in the pores already. With a limit in tension, a
pressure in the pores can open the solid. The yielding leaves the pressure as it is: the pores take
the part :math:`\alpha` (Biot's coefficient) of the plastic change in volume.

**Viscoelastic.** The mechanisms of the :ref:`attenuation` take stress off a solid for its strain,
and ``AttenuationStrain`` says for which one:

- With ``'total'``, for the plastic strain as well. Where a solid keeps yielding, its stress then
  falls below the yield stress, the further, the more it yields and the lower its quality factor is.
- With ``'elastic'``, only for the strain that is not plastic. What yields keeps the yield stress, but
  for the share of the elastic strain that relaxes.

An example: a shear up to ten times the strain at the yield, within one second, which then stays for
nine seconds, with mechanisms from 0.05 to 5 Hz. The stress at the end, over the yield stress, is

.. list-table::
   :header-rows: 1

   * - :math:`Q_s`
     - ``'total'``
     - ``'elastic'``
   * - 20
     - 0.26
     - 0.93
   * - 50
     - 0.67
     - 0.97
   * - 100
     - 0.83
     - 0.99
   * - 300
     - 0.94
     - 1.00

Output
------

The wave field output writes the plastic strain and :math:`\eta` (``iPlasticityMask``, see
:doc:`wave-field-output`), and the energy output the plastic moment (:doc:`energy-output`). The cases
``plasticity-*`` of the :doc:`verification-suite` hold both against exact solutions.

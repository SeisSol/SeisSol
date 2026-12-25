..
  SPDX-FileCopyrightText: 2022 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Breaking changes in backward compatibility
==========================================

To keep up-to-date with changes in compute-centers and geoscientists' needs, breaking changes sometimes needed to be introduced in SeisSol.

All breaking changes for version 0.9.0 and later are listed here.

Energy Output
~~~~~~~~~~~~~
(since 0.9.0, `#531 <https://github.com/SeisSol/SeisSol/pull/531>`_, April 2022)

Since we merged GitHub pull request `#531 <https://github.com/SeisSol/SeisSol/pull/531>`_ (April 2022), the seismic moment time history output,
from which the moment rate can be post-processed, is integrated into the energy output (see :ref:`energy_output`).
Therefore, the parameters `magnitude_output_on`, `energy_rate_output_on` and `energy_rate_printtimeinterval` have been removed from the `DynamicRupture` namelist in the main parameter file.

C++ dynamic rupture implementation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
(1.0.0 to 1.3.2, since `#625 <https://github.com/SeisSol/SeisSol/pull/625>`_, September 2022)

While porting dynamic rupture to C++, we changed a few parameter names to make things more consistent.
The new dynamic rupture implementation has been merged in September 2022 (GitHub pull request `#625 <https://github.com/SeisSol/SeisSol/pull/625>`_).
The linear slip weakening friction laws FL=2 (nucleation by stress increase) and FL=16 (forced time rupture nucleation) have been merged (the new friction law is FL=16; but FL=2 will be accepted as input after `#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_).
Because of this change, FL=16 now requires nucleation stress or tractions to be specified in the fault-specific yaml file.

Parameter file (`parameters.par`):

+-----------------+-------------------------------------------------------------------------------------------------+
| old             | new                                                                                             |
+=================+=================================================================================================+
| ``0d0``         | ``0.0`` (only until `#1173 <https://github.com/SeisSol/SeisSol/pull/1173>`_)                    |
+-----------------+-------------------------------------------------------------------------------------------------+
| ``v_star``      | ``pc_vStar`` (only until `#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_)               |
+-----------------+-------------------------------------------------------------------------------------------------+
| ``L``           | ``pc_prakashLength`` (only until `#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_)       |
+-----------------+-------------------------------------------------------------------------------------------------+
| ``mu_w``        | ``rs_muW`` (only until `#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_)                 |
+-----------------+-------------------------------------------------------------------------------------------------+
| ``alpha_th``    | ``tp_thermalDiffusivity`` (only until `#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_)  |
+-----------------+-------------------------------------------------------------------------------------------------+
| ``rho_c``       | ``tp_heatCapacity`` (only until `#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_)        |
+-----------------+-------------------------------------------------------------------------------------------------+
| ``tp_lambda``   | ``tp_undrainedTPResponse`` (only until `#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_) |
+-----------------+-------------------------------------------------------------------------------------------------+
| ``initemp``     | ``tp_iniTemp`` (only until `#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_)             |
+-----------------+-------------------------------------------------------------------------------------------------+
| ``inipressure`` | ``tp_iniPressure`` (only until `#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_)         |
+-----------------+-------------------------------------------------------------------------------------------------+

Fault-specific yaml file (`fault.yaml`):

+-------------------------------+---------------------------------------------------------------------------------------------------+
| old                           | new                                                                                               |
+===============================+===================================================================================================+
| ``RS_sl0``                    |  ``rs_sl0`` (only until `#1427 <https://github.com/SeisSol/SeisSol/pull/1427>`_)                  |
+-------------------------------+---------------------------------------------------------------------------------------------------+
| ``alpha_hy``                  |  ``tp_hydraulicDiffusivity`` (only until `#1427 <https://github.com/SeisSol/SeisSol/pull/1427>`_) |
+-------------------------------+---------------------------------------------------------------------------------------------------+
| ``TP_half_width_shear_zone``  |  ``tp_halfWidthShearZone`` (only until `#1427 <https://github.com/SeisSol/SeisSol/pull/1427>`_)   |
+-------------------------------+---------------------------------------------------------------------------------------------------+
| ``Ts0``                       |  ``T_s`` (only until `#1427 <https://github.com/SeisSol/SeisSol/pull/1427>`_)                     |
+-------------------------------+---------------------------------------------------------------------------------------------------+
| ``Td0``                       |  ``T_d`` (only until `#1427 <https://github.com/SeisSol/SeisSol/pull/1427>`_)                     |
+-------------------------------+---------------------------------------------------------------------------------------------------+
| ``Pn0``                       |  ``T_n`` (only until `#1427 <https://github.com/SeisSol/SeisSol/pull/1427>`_)                     |
+-------------------------------+---------------------------------------------------------------------------------------------------+
| ``RS_f0``                     |  ``rs_f0`` (only until `#1540 <https://github.com/SeisSol/SeisSol/pull/1540>`_)                   |
+-------------------------------+---------------------------------------------------------------------------------------------------+
| ``RS_b``                      |  ``rs_b`` (only until `#1540 <https://github.com/SeisSol/SeisSol/pull/1540>`_)                    |
+-------------------------------+---------------------------------------------------------------------------------------------------+
| ``RS_muw``                    |  ``rs_muw`` (only until `#1540 <https://github.com/SeisSol/SeisSol/pull/1540>`_)                  |
+-------------------------------+---------------------------------------------------------------------------------------------------+

FORTRAN Removal
~~~~~~~~~~~~~~~

(since 1.1.0, `#829 <https://github.com/SeisSol/SeisSol/pull/829>`_, April 2023)

All FORTRAN had been removed; and several parameters have been deprecated.
However, all previous configuration files continue working.

Relative Paths
~~~~~~~~~~~~~~

(since 1.2.0, `#1156 <https://github.com/SeisSol/SeisSol/pull/1156>`_, August 2024)

SeisSol now looks for all paths in the parameter file first relatively to the parameter file,
and only then relative to the execution directory. This rule does not apply for the output directory.

Before this change, also all other paths were only viewed relative to the execution directory.

For absolute paths, nothing has changed.

DR Traction Computation
~~~~~~~~~~~~~~~~~~~~~~~

(since 1.1.0, `#895 <https://github.com/SeisSol/SeisSol/pull/895>`_, September 2023)

There was an adjustment in the Rate-and-State friction law computation; thus the results differ slightly between 1.0.1, and 1.1.0 onwards for the CPU computation.
The adjustment was propagated to the GPU implementation after 1.3.0.

The respective `commit <https://github.com/SeisSol/SeisSol/commit/73b284b7a8a2323170766f3ab594312a31f514c1>`_
updated the CPU implementation; the GPU implementation was updated by
`#1288 <https://github.com/SeisSol/SeisSol/pull/1288>`_.

Potency and Seismic Moment Quadrature
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

(since before 0.9.0, `#527 <https://github.com/SeisSol/SeisSol/pull/527>`_, April 2022)

The potency and the seismic moment were computed by averaging the value over all points.
Now, to make the integration more exact, they are instead weighed by the quadrature rule
the underlying DR implementation uses. As a result, the computed seismic moment and magnitude
may slightly change compared to before.

Free-surface displacement in checkpoints
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
(since 2.0.0)

A checkpoint identified the faces of the free surface by the cell number local to
the rank that wrote it, which names different cells on different ranks. On a
restart, faces could therefore receive the displacement of another face; with
the partitioning unchanged this affected a few faces at the rank boundaries,
with a different one most of them. The faces are now identified by the global
cell id, and a restart reproduces the displacement exactly. Checkpoints written
before cannot restore it correctly.

Plastic strain in checkpoints
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0, `#1658 <https://github.com/SeisSol/SeisSol/pull/1658>`_)

With plasticity, the checkpoint record ``pstrain`` held the plasticity parameters of the cells
instead of their plastic strain, so a restarted run continued with the plastic strain and
:math:`\eta` reset to zero. The record now holds the plastic strain.
Checkpoints of simulations with plasticity written before this change cannot be restored.

Thermal pressurization
~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

SeisSol stops with an error if ``thermalPress = 1`` is set with a friction law other than the
rate-and-state ones (FL=3, 4, 7 and 103). It used to ignore the parameter, although the log said
``Thermal pressurization: on``; ``thermalPress = 0`` gives the results of before.

It also stops if the hydraulic and the thermal diffusivity are equal, or too close to each other (12 %
in single precision, about ten digits in double precision), at a point of the fault. The pore pressure
there used to be inaccurate, or not a number.

The pore pressure on a fault in a porous medium
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

In a poroelastic medium, the friction acts on the effective normal stress, to which the pore pressure
on the fault belongs: that of the initial state and of the nucleations (``p`` and ``nuc_p`` in the
fault file) and that of the waves. The slip rates and the shear tractions of the fault output
(``SRs``, ``SRd``, ``T_s``, ``T_d``, ``Ts0`` and ``Td0``) used to leave it out, so that they did not
agree with the slip and the peak slip rate next to them. The normal stress and the normal velocity
(``P_n``, ``Pn0`` and ``u_n``) used the impedances of an elastic medium, and take those of the porous
medium now.

The initial state variable of the rate-and-state laws and the initial strength of the Prakash-Clifton
regularization (FL=6) used to leave the pore pressure out as well, so that the rupture changes with
these laws where the initial state or a nucleation in effect at the start has one. In all other
media, the results stay (see :ref:`faults-in-porous-media`).

The numerical flux next to the fault on several ranks
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

``numfluxnearfault`` holds for both sides of a face where one of the two cells has a dynamic rupture
face, on any number of ranks. Where only the cell on another rank touched the fault, a rank used to
take ``numflux`` for its side of the face, and the other rank ``numfluxnearfault``. Runs with dynamic
rupture on several ranks whose two fluxes differ change at those faces.

The Godunov flux in anisotropic media
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

In the Godunov flux of an anisotropic medium, the coefficient :math:`c_{46}` stood where
:math:`c_{56}` belongs. The flux damped the waves at a face not quite as it should then, and the
results of anisotropic media change. That holds for a medium whose axis of symmetry is a coordinate
axis as well, since the two coefficients count in the coordinates of each face: in a transversely
isotropic medium with a vertical axis and 10 to 20 percent of anisotropy, the Godunov states at
faces of random directions were off by 1.6 percent (median) and by up to 4.3 percent.

The Rusanov flux between two materials
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

At the faces between two materials, the Rusanov flux (``numflux`` or ``numfluxnearfault``) damps the
jumps of what is continuous there in the exact solution: the traction, the velocity and the strain in
the plane of the face (in a fluid: the pressure, the normal velocity and the momentum along the
face). It used to damp the jumps of all quantities as within one material, also of the stresses in
the plane of the face, which differ between the materials. That disturbed the stresses in the cells
at such faces, and waves could grow without bound: in a periodic bar whose wave speeds differ by a
factor of two, the energy grew by 16 percent every 3750 time steps (order 4, CFL 0.5). Between two
different poroelastic materials, the Rusanov flux is now the Godunov flux. An initial condition with
the same stress in solids of different stiffness, whose strains differ then, does not stay as it is
with the Rusanov flux any more; with the Godunov flux, it does.

Within one material, the results stay, except in viscoelastic media. There, the memory variables now
follow what the damping does to the stresses; without that, they drifted away from the strain, and the
energy that the strain stores could rise for a while. The velocities and the stresses change slightly:
in our tests, the error of a plane wave by at most four percent of itself, and the energies of a run
that started from noise by at most 0.3 percent (order 6, :math:`Q_s = 10`). For the Godunov flux,
which is the default, all results stay.

The viscoelastic equations
~~~~~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

``EQUATIONS=viscoelastic2`` is now called ``viscoelastic``; the former name still works. The deprecated
equations that had the name ``viscoelastic`` before, with the memory variables among the quantities,
are gone.

The names of the executables
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

The executables are named after what they compute,
``seissol-<equations>[-m<mechanisms>]-o<order>-<f32|f64>[-s<fused simulations>]``, and the proxy is
called ``proxyseissol-...``. Scripts that start SeisSol by name have to follow:

+------------------------------------------------+--------------------------------------------+
| old                                            | new                                        |
+================================================+============================================+
| ``SeisSol_Release_dhsw_6_elastic``             | ``seissol-elastic-o6-f64``                 |
+------------------------------------------------+--------------------------------------------+
| ``SeisSol_Release_sgfx90a_hip_6_elastic``      | ``seissol-elastic-o6-f32``                 |
+------------------------------------------------+--------------------------------------------+
| ``SeisSol_Release_dskx_4_viscoelastic2``       | ``seissol-viscoelastic-m3-o4-f64``         |
+------------------------------------------------+--------------------------------------------+
| ``SeisSol_proxy_Release_dhsw_6_elastic``       | ``proxyseissol-elastic-o6-f64``            |
+------------------------------------------------+--------------------------------------------+

The build type and the architecture are no part of the names any more. ``CUSTOM_BINARY_SUFFIX``
appends a text to them, e.g. to install builds for CPUs and for GPUs next to each other.
``NEW_BINARY_NAMING=OFF`` keeps the former names.

The names of the energies
~~~~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

Three quantities of the energy output (``<prefix>-energy.csv``) were named after a sum of which they
are only one part. They carry the name of what they contain now (see :ref:`energy_output`); the
values are unchanged.

+--------------------------+------------------------------------+
| old                      | new                                |
+==========================+====================================+
| ``elastic_energy``       | ``elastic_strain_energy``          |
+--------------------------+------------------------------------+
| ``acoustic_energy``      | ``acoustic_potential_energy``      |
+--------------------------+------------------------------------+
| ``gravitational_energy`` | ``gravitational_potential_energy`` |
+--------------------------+------------------------------------+

The log follows: ``Elastic mechanical energy``, ``Acoustic mechanical energy`` and ``Gravitational
potential energy``, with ``kinetic`` for the share that was printed as ``kinematic``.

The XDMF output of fused simulations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

In builds with several fused simulations, the XDMF output of the wave field and of the free surface
holds the first simulation. It used to mix the values of all of them, and was not usable.

The names of the output files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

Every mesh output is named after the part of the mesh it covers, in the XDMF and in the VTKHDF format
alike. Four names change with that:

+----------------------------------------------+------------------------------------+
| old                                          | new                                |
+==============================================+====================================+
| ``<prefix>.xdmf``                            | ``<prefix>-volume.xdmf``           |
+----------------------------------------------+------------------------------------+
| ``<prefix>-wavefield-<step>.vtkhdf``         | ``<prefix>-volume-<step>.vtkhdf``  |
+----------------------------------------------+------------------------------------+
| ``<prefix>-free-surface-<step>.vtkhdf``      | ``<prefix>-surface-<step>.vtkhdf`` |
+----------------------------------------------+------------------------------------+
| ``<prefix>-fault-elementwise-<step>.vtkhdf`` | ``<prefix>-fault-<step>.vtkhdf``   |
+----------------------------------------------+------------------------------------+

The data next to the first of them follow, e.g. ``<prefix>-volume_cell.h5`` in place of
``<prefix>_cell.h5``.

The text files of the receivers have no rank in their names any more:
``<prefix>-receiver-00001.dat`` and ``<prefix>-faultreceiver-00001.dat`` in place of
``<prefix>-receiver-00001-00000.dat`` and ``<prefix>-faultreceiver-00001-00000.dat``.

The version of easi
~~~~~~~~~~~~~~~~~~~

(since 2.0.0)

SeisSol does not build with easi 1.5.0 to 1.7.0 any more, since these versions compute some functions
in ``!FunctionMap`` incorrectly. Use easi 1.7.1 or later, see :ref:`refused_easi`.

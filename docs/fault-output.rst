..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _fault_output:

Fault output
============

Introduction
------------

There are two primary methods for visualizing on-fault rupture dynamics:

1. Evaluation of rupture characteristics at specific on-fault locations via ASCII receiver files
2. Visualization across the entire fault surface with files that can be opened with ParaView

While threads or nodes can be allocated to write the ParaView output  (see :ref:`asynchronous-output`), it is typically not required.

The settings of the two fault outputs can also go into sections of their own, ``OutputFault`` and
``OutputFaultReceivers`` (see :ref:`output-blocks`).

DynamicRupture Namelist OutputPointType Configuration
-----------------------------------------------------

The output type generated is determined by the **OutputPointType** variable in the DynamicRupture namelist. Here is an example of how to configure it:

.. code-block:: Fortran

  &DynamicRupture
  OutputPointType = 4
  /

**OutputPointType** determines the type of output:

| 0 : No output
| 3 : ASCII fault receivers
| 4 : ParaView file
| 5 : Both ASCII fault receivers and ParaView file

The ParaView output takes the solution next to the fault from the degrees of freedom of its cells at the end of the step at the time of the output, the ASCII fault receivers from the prediction of the step, its expansion in time, at their own times.
At the same time and place, the two agree up to the error of the discretization, not to the rounding.

.. _paraview_output:

Configuring ParaView output
---------------------------

You can adjust the ParaView output using the Elementwise namelist. Here is an example of how to do this:

.. code-block:: Fortran

  &Elementwise
  printtimeinterval_sec = 1.0
  OutputMask = 1 1 1 1 1 1 1 1 1 1 1 1 0 !described herafter
  refinement_strategy = 1 ! or 2
  refinement = 1
  vtkorder = -1
  timeseries = 'snapshot'
  /

printTimeInterval_Sec
~~~~~~~~~~~~~~~~~~~~~

- Output is generated every **printtimeinterval_sec**.

extraTimes
~~~~~~~~~~

- **extratimes** lists further times (in s) to generate output at, separated by spaces, e.g. ``extratimes = 0.25 1.3 2.75``. By default, there are none.
- The output every **printtimeinterval_sec** stays as it is. The wavefield and the free surface have lists of their own, see :ref:`output_times`.

refinement
~~~~~~~~~~

The **refinement** variable determines how the output mesh is created:

- refinement = 0 outputs a single triangle for each mesh cell. The unknowns are calculated at the center of each cell.
- refinement = 1 subdivides each triangle into 3 or 4 subtriangles, depending on the refinement_strategy. A higher refinement value will further subdivide each subtriangle.

- refinement_strategy = 1 divides each triangle into 3 triangles, all sharing the triangle barycenter as a node.
- refinement_strategy = 2 divides each triangle into 4 triangles.

.. _fault-output-mask:

OutputMask
~~~~~~~~~~~

The **OutputMask** variable allows you to select specific unknowns for visualization. You can toggle the output writing of each unknown by changing its corresponding bit in the OutputMask array.

Here's what each bit in the OutputMask array represents:

1. **SRs** and **SRd**: Slip rates in along-strike and along-dip directions
2. **T_s**, **T_d**: Shear stress in strike and dip directions, **P_n**: Normal stress
3. **u_n**: Fault normal velocity. It is the same on both sides, unless the fault :ref:`opens<fault-opening>`; then it is the one of the plus side, on which the reference point lies
4. **Mud**: Current effective friction coefficient, **StV**: State variable for RS friction
5. **Ts0**,\ **Td0**,\ **Pn0**: Total shear and normal stresses, including initial stresses
6. **Sls** and **Sld**: Fault slip in along-strike and -dip directions
7. **Vr**: Rupture velocity, :math:`1/|\nabla t_r|` of the rupture times of the Gauss points of the face, once the rupture has reached all of them, 0 before. Where it reaches them all at once, as where the rupture nucleates, the gradient is rounding, and **Vr** may be arbitrarily large.
8. **ASl**: Accumulated slip
9. **PSR**: Peak slip rate
10. **RT**: Rupture time, the time at which the slip rate (together with the opening rate, if the fault :ref:`opens<fault-opening>`) exceeds 1 mm/s, interpolated linearly between the time points of the friction solve. A point that slips from the start of the simulation on has a rupture time of 0.
11. **DS**: Dynamic stress time. With LSW, the time at which ASl>D_c, interpolated linearly over the interval over which a sub-step integrates the slip. With RS, the time at which mu <= mu_w + 0.05 (f0 - mu_w), interpolated like the rupture time, but not before it. DS and RT give the width of the cohesive zone, which a run also reports at its end (see :ref:`cohesive-zone`).
12. **P_f** and **Tmp**: Only with thermal pressurization, pore pressure and temperature; with the :ref:`dilatancy of the shear zone<dilatancy>` alone, **P_f** is the change of the pore pressure, and **Tmp** stays zero
13. **Gap**, **OpR** and **AOp**: Only for faults that :ref:`open<fault-opening>` (zero for others), the width of the gap between the two sides, the opening rate (negative while the gap closes), and all the opening so far

A mask with fewer entries leaves the remaining unknowns out.

With thermal pressurization, **P_n** and **Pn0** are the effective normal stress: they include the pore pressure **P_f**, which SeisSol keeps in the sign convention of the stresses, as :math:`-p` for a pore fluid pressure :math:`p`.
**P_f** starts at :code:`tp_iniPressure` and decreases as the shear heating pressurizes the fluid, and **Pn0** is the total normal stress minus **P_f** (see :ref:`thermal pressurization<thermal-pressurization>`).
The dilatancy of the shear zone goes into them in the same way: **P_f** increases while the slip opens pores.

In a poroelastic medium, **P_n** and **Pn0** do not include the pore pressure of the medium, although the friction acts on the normal stress with it (see :ref:`faults in porous media<faults-in-porous-media>`).
The strength of the fault is therefore not **Mud** times **Pn0** there.
It is not with :ref:`strengthNormalStress = 'average' or 'linear'<strength-normal-stress>` either: **P_n** and **Pn0** are the normal stress at the point, and the strength takes a fit of its changes over the face.
With the :ref:`regularization after Prakash and Clifton<prakash-clifton>`, the strength follows **Mud** times **Pn0** with a delay.
With the :ref:`viscous flow of the shear zone<viscous-flow>`, **Mud** is the total strength over the effective normal stress, while **DS** refers to the friction coefficient of the rate-and-state law alone.

Tractions of kinematic sources
------------------------------

The imposed slip rates (:code:`FL=33`, :code:`34` and :code:`35`) prescribe the slip rate instead of solving for the traction.
**T_s** and **T_d**, and with them **Ts0** and **Td0**, are then the shear tractions of the Godunov state, the traction that a point would carry if it did not slip at that instant.
They contain the stress changes that reach the point from elsewhere on the fault, but not the drop :math:`\eta V` that its own slip rate :math:`V` causes, where :math:`\eta = (1/Z^+ + 1/Z^-)^{-1}` and :math:`Z = \rho c_s` are the shear impedances on both sides of the fault.
On an infinite planar fault that slips uniformly, nothing arrives from elsewhere, and they keep their initial values while the traction on the fault is the initial one reduced by :math:`\eta V`.
**P_n** and **Pn0**, in contrast, are the normal traction on the fault, which in an anisotropic medium the imposed slip changes as well.

Initial fault tractions
-----------------------

It is worth noticing that **Ts0**,  **Td0**, and  **Pn0** outputted at t=0s are the initial tractions after a first step through the friction routines.
In particular, if the shear traction read in the input files locally exceeds fault strength, the outputted traction at t=0s is reduced compared with the one read in the input files.
To visualize the initial shear tractions (or any other parameters, e.g. d_c) given in the easi file, the script `evaluate_ini_model_parameters_easi.py <https://github.com/SeisSol/SeisSol/blob/master/preprocessing/science/evaluate_ini_model_parameters_easi.py>`__ can be used. It depends on the `easi python bindings <https://easyinit.readthedocs.io/en/latest/python_bindings.html>`__.

.. code-block:: bash

    ./read_ini_fault_parameter.py output/data-fault.xdmf fault.yaml --ref_vector " -0.1,0,-1.0"



seissolxdmf python module
-------------------------

You can read SeisSol ParaView files (XDMF/Hdf5 or XDMF/binary files, describing the fault outputs and the free-surface outputs and the volume wavefield outputs) using our Python module **seissolxdmf**. Find it on PyPi at: `seissolxdmf <https://pypi.org/project/seissolxdmf/>`__.

.. _fault_receivers:

Ascii fault receivers
---------------------

To generate ASCII receiver files, configure the **Pickpoint** namelist as in this example:

.. code-block:: Fortran

  &Pickpoint
  pickdt = 0.005
  OutputMask = 1 1 1 1 1 1 1 1 1 1 1 1 0 !described herafter
  nOutpoints = 24
  PPFileName = 'fault_receivers.dat'
  format = 'csv'
  /

``format`` chooses between one text file per receiver (``'csv'``, the default)
and a single table holding all of them (``'hdf5'``), see `HDF5 fault
receivers`_ below. Either way, a write takes the samples since the last one, at
the start of the run, every **outputinterval** seconds (by default, never) and
at its end. The files get written like those of the other outputs: with an
asynchronous mode of the output (see :ref:`asynchronous-output`), by a thread or
a rank of their own, and the time stepping does not wait for the file system.

The receivers take a sample at the start of the simulation, every **pickdt** seconds after it
(at the multiples of **pickdt**), and at its end. The time step of a fault face evaluates the
samples that fall into it from the space-time prediction of its cells, with the friction state
interpolated linearly between the start and the end of the step; events such as the rupture count
from the time they happened. So all receivers sample at the same times, whichever time cluster
their face belongs to.

Without **pickdt**, the receivers sample every **printtimeinterval** time steps of the finest time
cluster that holds fault faces, counted from time zero (default: every such time step).

``PPFileName`` lists the positions of the receivers, one per line. A receiver goes to the closest one
of the fault faces that it lies on, or over or under along their normal, however far, and is moved
onto that face. A position that lies over none of the faces is an error.

The text files
~~~~~~~~~~~~~~

Every receiver has a file of its own, ``-faultreceiver-00001.dat`` and so on,
numbered by its line in ``PPFileName``. Its header names the columns and states
where the receiver sits and the stress the fault starts out under there, rotated
into the strike and dip directions:

::

  TITLE = "Temporal Signal for fault receiver number 1"
  VARIABLES = "Time" ,"SRs" ,"SRd" ,"T_s" ,"T_d" ,"P_n" ,...
  # x1                    ...
  # x2                    ...
  # x3                    ...
  # face-global-id        ...
  # plus-cell-global-id   ...
  # plus-face-side        ...
  # minus-cell-global-id  ...
  # minus-face-side       ...
  # P_0                   ...
  # T_s                   ...
  # T_d                   ...

followed by a row per sample. ``T_s``, ``T_d`` and ``P_n`` are the change of the
tractions; adding ``T_s``, ``T_d`` and ``P_0`` of the header gives the total.

With several simulations (fused ones, or more with ``SimCount``), a sample takes
a row per simulation, and the second column, ``SimulationIndex``, says which
one, counted from zero. The lines
``P_0``, ``T_s`` and ``T_d`` of the header then hold a value per simulation, in
the same order. SeisSol used to write a column per quantity and simulation
instead (``SRs-1``, ``SRs-2``, ...); ``postprocessing/science/widen_fused_receivers.py``
converts the files to that layout for tools that expect it.

.. _outputmask-1:

OutputMask
~~~~~~~~~~

This is the same as for the ParaView output.

HDF5 fault receivers
~~~~~~~~~~~~~~~~~~~~

Setting ``format = 'hdf5'`` in the ``Pickpoint`` section writes all receivers
into a single file, ``-faultreceivers.h5``, instead of one text file each.

A row of that table is **one receiver of one simulation**, as a sample of a
run of several simulations is a row per simulation in the text files, and what their header
states about a receiver becomes a column beside the table. The layout is the one
of the off-fault receivers, described under :ref:`off_fault_receivers`, with
these columns:

::

  /faultreceivers/Index            (receivers, 2)   group and row within that group
  /faultreceivers/ReceiverId       (receivers,)     the receiver's number
  /faultreceivers/SimulationIndex  (receivers,)     which simulation the row holds
  /faultreceivers/FaceId           (receivers,)     the fault face, globally
  /faultreceivers/PlusCellId       (receivers,)     the cell on the plus side
  /faultreceivers/PlusFaceSide     (receivers,)     and its local face number
  /faultreceivers/MinusCellId      (receivers,)     the cell on the minus side
  /faultreceivers/MinusFaceSide    (receivers,)     and its local face number
  /faultreceivers/Coordinates      (receivers, 3)   where the receiver sits
  /faultreceivers/InitialStress    (receivers, 3)   P_0, T_s and T_d of the text header

The quantities of a sample are ``Time`` followed by the components the
``OutputMask`` turned on.

With local time stepping, the clusters a rank holds do not all cache the same
number of samples between two writes, while the table has one sample axis for
all of them. The count is therefore agreed across the ranks, and the receivers
that cached fewer samples leave the rest of their column at a quiet ``NaN`` --
which a reader can drop, unlike a zero it could not tell from a measurement.

``samplechunk`` in the same section sets the storage chunking along the sample
axis, as :code:`receiversamplechunk` does for the off-fault receivers.

High-Order VTKHDF Output
~~~~~~~~~~~~~~~~~~~~~~~~

The high-order elementwise output can be enabled by setting ``vtkorder`` in the ``elementwise`` section to a positive value, corresponding to the order of the output polynomial per cell.

File groupings
~~~~~~~~~~~~~~

``timeseries`` in the ``elementwise`` section overrides ``outputtimeseries`` for
the fault output, so that it can be written as one file for the whole run while
the other outputs stay one file per step, or the other way round. It takes
effect only with a ``vtkorder`` set; see :ref:`io_infrastructure` for what the
groupings are.

Cell fields
~~~~~~~~~~~

Beside the quantities, every cell of the elementwise output carries:

``fault-tag``
  the tag the mesh gave this fault face (see the fault tagging page). Several faces
  carry the same tag, and a mesh that tags nothing leaves it at its default.

``global-id``
  an identifier of the face, unique across the mesh

``partition``
  the rank that computed the cell

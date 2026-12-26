..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _parameter-file:

Parameter file
==============

General information
-------------------

The parameter file in SeisSol is based on the Fortran NAMELIST format.
The file is divided into different sections. Each section has a set of configuration parameters that influences the
execution of SeisSol. Each configuration parameter can be one of the
following:

-  **Integer**
-  **Float**
-  **Array** Arrays can contain integers or floats and have a fixed
   size. The elements are separated by spaces (``1 2 3 4``)
-  **String**
-  **Path** A path references a file or a directory and is given as a
   string in the parameter file with additional restrictions. A path might be absolute or relative to the starting directory of the execution.
-  **Path prefix** Path prefixes are similar to paths. However, SeisSol
   will automatically append a filename extension or other suffixes
   (e.g. "-fault"). SeisSol creates the directory of the output prefix
   (``OutputFile``), with its parents, if it does not exist yet; e.g. for
   "runs/a/output/data", it creates "runs/a/output".


.. _parameter-overrides:

Overriding parameters on the command line
-----------------------------------------

``--set section.field=value`` gives a parameter on the command line in place of the
value in the parameter file; it can be given several times, and a later one wins
over an earlier one. Section and field are written as in the parameter file, in any
case, and the value is read as if it stood there, quotes and Fortran exponents
included:

.. code-block:: bash

    ./SeisSol_YOUR_CONFIGURATION parameters.par \
        --set output.outputfile=runs/strong-16/data \
        --set abortcriteria.endtime=2.5d0 \
        --set output.wavefieldoutput=0

That way, a series of runs can share one parameter file. A section the file does not
have is added. An override of a field SeisSol does not read is an error, unlike a
field in the file that SeisSol does not know, which only gives a warning: a
misspelt override would otherwise silently leave the run unchanged.

.. _parameter-check:

Checking a run before starting it
---------------------------------

``--check`` reads the parameter file and the overrides as a run does, but instead of
running, it checks what a run finds out only later, when it may have waited in a queue
for hours:

* that the files the parameters name exist, those that the run opens (the receiver
  file, e.g., only if the receiver output is on);
* that the YAML files among them, i.e. the easi models, parse;
* that the mesh opens, and how many cells and vertices it has;
* that the output directory can be written, or created;
* that the checkpoint given with ``-c`` exists;
* that the material is valid and that the scripts meet their checks, as far as that
  can be told before the run (see below), and that the files of their datasets exist.

It runs on one process, without MPI and without devices, e.g. on a login node with the
executable built for the compute nodes, provided that the login node can run it:

.. code-block:: bash

    ./SeisSol_YOUR_CONFIGURATION --check=check.json parameters.par \
        --set output.outputfile=runs/strong-16/data

An error in the parameters stops the check as it would stop the run; what the check
itself finds, it collects. The exit code is 0 if the run can start, 1 otherwise.
``--check=<file>`` writes a report as JSON, also when an error stops the check: its
``status`` is ``passed`` or ``failed``; ``problems`` lists what the check found;
``stoppedAt`` names the step an error stopped (``parameters``, ``files``, ``yaml``,
``mesh``, ``checkpoint``, ``output`` or ``scripts``), whose message is in the log;
``mesh`` has the ``cells`` and ``vertices`` of a PUML mesh, the ``lower`` and the
``upper`` corner of the box around it, and its ``groups``; ``files`` lists the files the
parameters name, whether they exist and whether the run opens them; ``output`` gives the
output directory, whether it is ``writable``, and which outputs are ``enabled``;
``scripts`` lists the scripts and what is known of their checks; the report has the
``build``, the ``invocation``, the ``configurations``, the ``endTime`` and the
``unknownFields`` of the parameter file as well.

The scripts of a run may have :ref:`checks <script_checks>`, and SeisSol has conditions
of its own on a material: a positive density, for example. ``--check`` reads the groups
of the cells and the box around the vertices from a PUML mesh, and the datasets from
their files, and derives from them, and from the simulated time, which values each
operation of a script can have. Every check is then one of three:

* It *holds*, whatever the point.
* It *fails*: it holds at no point, or, in the material file, not at some point in a
  cell. That is a problem, and the log gives the point.
* It is *open*. The run tests it at every point, as it would without ``--check``. The log
  says what stands in the way, e.g. a velocity, which may have any value, a dataset that
  depends on the time, or a division whose divisor may be zero.

What the box leaves open of a material file, the check looks for where the run evaluates
the material, in all cells of the mesh, or in about 100,000 of them, from all over it and
of every group. For example, this file gives no density in a ball around a point:

.. code-block:: text

    in x, y, z
    def r = sqrt((x - 10000) * (x - 10000) + y * y + (z + 8000) * (z + 8000))
    out def rho = if r < 1500 then 0 else 2670
    out def mu = 32.04e9
    out def lambda = 32.04e9

On a mesh of 445,591 cells, it takes a second to find that out:

.. code-block:: text

    The checks of sderiv:material.sderiv (equations.materialfilename): 2 hold, 1 fails.
    The material file sderiv:material.sderiv gives no valid material at
    x = 10151.744769921796, y = -18.091611888913633, z = -7908.666099926281, group = 1
    (and at 8320 more of the 6422528 points looked at): 0 < rho < inf does not hold.

An easi model is looked at as well, unless only easi can evaluate it (see
:ref:`scripts`), which the log says. The average of the material over a cell is tested in
the run only.

An entry of ``scripts`` has the ``parameter`` that names the script, its ``path`` and its
``checks``, each with its ``text``, the line it is ``from`` (or ``SeisSol``) and the
``verdict`` ``holds``, ``fails`` or ``open``; one that holds does so ``by`` ``proof`` or
``evaluation`` (at the points of the cells); the others have a ``point`` where it does
not hold or the ``reason`` why it is open. The entry of the material has the number of
``cells`` and ``points`` it was evaluated at, if it was, and ``unknown`` lists the
datasets whose values are not known.

Commented parameter file
------------------------

.. literalinclude:: parameters.par
   :language: fortran

Sections
--------

Additional, more detailed information on several sections are listed
here.

Dynamic rupture
~~~~~~~~~~~~~~~

Reference point
^^^^^^^^^^^^^^^

The slip rate is defined as the velocity difference between the two sides of
a fault, that is,

:math:`\Delta v=v^{+}-v^{-}`.

A practical issue is to define which side at an interface corresponds to
"+" and which one to "-". The reference point defines which side is
which and it is **crucial** to set it correctly.

The parameters ``XRef, YRef, ZRef`` define the coordinate vector of the
reference point, which we denote with **r**. Furthermore, the
``refPointMethod`` has to specified, whose effect is outlined in the
following.

1. | **refPointMethod=0**
   | In order to decide if a side of a fault is "+" or "-" we compute
     the vectors **n**, **x**, and **y** for a face of a tetrahedron,
     whose boundary condition indicates it to be part of the fault. The
     vector **n** is the face's normal, which always points outward with
     respect to the tetrahedron. The vector **x** is an arbitrary vertex
     of the face and the vector **y** is face's the missing vertex, that
     is, the vertex which belongs to the tetrahedron but not to the
     face.
   | We define
   | :math:`\text{isPlus}:=\left<\mathbf{r}-\mathbf{x},\mathbf{n}\right>\cdot\left<\mathbf{y}-\mathbf{x},\mathbf{n}\right>>0`
   | isPlus is only true whenever **r**-**x** and **y**-**x** point in
     the same direction (lie in the same half-space w.r.t. **n**).
   | This method works, as long as the sign of the first dot product is the
     same for all faces tagged as being part of the fault.
   | *Example:* One has a planar fault with normal **N** and an
     arbitrary point **z** on the plane. Then a good reference point
     would be **z**\ +\ **N**. In this case, **n**\ =\ **N** and
   | :math:`\left<\mathbf{z}+\mathbf{N}-\mathbf{x},\mathbf{n}\right>=\left<\mathbf{z}-\mathbf{x},\mathbf{N}\right>+\left<\mathbf{N},\mathbf{N}\right>=\left<\mathbf{N},\mathbf{N}\right>`
   | that is, the first dot product becomes independent of the face.

2. | **refPointMethod=1**
   | Here, **r** should be rather be called reference direction instead
     of reference point.
   | We define, with **n** again being a face's normal,
   | :math:`\text{isPlus}:=\left<\mathbf{r},\mathbf{n}\right>>0`
   | *Example:* One has a planar fault with normal **N**. Then a good
     reference direction would be **N**.

*Application Example:* Assume you have chosen a *enu* coordinate system
(x=east, y=north, z=up). Your fault is in the x-z-plane with y=0
(strike-slip fault) and you set the reference point to (0,10000,0) with
``refPointMethod=0``. Then, the faces with normal (0,+1,0) make up the
"+"-side. In this case, all vertices of the "+"-tetrahedron lie in the
half-space :math:`y\ge 0`.

In the fault output, a strike and dip direction is defined (see
``create_fault_rotationmatrix.f90``). For the normal (0,-1,0), one would
obtain (-1,0,0) as strike direction (west). Recalling the definition of
the slip rate, a positive slip rate indicates left-lateral motion.

Read the article `Left-lateral, right-lateral, normal,
reverse <Left-lateral,-right-lateral,-normal,-reverse>`__ for more
information.

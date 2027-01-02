..
  SPDX-FileCopyrightText: 2018 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

.. _a_first_example:

A first example
===============

This tutorial guides you through your first SeisSol simulation. We assume
that you have :ref:`compiled SeisSol <build_seissol>`. If you want to
explore its features rather than your installation, have a look at our `training
material <https://github.com/SeisSol/Training>`__, which bundles a pre-compiled
version of SeisSol and some scenarios.

An earthquake without a mesh file
---------------------------------

The directory ``examples/tpv5`` of SeisSol has all that the :doc:`TPV5 benchmark <tpv5>`
needs: a vertical strike-slip fault of 30 km x 15 km, on which a rupture starts in the
middle and runs to all sides. SeisSol makes the mesh itself (see :ref:`cube-generator`),
a coarse one with cells of 1.5 km at the fault:

.. code-block:: bash

  cd examples/tpv5
  <build directory>/seissol --check parameters.par   # finds mistakes without running anything
  <build directory>/seissol parameters.par

On eight cores of a laptop, the 12 seconds of the earthquake take about two and a half
minutes and 1.6 GB of memory (order 6 in double precision, as SeisSol is built by default).
At the end, SeisSol reports a seismic moment of about 4.93e19 Nm, a moment magnitude of 7.06.
On a mesh with cells of half the size, the moment after 8 seconds is the same up to 1 %;
on the coarse one, the rupture needs a little longer to get there.

The results are in ``output``:

* ``tpv5-fault.xdmf`` has the slip, the slip rate and the stress on the fault, and
  ``tpv5-surface.xdmf`` the motion of the free surface. `ParaView <https://www.paraview.org/>`__ shows both.
* ``tpv5-energy.csv`` has the energies and the seismic moment over time.
* ``tpv5-receiver-*.dat`` and ``tpv5-faultreceiver-*.dat`` are seismograms, and the slip and
  the stress at single points of the fault, at the places that ``receivers.dat`` and
  ``fault-receivers.dat`` list.

From here on, change what you like: ``cubeH`` in ``parameters.par`` makes the mesh finer
(half the size takes about seven times as long), ``fault.yaml`` has the friction and the
stress, and ``material.yaml`` the rock.

An example with a mesh file
---------------------------

Most simulations need a mesh that follows the faults and the topography. The `SCEC TPV33
benchmark <http://scecdata.usc.edu/cvws/tpv33docs.html>`__ is an example with such a mesh.

Setup
~~~~~

*  Clone our examples repository: https://github.com/SeisSol/Examples/.

*  Navigate to the folder ``Examples/tpv33``. We will refer to this directory as
   `working directory` in the following.

*  Download the mesh files from `<https://zenodo.org/record/8042664>`__ and
   store them in the working directory.

*  You can visualize the mesh file with `paraview <https://www.paraview.org/>`__,
   using e.g. ``paraview tpv33_half_sym.xdmf``. The mesh
   is described by two files: ``tpv33_half_sym`` and ``tpv33_half_sym.xdmf``.
   The first one is a binary file, which contains all the data (e.g.
   coordinates, connectivity) and the ``xdmf`` file contains information
   on how to read that data for visualization software such as Paraview.
   You can read more about this mesh format here: :ref:`PUML_mesh_format`.

*  Create the output directory: ``mkdir output``.

*  **Optional** To create the mesh on your own, execute ``./generating_the_mesh.sh``.
   To do so, you need to install `gmsh <https://gmsh.info>`__, `PUMGen
   <https://github.com/SeisSol/PUMGen>`__ and `mirrorMesh
   <https://github.com/SeisSol/Meshing/tree/master/mirrorMesh>`__.

*  **Optional:** For performance reasons, we suggest that you store large
   files (mesh, output) in a scratch file system (if one is available at your cluster)
   and create symbolic links in your working directory:

   .. code-block:: bash

     ln -s <path/to/tpv33_half_sym> tpv33_half_sym
     ln -s <path/to/output/directory> output

   You may not see a huge difference in this small test case but for larger
   meshes, this is the recommended strategy.

Execution
~~~~~~~~~

*  Link the SeisSol binary to your working directory (``Examples/tpv33``).

*  Now run: ``export OMP_NUM_THREADS=<threads>``, where ``<threads>`` is the
   number of hardware threads. Furthermore, we highly recommend pinning the OpenMP threads to cores, by setting ``export OMP_PLACES="cores(<cores>)"``.
   If you are on a cluster or want to run with multiple MPI ranks, then you should set the number of OMP threads to the number of available threads
   minus 1 (the last thread is used for communication). In this case, you will also need to set ``export OMP_PLACES="cores(<cores-1>)"``,
   in order for SeisSol to detect one CPU core as "free".

*  Now run: ``mpiexec -np <n> ./seissol parameters.par``, where:

   *  ``<n>`` is the number of MPI ranks / the number of compute nodes used.

   * When running on your local desktop computer, you may also run with only one MPI rank, i.e. leave away the ``mpiexec``, i.e. only type ``./seissol parameters.par``. Then, you can use all available threads.

**Hint:** Depending on the system you are using, the MPI launcher might
be different from ``mpiexec`` (e.g. ``mpiexec.hydra``, ``mpirun``, ``srun``).
For more infos about how to get optimal performance, have a look at the :ref:`optimal_environment_variables_on_supermuc_ng`.

Result visualization and verification
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

SeisSol produces various output files:

* :ref:`3D wave field output <wave_field_output>` (:code:`-volume.xdmf`)
* :ref:`2D free surface output <free_surface_output>` (:code:`-surface.xdmf`)
* :ref:`2D fault output <paraview_output>` (:code:`-fault.xdmf`)
* :ref:`off_fault_receivers` (:code:`-receiver-<id>.dat`)
* :ref:`Fault receivers <fault_receivers>` (:code:`-faultreceiver-<id>.dat`)
* :ref:`energy_output` (:code:`-energy.csv`)

The :code:`xdmf` files can be visualized with `Paraview <https://www.paraview.org/>`__.
For the :code:`dat` files, you can use `viewrec <https://github.com/SeisSol/SeisSol/blob/master/postprocessing/visualization/receiver/bin/viewrec>`__.

For a smaller mesh and convergence order 6, we provide a reference solution in the ``precomputed-seissol`` repository which you may use to verify your installation.
Furthermore, the SCEC benchmark from the SCEC Code Verification Project `website <http://scecdata.usc.edu/cvws/cgi-bin/cvws.cgi>`__ has output files from other software to compare with.

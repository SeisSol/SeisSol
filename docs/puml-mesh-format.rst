..
  SPDX-FileCopyrightText: 2019 SeisSol Group

  SPDX-License-Identifier: BSD-3-Clause
  SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/

  SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

Mesh Input Formats
==================

Currently, SeisSol supports two mesh formats.

.. _PUML_mesh_format:

PUML Mesh Format
~~~~~~~~~~~~~~~~

The main input format for SeisSol is called PUML;
an acronym for **P**\ arallel **U**\ nstructured **M**\ esh **L**\ ibrary.

The data is stored in a single Hdf5 file, consisting of the following datasets:

-   ``/geometry``: contains the geometric coordinates of the vertices. Dimension: (nNodes, 3)

-   ``/connect``: describes the tetrahedra by their vertices. Dimension: (nCells, 4)

-   ``/group``: contains the group ID for each tetrahedron; which is used in selecting different material properties. Dimension: (nCells,).

-   ``/boundary``: contains the boundary condition information for all four faces of each tetrahedron. Dimension: (nCells,) or (nCells, 4).

In addition, there are two attributes that should be given in the file:

-   ``/boundary-format``: A hint for the boundary format to use. Cf. the discussion below for the different formats.

-   ``/topology-format``: A hint for the mesh topology to use. For supporting periodic or stitched domains. Cf. below for the discussion of the different formats.

The content of the Hdf5 file can be view using ``h5dump``; most notably ``h5dump -H <file>`` will output only the dataset headers.

The format itself is mostly compatible to Xdmf, given a corresponding Xdmf XML file. With such, it can be visualized in e.g. ParaView.
Other than that, the Xdmf XML description is currently ignored by SeisSol.

The boundary conditions can be extracted from a PUML mesh and visualized in ParaView using this
`script <https://github.com/SeisSol/Meshing/blob/master/vizualizeBoundaryConditions/vizualizeBoundaryConditions.py>`_.

An example Hdf5 file looks as follows:

.. code-block:: xml

   <?xml version="1.0" ?>
   <!DOCTYPE Xdmf SYSTEM "Xdmf.dtd" []>
   <Xdmf Version="2.0">
    <Domain>
     <Grid Name="puml mesh" GridType="Uniform">
      <Topology TopologyType="Tetrahedron" NumberOfElements="901818">
       <DataItem NumberType="Int" Precision="8" Format="HDF" Dimensions="901818 4">Sulawesi:/connect</DataItem>
      </Topology>
      <Geometry name="geo" GeometryType="XYZ" NumberOfElements="159618">
       <DataItem NumberType="Float" Precision="8" Format="HDF" Dimensions="159618 3">Sulawesi:/geometry</DataItem>
      </Geometry>
      <Attribute Name="group" Center="Cell">
       <DataItem  NumberType="Int" Precision="4" Format="HDF" Dimensions="901818">Sulawesi:/group</DataItem>
      </Attribute>
      <Attribute Name="boundary" Center="Cell">
       <DataItem NumberType="Int" Precision="4" Format="HDF" Dimensions="901818">Sulawesi:/boundary</DataItem>
      </Attribute>
     </Grid>
    </Domain>
   </Xdmf>

It shows that the hdf5 file consists of the 4 arrays: geometry, connect, group and boundary.

Conventions
-----------

SeisSol reorients each tetrahedron while reading the mesh, so the orientation of the tetrahedra in the file does not affect the simulation.
For compatibility with earlier versions of SeisSol and with other tools, all tetrahedra should nevertheless have the same, positive orientation.

Cells of a higher order
-----------------------

PUMGen writes a mesh of gmsh whose cells are of a higher order as any other mesh, the cells by their
vertices in ``/connect``, and adds the other nodes of every cell:

-   ``/geometry_ho``: the nodes of every cell beyond its vertices, three coordinates each, in the
    order gmsh numbers them (its attribute ``node-ordering`` says ``gmsh``). Dimension: (nValues,)

-   ``/geometry_ho_offsets``: where the nodes of every cell start in ``/geometry_ho``. Dimension:
    (nCells + 1,)

-   ``/order``: the order of every cell. Dimension: (nCells,)

SeisSol does not compute on curved cells yet. It takes such a mesh where all of its cells are
straight-sided -- every node within 1e-8 of the longest edge of its cell of where the straight-sided
cell through the vertices has it -- and reads it as a mesh of the first order; a mesh with a curved
cell it refuses.

Boundary Conditions
-------------------

In the default format (``i32``), the 4 boundary condition ids for each tetrahedron (8 bits each) are store within a single integer (32 bits) variable. The values can be unpacked, for example in python using:

.. code-block:: python

   for faceId in range(0,4):
      boundaryFace[faceId] = (boundary >> (faceId*8)) & 0xFF;

Other boundary formats (``i64``) have a 16-bit offset and use 0xffff as a mask instead. The format ``i32x4`` stores each boundary value in an array value of its own, instead of compressing all four values into one integer.

The values may be stored as signed or unsigned integers of up to 64 bits; SeisSol takes their bits as they are. Hence, a packed value may well be negative, as it is with PUMGen (which writes signed integers) wherever the fourth face of a cell has a tag of 128 or more in ``i32``, or of 32768 or more in ``i64``.

SeisSol indexes the boundary conditions as follows. What each of them does is described in :doc:`boundary-conditions`.

- 0: regular. A regular face between two cells.

- 1: free surface. Boundary condition; no neighbor.

- 2: gravity-based free surface. Boundary condition; no neighbor. Only for a cell of a fluid, without shear modulus (see :doc:`boundary-conditions`). Not supported by the ``stp`` solver (see :doc:`build-parameters`).

- 3: dynamic rupture. A dynamic rupture face between two cells.

- 4: dirichlet. Boundary condition; no neighbor.

- 5: absorbing. Boundary condition; no neighbor.

- 6: regular. Like face type 0, a regular face between two cells. Formerly known as "periodic" or "identified".

- 7: analytical. Boundary condition; no neighbor. The state behind the face is the analytical solution of the configured scenario (see :doc:`boundary-conditions`). Not supported with the easi initial condition.

- n>64: dynamic rupture. A dynamic rupture face between two cells, but with a different tag. (see :doc:`fault-tagging`)

The following convention for defining a face ID is used:

.. code-block:: python

   s_vert[0,:] = [0,2,1];   s_vert[1,:] = [0,1,3];    s_vert[2,:] = [1,2,3]; s_vert[3,:] = [0,3,2];

.. _face-map:

.. _face_map:

The face map
^^^^^^^^^^^^

You may supply a separate face type configuration, the face map, as a YAML file, and name it in the
parameter file:

.. code-block:: Fortran

   &MeshNml
   facemapfile = 'facemap.yaml'
   /

The file consists of a sole YAML dictionary
with the tags ``regular``, ``freeSurface``, ``freeSurfaceGravity``, ``dynamicRupture``, ``dirichlet``,
``outflow``, ``analytical``, ``roller``, or ``fixed`` (see :doc:`boundary-conditions`). It takes the
place of the default completely: SeisSol stops at a face with a tag that the file does not have.

Each entry has a list with the boundary condition IDs / face tags that are associated to it.
You may also add a range of the format e.g. ``10-23`` or ``10-`` if you want all larger tags
to be matched to this boundary condition. Ranges are inclusive on both sides.

As an example, the following would replicate the default SeisSol behavior.

.. code-block:: yaml

   regular:
      - 0
      - 6
   freeSurface:
      - 1
   freeSurfaceGravity:
      - 2
   dynamicRupture:
      - 3
      - 65- # note the open range
   dirichlet:
      - 4
   outflow:
      - 5
   analytical:
      - 7

The file is given as ``facemapfile`` in the ``&MeshNml`` section. In place of a tag or a range, a
list can have a dictionary with ``tags``, and with settings for the faces with these tags:

* ``layer``, for ``outflow``, describes the layer at these absorbing faces in which the waves decay
  (see :ref:`absorbing-layer`).
* The keys of the numerical flux in the parameter file, for ``regular``, give these faces a flux of
  their own. Such a dictionary can also select the faces by the mesh groups of their cells (see
  :ref:`numerical_flux_face_map`).

.. code-block:: yaml

   regular:
      - 0
      - tags: 100-110
        numflux: rusanov
   outflow:
      - 5
      - tags: 105, 110-112
        layer: {thickness: 6000}

Topological Connectivity (e.g. for periodic or stitched domains)
----------------------------------------------------------------

The default is to take the geometric mesh as topological mesh (topology format ``geometric``);
in which case no additional data needs to be given.
This is the case if we have no periodicity or stitching.

In the case of non-geometric connectivity (e.g. periodicity or stitching), the PUML format
requires additional data to be specified. There are two ways to encode purely-topological connectivity:

- face-wise: i.e. an extra, "topological" connectivity array, called ``topology``, in the mesh file. (topology format ``identify-face``)

- vertex-wise: assign a topological vertex to each geometric vertex, called ``identify`` in the mesh file. From that, we subsequently generate the topological connectivity array. (topology format ``identify-vertex``)

Currently, the topological vertex IDs may not exceed the number of geometric vertices.

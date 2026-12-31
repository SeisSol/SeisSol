# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-io OBJECT
    AsyncIO.cpp
    Datatype/Datatype.cpp
    Datatype/HDF5Type.cpp
    Datatype/MPIType.cpp
    Easi/AsagiModule.cpp
    Easi/AsagiReader.cpp
    Easi/EasiContext.cpp
    Easi/EasiReader.cpp
    Easi/ReaderBuilder.cpp
    Instance/Checkpoint/CheckpointManager.cpp
    Instance/Geometry/Points.cpp
    Instance/Geometry/Refinement.cpp
    Instance/Mesh/VtkHdf.cpp
    Instance/Mesh/Xdmf.cpp
    Instance/Metadata/Pvd.cpp
    Instance/Metadata/Xml.cpp
    Instance/Point/Csv.cpp
    Instance/Point/Grouping.cpp
    Instance/Point/Hdf5Table.cpp
    Instance/Point/Pytables.cpp
    Instance/Point/TableWriter.cpp
    Manager.cpp
    Reader/Distribution.cpp
    Reader/File/Hdf5Reader.cpp
    Writer/File/AppendWriter.cpp
    Writer/File/BinaryWriter.cpp
    Writer/File/Hdf5Writer.cpp
    Writer/File/RunFiles.cpp
    Writer/File/SharedHdf5File.cpp
    Writer/Instructions/Binary.cpp
    Writer/Instructions/Data.cpp
    Writer/Instructions/FileAppend.cpp
    Writer/Instructions/Hdf5.cpp
    Writer/Instructions/Instruction.cpp
    Writer/Module/AsyncWriter.cpp
    Writer/Module/BufferRegistry.cpp
    Writer/Module/WriterModule.cpp
    Writer/Writer.cpp
    WrittenFiles.cpp
)

target_link_libraries(seissol-io PUBLIC seissol-common-properties)
# the models of easi (with ASAGI), the files of HDF5, and the descriptions of the outputs in YAML
target_link_libraries(seissol-io PUBLIC
    seissol-dep-easi seissol-dep-asagi seissol-dep-hdf5 seissol-dep-yaml-cpp)
target_link_libraries(seissol-lib PUBLIC seissol-io)

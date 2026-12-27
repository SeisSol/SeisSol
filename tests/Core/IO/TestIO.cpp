// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "AsyncWriter.t.h"
#include "BinaryFile.t.h"
#include "BufferRegistry.t.h"
#include "Checkpoint.t.h"
#include "Contributions.t.h"
#include "Csv.t.h"
#include "Datatype.t.h"
#include "Datatype/Datatype.t.h"
#include "Datatype/HDF5Type.t.h"
#include "Datatype/Inference.t.h"
#include "Datatype/MPIType.t.h"
#include "Deduplicate.t.h"
#include "Dimension.t.h"
#include "Distributor.t.h"
#include "Easi/EasiReader.t.h"
#include "FileAppend.t.h"
#include "Geometry.t.h"
#include "Grouping.t.h"
#include "Hdf5Roundtrip.t.h"
#include "Hdf5Table.t.h"
#include "HdfWriteRead.t.h"
#include "Instruction.t.h"
#include "Points.t.h"
#include "Pvd.t.h"
#include "RunFiles.t.h"
#include "WriterModule.t.h"
#include "WrittenFiles.t.h"

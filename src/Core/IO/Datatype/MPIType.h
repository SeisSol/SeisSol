// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_DATATYPE_MPITYPE_H_
#define SEISSOL_SRC_CORE_IO_DATATYPE_MPITYPE_H_

#include "Datatype.h"

#include <memory>
#include <mpi.h>

namespace seissol::io::datatype {
/// The MPI type of `datatype`. With `autocommit`, it is ready for use, and kept until the end of
/// the program for the next call with an equal datatype: it must not be freed, and only one thread
/// at a time may call this. Without, it is not committed, as a part of another type need not be.
MPI_Datatype convertToMPI(const std::shared_ptr<Datatype>& datatype, bool autocommit = true);
} // namespace seissol::io::datatype

#endif // SEISSOL_SRC_CORE_IO_DATATYPE_MPITYPE_H_

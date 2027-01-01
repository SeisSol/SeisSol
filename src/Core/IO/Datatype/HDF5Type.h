// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_DATATYPE_HDF5TYPE_H_
#define SEISSOL_SRC_CORE_IO_DATATYPE_HDF5TYPE_H_

#include "Datatype.h"

#include <hdf5.h>
#include <memory>

namespace seissol::io::datatype {
/// The HDF5 type of `datatype`: one that HDF5 predefines for numbers of the usual sizes, which must
/// not be closed, and otherwise a new one, which the caller has to close.
hid_t convertToHdf5(const std::shared_ptr<Datatype>& datatype);
} // namespace seissol::io::datatype

#endif // SEISSOL_SRC_CORE_IO_DATATYPE_HDF5TYPE_H_

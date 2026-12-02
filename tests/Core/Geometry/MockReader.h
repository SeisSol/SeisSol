// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_CORE_GEOMETRY_MOCKREADER_H_
#define SEISSOL_TESTS_CORE_GEOMETRY_MOCKREADER_H_

#include "Core/Common/Constants.h"
#include "Core/Geometry/MeshReader.h"

#include <Eigen/Dense>
#include <array>

namespace seissol {
class MockReader : public seissol::geometry::MeshReader {
  public:
  explicit MockReader(const std::array<Eigen::Vector3d, 4>& vertices) {
    vertices_.resize(4);
    for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
      std::copy_n(vertices[i].data(), 3, vertices_.at(i).coords.begin());
      vertices_.at(i).elements = {1};
    }

    elements_.resize(1);
    elements_.at(0).vertices[0] = 0;
    elements_.at(0).vertices[1] = 1;
    elements_.at(0).vertices[2] = 2;
    elements_.at(0).vertices[3] = 3;
  }

  explicit MockReader(const std::vector<Vertex>& vertices, const std::vector<Element>& elements) {
    elements_ = elements;
    vertices_ = vertices;
  }
};
} // namespace seissol

#endif // SEISSOL_TESTS_CORE_GEOMETRY_MOCKREADER_H_

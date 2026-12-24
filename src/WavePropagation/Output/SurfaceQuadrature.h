// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_SURFACEQUADRATURE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_SURFACEQUADRATURE_H_

#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Numerical/Projection.h"
#include "Core/Numerical/Quadrature.h"
#include "GeneratedCode/init.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace seissol::writer {

/// Integrals over a face of a cell of the configuration `Cfg` that may be curved, of the
/// displacement of the face, which a free surface keeps at the nodes of the face in the global
/// coordinates. The normal of such a face and its surface Jacobian vary along it, so the normal
/// displacement is taken at the nodes, as the boundary condition does, and the integral summed up
/// point by point; everything they are computed from is in double precision, as in the other
/// energies.
template <typename Cfg>
class SurfaceQuadrature {
  public:
  SurfaceQuadrature() : nodes_(numerical::projection::nodalPoints2D(Cfg::ConvergenceOrder)) {
    auto rule = quadrature::simplexRule<2>(PerDirection);
    points_ = std::move(rule.first);
    weights_ = std::move(rule.second);
    numerical::projection::Spec spec;
    spec.order = Cfg::ConvergenceOrder;
    spec.source = numerical::projection::Source::Nodal;
    toPoints_ = numerical::projection::build<2, 2>(
        points_, Cfg::ConvergenceOrder - 1, numerical::AffineMap<2>::identity(), spec);
  }

  /// The square of the normal component of the displacement `displacement` (LTS::FaceDisplacements)
  /// of the face `face`, integrated over it, for every fused simulation.
  [[nodiscard]] std::array<double, Cfg::NumSimulations>
      squaredNormalDisplacement(const geometry::FaceTransform& face,
                                const Real<Cfg>* displacement) const {
    const auto nodal = init::faceDisplacement<Cfg>::view::create(displacement);
    std::vector<std::array<double, Cfg::NumSimulations>> along(nodes_.size());
    for (std::size_t node = 0; node < nodes_.size(); ++node) {
      const Eigen::Vector3d normal = scaledNormal(face, nodes_[node]).normalized();
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          along[node][sim] +=
              static_cast<double>(multisim::multisimWrap<Cfg>(nodal, sim, node, d)) *
              normal(static_cast<Eigen::Index>(d));
        }
      }
    }

    std::array<double, Cfg::NumSimulations> integral{};
    for (std::size_t point = 0; point < points_.size(); ++point) {
      const double surface = scaledNormal(face, points_[point]).norm();
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        double value = 0;
        for (std::size_t node = 0; node < nodes_.size(); ++node) {
          value += toPoints_(point, node) * along[node][sim];
        }
        integral[sim] += weights_[point] * surface * value * value;
      }
    }
    return integral;
  }

  private:
  /// The square of a displacement of a flat face is integrated exactly with one point fewer.
  static constexpr std::size_t PerDirection = Cfg::ConvergenceOrder + 1;

  /// The normal at a point of the reference face; its length is the surface Jacobian there.
  static Eigen::Vector3d scaledNormal(const geometry::FaceTransform& face,
                                      const std::array<double, 2>& point) {
    return face.normal(geometry::FaceTransform::FaceVectorT(point[0], point[1]));
  }

  std::vector<std::array<double, 2>> nodes_;
  std::vector<std::array<double, 2>> points_;
  std::vector<double> weights_;
  /// the displacement at the points (rows) from the one at the nodes
  numerical::DenseMatrix toPoints_;
};

} // namespace seissol::writer

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_SURFACEQUADRATURE_H_

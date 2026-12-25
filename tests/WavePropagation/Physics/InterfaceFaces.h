// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INTERFACEFACES_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INTERFACEFACES_H_

// What the tests of the faces of a companion give a face whose flux is in the interface variables
// at its points (InterfaceFlux), as the setup of the cells does
// (initializer::initializeCellLocalMatrices), and the medium that such a face takes a cell for.

#include "Core/Common/Constants.h"
#include "Core/Common/Typedefs.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/InterfaceFlux.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Setup/CellFlux.h"
#include "WavePropagation/Setup/InterfaceFace.h"
#include "WavePropagation/Solver/CellData.h"

#include <array>
#include <cstddef>
#include <type_traits>

namespace seissol::unit_test {

/// The conductance of a face between two cells of the medium `MaterialT` without a skin.
template <typename MaterialT>
inline constexpr double OpenFace =
    model::InterfaceVariables<MaterialT>::Porous ? model::Unsealed : 0.0;

/// How well a flux through the Godunov state of getTransposedGodunovState is known. The one of a
/// poroelastic solid comes from the eigenvectors of its Jacobian, which leave more of the rounding.
template <typename Cfg>
constexpr double godunovTolerance() {
  if (std::is_same_v<Real<Cfg>, float>) {
    return 1e-4;
  }
  return model::InterfaceVariables<model::MaterialOf<Cfg>>::Porous ? 1e-8 : 1e-10;
}

/// The medium whose Riemann problem a face towards another medium poses for a cell of `material`:
/// its own, or for a damaged solid the elastic one of its undamaged moduli.
template <typename MaterialT>
decltype(auto) riemannMedium(const MaterialT& material) {
  if constexpr (model::CarriesBackgroundStress<MaterialT>) {
    return model::ElasticMaterial({material.rho, material.mu0, material.lambda0});
  } else {
    return static_cast<const model::RiemannMaterialOf<MaterialT>&>(material);
  }
}

/// Where the quantity `quantity` of that Riemann problem is in what a cell of the material
/// `MaterialT` hands its neighbors: these come first, but a damaged solid has its stress and its
/// velocity among all that it transports.
template <typename MaterialT>
std::size_t transportedQuantity(std::size_t quantity) {
  if constexpr (model::CarriesBackgroundStress<MaterialT>) {
    constexpr auto Groups = MaterialT::TransportGroups;
    constexpr auto Stress = model::roleExtent(Groups, model::FaceRole::Traction);
    return quantity < Stress
               ? model::roleOffset(Groups, model::FaceRole::Traction) + quantity
               : model::roleOffset(Groups, model::FaceRole::Velocity) + quantity - Stress;
  } else {
    return quantity;
  }
}

/// The material of a side of a face at its points.
template <typename Cfg>
using FaceMaterials = std::array<model::MaterialOf<Cfg>, FluxFaceNodes<Cfg>>;

/// Gives the face `side` of the type `faceType` what its corrector reads: the scaled outward
/// normals `normals`, and the matrices of the materials `own` and `neighbor` of both sides at its
/// points (of a face without a neighbor, those of `own` alone).
template <typename Cfg>
void setInterfaceFace(const typename initializer::InterfaceFace<Cfg>::Normals& normals,
                      const FaceMaterials<Cfg>& own,
                      const FaceMaterials<Cfg>& neighbor,
                      FaceType faceType,
                      std::size_t side,
                      LocalIntegrationData<Cfg>& local) {
  using FaceFlux = initializer::InterfaceFace<Cfg>;
  static_assert(InterfaceFlux<Cfg>);
  FaceFlux::setNormals(normals, &local.faceNormal[side][0][0]);
  auto* skin = InterfaceSkin<Cfg> ? &local.interfaceSkin[side][0] : nullptr;
  if (faceType == FaceType::Regular) {
    FaceFlux::setRegular(
        normals, own, neighbor, OpenFace<model::MaterialOf<Cfg>>, local.interfaceFlux[side], skin);
  } else {
    FaceFlux::setBoundary(normals, own, faceType, local.interfaceFlux[side], skin);
  }
}

/// Whether the quantity `quantity` of a cell of the material `MaterialT` is a velocity, whose rate
/// the balance of the momentum gives.
template <typename MaterialT>
bool isVelocity(std::size_t quantity) {
  std::size_t offset = 0;
  for (const auto& group : model::RiemannQuantitiesOf<MaterialT>::PrimaryGroups) {
    if (quantity < offset + group.extent()) {
      return group.role == model::FaceRole::Velocity ||
             group.role == model::FaceRole::ExtraVelocity;
    }
    offset += group.extent();
  }
  return false;
}

/// Takes the trace of the cell itself off the state at a face, `godunovLocal`, as far as the volume
/// term of its corrector has it already: all of it in the strong form
/// (initializer::toCorrectorForm). A cell that may be curved takes the rows of the momentum in the
/// weak form (see kernels::CurvedSplit), so that the flux keeps what they read, and only the
/// velocities come off.
template <typename Cfg, typename ViewT>
void takeOwnTraceOff(ViewT& godunovLocal) {
  initializer::toCorrectorForm<Cfg>(godunovLocal);
  if constexpr (Curvilinear<Cfg>) {
    for (std::size_t quantity = 0; quantity < godunovLocal.shape(0); ++quantity) {
      // the state has no entries for the memory variables a solver may have among the quantities
      if (godunovLocal.isInRange(quantity, quantity) &&
          !isVelocity<model::MaterialOf<Cfg>>(quantity)) {
        godunovLocal(quantity, quantity) += 1;
      }
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_INTERFACEFACES_H_

// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WeakSymmetryMatrices.h"

#include "Config.h"
#include "Core/Common/CompactOptional.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryFields.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/general/init.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Cholesky> // IWYU pragma: keep
#include <Eigen/Core>
#include <Eigen/LU> // IWYU pragma: keep
#include <array>
#include <cstddef>
#include <unordered_map>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr {

namespace {

using Matrix6 = Eigen::Matrix<double, 6, 6>;

/// The components of a symmetric tensor in the order of the quantities.
constexpr std::array<std::array<Eigen::Index, 2>, 6> Components{
    {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};

/// The quantities that make up the traction in the coordinates of a face: its components along the
/// normal and both tangents.
constexpr std::array<std::size_t, Cell::Dim> TractionQuantities{0, 3, 5};
/// The first velocity among the quantities.
constexpr std::size_t VelocityOffset = 6;

/// The matrix of the map from S' to F S' F^T, F = `jacobian`, on the components of a symmetric
/// tensor.
Matrix6 symmetricMap(const Eigen::Matrix3d& jacobian) {
  Matrix6 map;
  for (Eigen::Index row = 0; row < 6; ++row) {
    const auto [c, d] = Components[row];
    for (Eigen::Index column = 0; column < 6; ++column) {
      const auto [i, j] = Components[column];
      map(row, column) = jacobian(c, i) * jacobian(d, j);
      if (i != j) {
        map(row, column) += jacobian(c, j) * jacobian(d, i);
      }
    }
  }
  return map;
}

/// The matrix D C^-1 of the material: S . D C^-1 T is the product of the stress S with the strain
/// of the stress T, on the components of the symmetric tensors.
Matrix6 complianceOf(const model::Material& material) {
  std::array<double, 81> data{};
  material.getFullStiffnessTensor(data);
  const auto stiffness = seissol::general::init::stiffnessTensor::view::create(data.data());
  // from the components of the strain to those of the stress; the shear strains count twice
  Matrix6 matrix;
  for (Eigen::Index row = 0; row < 6; ++row) {
    const auto [i, j] = Components[row];
    for (Eigen::Index column = 0; column < 6; ++column) {
      const auto [k, l] = Components[column];
      matrix(row, column) = stiffness(i, j, k, l) * (k == l ? 1 : 2);
    }
  }
  Matrix6 compliance = matrix.inverse();
  compliance.bottomRows<3>() *= 2;
  return compliance;
}

/// The energy per volume that the fields of a side have in each other in a cell with the map
/// `jacobian`: of the symmetric parts with the compliance `compliance` of the material, of the
/// antisymmetric ones W as (W, W) / (2 G) with its shear modulus. `above` is their part of a higher
/// degree than the cells have: the coefficients of orthonormal functions in all nine components,
/// those of the symmetric part first, as rows; the fields as columns.
Eigen::MatrixXd energyOf(const Eigen::MatrixXd& above,
                         const Eigen::Matrix3d& jacobian,
                         const Matrix6& compliance,
                         double shearModulus) {
  const double scale = scaleOfFields(jacobian);
  const Matrix6 map = symmetricMap(jacobian) / scale;
  // of the axial vectors of the antisymmetric parts
  const Eigen::Matrix3d cofactors = jacobian.determinant() / scale * jacobian.inverse().transpose();

  constexpr Eigen::Index ComponentCount = 9;
  Eigen::Matrix<double, ComponentCount, ComponentCount> ofComponents;
  ofComponents.setZero();
  ofComponents.topLeftCorner<6, 6>() = map.transpose() * compliance * map;
  // (W : W is twice the square of the axial vector)
  ofComponents.bottomRightCorner<3, 3>() = cofactors.transpose() * cofactors / shearModulus;

  const Eigen::Index functions = above.rows() / ComponentCount;
  Eigen::MatrixXd applied = Eigen::MatrixXd::Zero(above.rows(), above.cols());
  for (Eigen::Index row = 0; row < ComponentCount; ++row) {
    for (Eigen::Index column = 0; column < ComponentCount; ++column) {
      applied.middleRows(row * functions, functions) +=
          ofComponents(row, column) * above.middleRows(column * functions, functions);
    }
  }
  return above.transpose() * applied;
}

/// The faces of the faults of a mesh by the sides of the cells on this rank.
using FaultFaces = std::unordered_map<std::size_t, const Fault*>;

std::size_t keyOf(std::size_t meshCell, std::size_t side) {
  return meshCell * Cell::NumFaces + side;
}

template <typename Cfg>
void setupCells(const geometry::MeshReader& mesh,
                const FaultFaces& faultFaces,
                const LTS::Layer& cells,
                LTSWeakSymmetry::Layer& fields) {
  const auto* information = cells.var<LTS::SecondaryInformation>();
  const auto* materials = cells.var<LTS::Material>();
  const auto* owners = fields.var<LTSWeakSymmetry::Owner>();
  auto* matrices = fields.var<LTSWeakSymmetry::Matrices>(Cfg());
#pragma omp parallel for schedule(static)
  for (std::size_t place = 0; place < fields.size(); ++place) {
    const auto [cell, side] = owners[place];
    const auto meshCell = information[cell].meshId;
    setupWeakSymmetryCell<Cfg>(geometry::AffineTransform::fromMeshCell(meshCell, mesh).jacobian(),
                               *materials[cell].local,
                               *faultFaces.at(keyOf(meshCell, side)),
                               side,
                               matrices[place]);
  }
}

/// The Jacobian of the map of the cell `cell` of the mesh; without it, that of the ghost cell at
/// the side `otherSide` of the cell `other`.
Eigen::Matrix3d jacobianOf(const geometry::MeshReader& mesh,
                           const OptionalSize& cell,
                           const OptionalSize& other,
                           std::size_t otherSide) {
  if (cell.hasValue()) {
    return geometry::AffineTransform::fromMeshCell(cell.value(), mesh).jacobian();
  }
  const auto& element = mesh.getElements()[other.value()];
  const auto& ghosts = mesh.getGhostlayerMetadata().at(element.neighborRanks[otherSide]);
  return geometry::AffineTransform(ghosts[element.mpiIndices[otherSide]].vertices).jacobian();
}

/// Writes the matrix of the tractions of the fields of one side of a face.
template <typename Cfg>
void setTractionOfFields(const Eigen::Matrix3d& matrix, Real<Cfg>* data) {
  auto view = weakSymmetryFields::init::tractionOfFields<Cfg>::view::create(data);
  view.setZero();
  for (std::size_t component = 0; component < Cell::Dim; ++component) {
    for (std::size_t traction = 0; traction < TractionQuantities.size(); ++traction) {
      view(component, TractionQuantities[traction]) =
          static_cast<Real<Cfg>>(matrix(traction, component));
    }
  }
}

template <typename Cfg>
void setupFaces(const geometry::MeshReader& mesh,
                const LTS::Storage& cells,
                LTSWeakSymmetry::Storage& fields,
                DynamicRupture::Layer& faces) {
  const auto* information = faces.var<DynamicRupture::FaceInformation>();
  const auto* plusCells = faces.var<Faces::CellPosition>();
  auto* tractionPlus = faces.var<DynamicRupture::TractionOfFieldsPlus>(Cfg());
  auto* tractionMinus = faces.var<DynamicRupture::TractionOfFieldsMinus>(Cfg());
  auto* amplitudesPlus = faces.var<DynamicRupture::AmplitudesPlus>(Cfg());
  auto* amplitudesMinus = faces.var<DynamicRupture::AmplitudesMinus>(Cfg());
#pragma omp parallel for schedule(static)
  for (std::size_t i = 0; i < faces.size(); ++i) {
    const auto& fault = mesh.getFault()[information[i].meshFace];
    const auto plusSide = information[i].plusSide;
    const auto minusSide = information[i].minusSide;
    // (this rank has at least one of the two cells, and knows what is at the faces of the other)
    const auto minusCell =
        cells.lookup<LTS::SecondaryInformation>(plusCells[i]).faceNeighbors[plusSide];

    amplitudesPlus[i] = nullptr;
    amplitudesMinus[i] = nullptr;

    Eigen::Matrix3d plus = Eigen::Matrix3d::Zero();
    if (LTSWeakSymmetry::sideOf(cells.lookup<LTS::CellInformation>(plusCells[i])) == plusSide) {
      const auto jacobian =
          jacobianOf(mesh, fault.element, fault.neighborElement, fault.neighborSide);
      plus = tractionOfFields(jacobian, fault, FaultSide::Plus);
      amplitudesPlus[i] = LTSWeakSymmetry::amplitudesOf<Cfg>(fields, cells, plusCells[i]);
    }
    setTractionOfFields<Cfg>(plus, tractionPlus[i]);

    Eigen::Matrix3d minus = Eigen::Matrix3d::Zero();
    if (LTSWeakSymmetry::sideOf(cells.lookup<LTS::CellInformation>(minusCell)) == minusSide) {
      const auto jacobian = jacobianOf(mesh, fault.neighborElement, fault.element, fault.side);
      minus = tractionOfFields(jacobian, fault, FaultSide::Minus);
      amplitudesMinus[i] = LTSWeakSymmetry::amplitudesOf<Cfg>(fields, cells, minusCell);
    }
    setTractionOfFields<Cfg>(minus, tractionMinus[i]);
  }
}

} // namespace

template <typename Cfg>
void setupWeakSymmetryCell(const Eigen::Matrix3d& jacobian,
                           const model::Material& material,
                           const Fault& face,
                           std::size_t side,
                           LTSWeakSymmetry::CellMatrices<Cfg>& matrices) {
  if constexpr (LTSWeakSymmetry::Available<Cfg>) {
    using real = Real<Cfg>;
    namespace init = weakSymmetryFields::init;
    const double scale = scaleOfFields(jacobian);
    const Matrix6 map = symmetricMap(jacobian) / scale;
    const Matrix6 compliance = complianceOf(material);
    const Eigen::Matrix3d frame = frameOfFault(face);

    auto stressOfFields = init::stressOfFields<Cfg>::view::create(matrices.stressOfFields);
    auto strainForFields = init::strainForFields<Cfg>::view::create(matrices.strainForFields);
    stressOfFields.setZero();
    strainForFields.setZero();
    const Matrix6 strain = compliance * map;
    for (std::size_t stress = 0; stress < Components.size(); ++stress) {
      for (std::size_t component = 0; component < Components.size(); ++component) {
        stressOfFields(component, stress) = static_cast<real>(map(stress, component));
        strainForFields(stress, component) = static_cast<real>(strain(stress, component));
      }
    }

    auto velocityOfForce = init::velocityOfForce<Cfg>::view::create(matrices.velocityOfForce);
    auto velocityForFields = init::velocityForFields<Cfg>::view::create(matrices.velocityForFields);
    auto imposedForFields = init::imposedForFields<Cfg>::view::create(matrices.imposedForFields);
    velocityOfForce.setZero();
    velocityForFields.setZero();
    imposedForFields.setZero();
    const double density = material.getDensity();
    const Eigen::Matrix3d inFrame = frame.transpose() * jacobian / scale;
    for (std::size_t velocity = 0; velocity < Cell::Dim; ++velocity) {
      for (std::size_t component = 0; component < Cell::Dim; ++component) {
        const double entry = jacobian(velocity, component) / scale;
        velocityOfForce(component, VelocityOffset + velocity) = static_cast<real>(entry / density);
        velocityForFields(VelocityOffset + velocity, component) = static_cast<real>(entry);
        imposedForFields(VelocityOffset + velocity, component) =
            static_cast<real>(inFrame(velocity, component));
      }
    }

    static const auto Above = weaksymmetry::tableOfSides<init::above<Cfg>>();
    const Eigen::MatrixXd energy =
        energyOf(Above.at(side), jacobian, compliance, material.getMuBar());
    const Eigen::MatrixXd inverse =
        energy.llt().solve(Eigen::MatrixXd::Identity(energy.rows(), energy.cols()));
    auto solve = init::solve<Cfg>::view::create(matrices.solve);
    solve.setZero();
    for (Eigen::Index row = 0; row < inverse.rows(); ++row) {
      for (Eigen::Index column = 0; column < inverse.cols(); ++column) {
        solve(row, column) = static_cast<real>(inverse(row, column));
      }
    }
  } else {
    logError() << "The cells of this configuration cannot take the symmetry of the stress weakly.";
  }
}

void initializeWeakSymmetryMatrices(const geometry::MeshReader& mesh,
                                    LTS::Storage& cells,
                                    LTSWeakSymmetry::Storage& fields,
                                    DynamicRupture::Storage& faces) {
  FaultFaces faultFaces;
  for (const auto& face : mesh.getFault()) {
    if (face.element.hasValue()) {
      faultFaces[keyOf(face.element.value(), face.side)] = &face;
    }
    if (face.neighborElement.hasValue()) {
      faultFaces[keyOf(face.neighborElement.value(), face.neighborSide)] = &face;
    }
  }

  for (auto& layer : fields.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (LTSWeakSymmetry::Available<Cfg>) {
        setupCells<Cfg>(mesh, faultFaces, cells.layer(layer.id()), layer);
      }
    });
  }
  for (auto& layer : faces.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (LTSWeakSymmetry::Available<Cfg>) {
        setupFaces<Cfg>(mesh, cells, fields, layer);
      }
    });
  }
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template void setupWeakSymmetryCell<Cfg>(const Eigen::Matrix3d&,                                 \
                                           const model::Material&,                                 \
                                           const Fault&,                                           \
                                           std::size_t,                                            \
                                           LTSWeakSymmetry::CellMatrices<Cfg>&);
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr

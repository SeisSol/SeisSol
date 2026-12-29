// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALCORRECTOR_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALCORRECTOR_T_H_

// The volume term of the corrector is the strong form: it differentiates the field, and the
// corrector of every face takes off the normal flux of the cell's own trace, a fault face included
// (initializer::toCorrectorForm). Both checks below run the kernels a cell runs, with the operator
// of the cell's own side of each face the setup computes, as scalars at the points of the face or
// as one matrix:
//
// - with one material for the cell, the volume term and the correctors of the faces with the
//   neighbour's trace zero are the weak form without the neighbours, as the matrices give it
//   contracted by hand. A sign, a scale or a face left out of the subtraction shows up there;
// - a constant state stays constant where the material varies inside the cell and along its
//   faces. The weak form does not do that: it lifts the cell's own trace with the material inside
//   the cell, and the flux takes it off with the material at the face.

#include <doctest.h>

// the material builders live with the decomposition they were written for
#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Numerical/BasisFunction.h"
#include "FaceTraces.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "InterfaceFaces.h"
#include "MaterialBuilders.h"
#include "TestConfigs.h"
#include "VolumeTerm.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CellFlux.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Setup/InterfaceFace.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/CurvedSplit.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WavePropagation/Solver/Setup.h"
#include "WavePropagation/WavePropagationParameters.h"
#include "WeightApplication.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <type_traits>

namespace seissol::unit_test::nodalcorrector {

using VectorT = seissol::geometry::CellTransform::VectorEigenT;

/// The configurations these checks run in: not the anelastic solver, which writes its corrector
/// into the extended quantities and adds the relaxation in a kernel of its own, so the comparison
/// has no single kernel sequence to run there.
template <typename Cfg>
struct LiftsIntoField : std::bool_constant<Cfg::Solver != SolverType::LinearCKAnelastic> {};

/// a well-shaped cell that is not aligned with anything
inline auto testCell() -> seissol::geometry::AffineTransform {
  return seissol::geometry::AffineTransform(
      std::array<VectorT, Cell::NumVertices>{CellSize * VectorT(0.1, 0.2, -0.3),
                                             CellSize * VectorT(2.1, 0.0, 0.4),
                                             CellSize * VectorT(-0.2, 1.7, 0.1),
                                             CellSize * VectorT(0.3, 0.1, 2.2)});
}

/// the point `node` of `side` the flux is integrated at, in the reference coordinates of the cell
template <typename Cfg>
auto faceNode(std::size_t side, std::size_t node) -> VectorT {
  return initializer::CurvedCell<Cfg>::faceNode(side, node);
}

/// the sample point `point` of the material, in the reference coordinates of the cell
template <typename Cfg>
auto samplePoint(std::size_t point) -> VectorT {
  const auto nodes = init::materialNodes<Cfg>::view::create(
      const_cast<Real<Cfg>*>(init::materialNodes<Cfg>::Values));
  VectorT result = VectorT::Zero();
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    if (nodes.isInRange(point, d)) {
      result(d) = nodes(point, d);
    }
  }
  return result;
}

/// `base`, with every parameter it binds varying smoothly in space by up to a fifth
template <typename MaterialT>
auto varying(const MaterialT& base, const VectorT& position) -> MaterialT {
  const VectorT x = position / CellSize;
  MaterialT material = base;
  double phase = 0.0;
  for (const auto& [name, member] : MaterialT::ParameterMap) {
    material.*member =
        base.*member * (1.0 + 0.2 * std::sin(0.9 * x(0) - 0.7 * x(1) + 1.1 * x(2) + phase));
    phase += 1.3;
  }
  return material;
}

/// The cell data the volume term and the correctors of the faces read, for a material given as a
/// function of the position; `faceTypes` decides what the corrector of a face is, and
/// `weightAdjusted` whether the faces lift without material (see WeightAdjustable), as they always
/// do where the flux is in the interface variables of a face.
template <typename Cfg, typename FieldT>
void setupCell(
    const seissol::geometry::AffineTransform& cell,
    const FieldT& field,
    const std::array<FaceType, Cell::NumFaces>& faceTypes,
    LocalIntegrationData<Cfg>& local,
    std::array<std::array<Real<Cfg>, tensor::AplusT<Cfg>::size()>, Cell::NumFaces>& weakAplus,
    bool weightAdjusted = false) {
  using real = Real<Cfg>;
  using MaterialT = model::MaterialOf<Cfg>;
  const auto gradients = cell.refToSpaceJacobianInverse(VectorT(Cell::ReferenceBarycenter.data()));
  initializer::CurvedCell<Cfg>::setConstantGradients(gradients, local.referenceGradients);
  for (std::size_t point = 0; point < MaterialSampleCount<Cfg>; ++point) {
    const auto material = field(cell.refToSpace(samplePoint<Cfg>(point)));
    const auto coefficients = seissol::model::getStarCoefficients<Cfg>(material);
    for (std::size_t i = 0; i < coefficients.size(); ++i) {
      local.materialCoefficients[i][point] = coefficients[i];
    }
    if constexpr (NodalSource<Cfg>) {
      const auto source = seissol::model::getSourceCoefficients<Cfg>(material);
      for (std::size_t i = 0; i < source.size(); ++i) {
        local.sourceCoefficients[i][point] = source[i];
      }
    }
  }
  // the data of the solver, which holds the source term as one matrix where a cell carries it so:
  // from the material at the barycentre, and with a step width that nothing here reads
  seissol::model::initializeSpecificLocalData<Cfg>(
      field(cell.refToSpace(VectorT(Cell::ReferenceBarycenter.data()))), 1.0e-3, &local.specific);
  // where a cell may be curved, the 1 / |J| its weight carries, and the |J| its volume term reads
  if constexpr (Curvilinear<Cfg>) {
    initializer::CurvedCell<Cfg>::setWeightScale(cell, local.weightScale);
    initializer::CurvedCell<Cfg>::setJacobian(cell, local.jacobian);
  }

  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const seissol::geometry::AffineFaceTransform face(cell,
                                                      seissol::geometry::ReferenceFaceMap(side));
    const auto basis = face.faceAlignedBasis();
    alignas(Alignment) std::array<real, tensor::T<Cfg>::size()> matT{};
    alignas(Alignment) std::array<real, tensor::Tinv<Cfg>::size()> matTinv{};
    auto viewT = init::T<Cfg>::view::create(matT.data());
    auto viewTinv = init::Tinv<Cfg>::view::create(matTinv.data());
    seissol::model::getFaceRotationMatrix<Cfg>(
        basis[0].normalized(), basis[1].normalized(), basis[2].normalized(), viewT, viewTinv);
    // a cell keeps the rotation of a face only where it carries the scalars of that face
    if constexpr (NodalFlux<Cfg>) {
      std::copy(matT.begin(), matT.end(), local.faceRotation[side]);
    }

    // The matrices of a face take an anisotropic medium in the coordinates of that face, as the
    // setup turns it (getRotatedMaterialCoefficients); an isotropic one is the same in every frame.
    std::array<double, 36> bond{};
    {
      const auto coordinate = [](const VectorT& direction) {
        const VectorT unit = direction.normalized();
        return CoordinateT{unit(0), unit(1), unit(2)};
      };
      seissol::model::getBondMatrix(
          coordinate(basis[0]), coordinate(basis[1]), coordinate(basis[2]), bond);
    }
    const auto inFace = [&](const MaterialT& material) {
      return seissol::model::getRotatedMaterialCoefficients(bond, material);
    };

    // |S| / |J| with the sign of a subtracted flux, as the setup takes it; a cell that may be
    // curved lifts with |S| alone, its weight carries the rest
    const double fluxScale = -2.0 * face.area() / std::abs(cell.determinant());

    // a cell keeps the scalars of a face at its points only where the flux reads the material there
    if constexpr (InterfaceFlux<Cfg>) {
      FaceMaterials<Cfg> atFace{};
      for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
        atFace[node] = field(cell.refToSpace(faceNode<Cfg>(side, node)));
      }
      const VectorT normal = basis[0].normalized();
      setInterfaceFace<Cfg>(initializer::InterfaceFace<Cfg>::straightNormals(
                                CoordinateT{normal(0), normal(1), normal(2)},
                                Curvilinear<Cfg> ? 2.0 * face.area() : -fluxScale),
                            atFace,
                            atFace,
                            faceTypes[side],
                            side,
                            local);
    } else if constexpr (NodalFlux<Cfg>) {
      for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
        const auto material = field(cell.refToSpace(faceNode<Cfg>(side, node)));
        std::array<double, FluxCoefficientCount<Cfg>> plus{};
        std::array<double, FluxCoefficientCount<Cfg>> minus{};
        seissol::initializer::fluxScalarsOfNode<Cfg>(material,
                                                     material,
                                                     faceTypes[side],
                                                     initializer::parameters::FluxSetting{},
                                                     fluxScale,
                                                     plus,
                                                     minus,
                                                     weightAdjusted);
        std::array<double, FluxCoefficientCount<Cfg>> scalars{};
        seissol::initializer::correctorScalars(faceTypes[side], plus, minus, scalars);
        for (std::size_t c = 0; c < FluxCoefficientCount<Cfg>; ++c) {
          local.fluxCoefficients[side][c][node] = static_cast<real>(scalars[c]);
        }
      }
    } else {
      // where the operator of a face is one matrix, the setup forms the one of the cell's own side
      // from the material of the cell, in the form the corrector takes, and without material where
      // the cell is weight-adjusted; a fault face has no Riemann problem of its own
      const auto material = inFace(field(face.center()));
      alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> godLocal{};
      alignas(Alignment) std::array<real, tensor::QgodNeighbor<Cfg>::size()> godNeighbor{};
      auto viewGodLocal = init::QgodLocal<Cfg>::view::create(godLocal.data());
      auto viewGodNeighbor = init::QgodNeighbor<Cfg>::view::create(godNeighbor.data());
      if (faceTypes[side] != FaceType::DynamicRupture) {
        seissol::model::getTransposedGodunovState(
            material, material, faceTypes[side], viewGodLocal, viewGodNeighbor);
      }
      initializer::toCorrectorForm<Cfg>(viewGodLocal);
      alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> star{};
      auto viewStar = init::star<Cfg>::template view<0>::create(star.data());
      initializer::liftedCoefficientMatrix<Cfg>(material, weightAdjusted, viewStar);
      alignas(Alignment) std::array<real, tensor::QcorrLocal<Cfg>::size()> qcorrLocal{};

      kernel::computeFluxSolverLocal<Cfg> localSolver{};
      localSolver.fluxScale = fluxScale;
      localSolver.AplusT = local.nApNm1[side];
      localSolver.QgodLocal = godLocal.data();
      localSolver.QcorrLocal = qcorrLocal.data();
      localSolver.T = matT.data();
      localSolver.Tinv = matTinv.data();
      localSolver.star(0) = star.data();
      localSolver.execute();
    }

    // the weak form's local operator of the face, from the material at its barycentre, which the
    // checks contract the weak form with by hand. A fault face has none.
    weakAplus[side].fill(0);
    if (faceTypes[side] != FaceType::DynamicRupture) {
      const auto material = inFace(field(face.center()));
      alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> godLocal{};
      alignas(Alignment) std::array<real, tensor::QgodNeighbor<Cfg>::size()> godNeighbor{};
      auto viewGodLocal = init::QgodLocal<Cfg>::view::create(godLocal.data());
      auto viewGodNeighbor = init::QgodNeighbor<Cfg>::view::create(godNeighbor.data());
      seissol::model::getTransposedGodunovState(
          material, material, faceTypes[side], viewGodLocal, viewGodNeighbor);
      alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> star{};
      auto viewStar = init::star<Cfg>::template view<0>::create(star.data());
      seissol::model::getTransposedCoefficientMatrix<Cfg>(material, 0, viewStar);
      alignas(Alignment) std::array<real, tensor::QcorrLocal<Cfg>::size()> qcorr{};

      kernel::computeFluxSolverLocal<Cfg> solver{};
      solver.fluxScale = fluxScale;
      solver.AplusT = weakAplus[side].data();
      solver.QgodLocal = godLocal.data();
      solver.QcorrLocal = qcorr.data();
      solver.T = matT.data();
      solver.Tinv = matTinv.data();
      solver.star(0) = star.data();
      solver.execute();
    }
  }
}

template <typename ViewT>
auto denseOf(const ViewT& view, std::size_t rows, std::size_t columns) -> Eigen::MatrixXd {
  Eigen::MatrixXd dense = Eigen::MatrixXd::Zero(rows, columns);
  for (std::size_t row = 0; row < rows; ++row) {
    for (std::size_t column = 0; column < columns; ++column) {
      if (view.isInRange(row, column)) {
        dense(row, column) = view(row, column);
      }
    }
  }
  return dense;
}

/// a global matrix as the mathematics has it: a configuration that bundles simulations stores the
/// matrices from the matrix files the other way round
template <typename Cfg, typename ViewT>
auto mathMatrix(const ViewT& view, std::size_t rows, std::size_t columns) -> Eigen::MatrixXd {
  const Eigen::MatrixXd stored = denseOf(view, rows, columns);
  return Cfg::NumSimulations > 1 ? Eigen::MatrixXd(stored.transpose()) : stored;
}

/// Adds the corrector of every face of the cell to `update`, from the traces of `dofs` and, as
/// what the neighbour wrote on a face in its parametrisation of it, `neighborTrace(own, side)`.
template <typename Cfg, typename NeighborTraceT>
void addCorrectors(const Real<Cfg>* dofs,
                   const NeighborTraceT& neighborTrace,
                   const LocalIntegrationData<Cfg>& local,
                   Real<Cfg>* update) {
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    alignas(Alignment) FaceTraceT<Cfg> own{};
    writeFaceTrace<Cfg>(dofs, side, own.data());
    applyFaceCorrector<Cfg>(own.data(), neighborTrace(own, side), local, side, update);
  }
}

// The checks form the volume term with the volume kernel of the field, which a build of the
// anelastic solver alone does not have; the helpers above are what the other tests take from here.
#if defined(SEISSOL_KERNELS_LINEARCK) || defined(SEISSOL_KERNELS_STP)
/// Adds what the corrector of a cell adds to its field, to `update`: the volume term of its time
/// integral `dofs` if `withVolume`, and the correctors of its faces as addCorrectors. A cell whose
/// faces lift without its material (AlwaysWeightAdjusted) collects them in its flux buffer, and one
/// that may be curved its volume term as well; then it applies its inverse weight. The source term
/// goes into the field as it is.
template <typename Cfg, typename NeighborTraceT>
void addCorrector(Real<Cfg>* dofs,
                  const NeighborTraceT& neighborTrace,
                  const LocalIntegrationData<Cfg>& local,
                  bool withVolume,
                  Real<Cfg>* update) {
  if constexpr (AlwaysWeightAdjusted<Cfg>) {
    alignas(Alignment) std::array<Real<Cfg>, tensor::Q<Cfg>::size()> buffer{};
    if constexpr (Curvilinear<Cfg>) {
      if (withVolume) {
        kernels::CurvedSplitT<Cfg> split{};
        split.bindGlobals(seissol::Pool<Cfg>::host());
        split.apply(dofs, local, buffer.data(), update);
      }
    } else if (withVolume) {
      addVolumeTerm<Cfg, kernel::volume<Cfg>>(dofs, update, local);
    }
    addCorrectors<Cfg>(dofs, neighborTrace, local, buffer.data());
    weightadjusted::applyWeight<Cfg>(buffer.data(), update, local);
  } else {
    if (withVolume) {
      addVolumeTerm<Cfg, kernel::volume<Cfg>>(dofs, update, local);
    }
    addCorrectors<Cfg>(dofs, neighborTrace, local, update);
  }
}

template <typename Cfg>
void weakEquivalence() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  constexpr std::size_t NQ = tensor::star<Cfg>::Shape[0][0];
  constexpr std::size_t Columns = tensor::star<Cfg>::Shape[0][1];
  constexpr std::size_t Basis = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261006);
  std::normal_distribution<double> gauss(0.0, 1.0);
  const auto cell = testCell();

  // every face takes a different path through the subtraction: a fault face has nothing but it
  const std::array<FaceType, Cell::NumFaces> faceTypes{
      FaceType::Regular, FaceType::FreeSurface, FaceType::DynamicRupture, FaceType::Outflow};

  for (std::size_t sample = 0; sample < 3; ++sample) {
    const auto material = coefficients::configuredMaterial<Material>(rng);
    const auto field = [&](const VectorT& /*x*/) { return material; };

    LocalIntegrationData<Cfg> local{};
    std::array<std::array<real, tensor::AplusT<Cfg>::size()>, Cell::NumFaces> weakAplus{};
    setupCell<Cfg>(cell, field, faceTypes, local, weakAplus);

    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    for (auto& value : dofs) {
      value = static_cast<real>(gauss(rng));
    }
    alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> update{};

    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      // A fault that takes the subtraction of the strong form on itself (FaultSubtractsOwnTrace)
      // leaves its face out of the corrector, and subtracts the same at its own points; the
      // identity is the one of the strong form, so the corrector stands in for it here.
      REQUIRE((appliesFaceCorrector<Cfg>(faceTypes[side]) ||
               (FaultSubtractsOwnTrace<Cfg> && faceTypes[side] == FaceType::DynamicRupture)));
    }
    // without the neighbours: their traces zero, which leaves every face its own part
    alignas(Alignment) const FaceTraceT<Cfg> zero{};
    addCorrector<Cfg>(
        dofs.data(),
        [&](const FaceTraceT<Cfg>& /*own*/, std::size_t /*side*/) { return zero.data(); },
        local,
        true,
        update.data());

    // the weak form, by hand out of the matrices it is made of
    std::array<Eigen::MatrixXd, Cell::Dim> directional;
    for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
      alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> data{};
      auto view = init::star<Cfg>::template view<0>::create(data.data());
      seissol::model::getTransposedCoefficientMatrix<Cfg>(material, dim, view);
      directional[dim] = denseOf(view, NQ, Columns);
    }
    alignas(Alignment) std::array<real, tensor::ET<Cfg>::size()> sourceData{};
    auto sourceView = init::ET<Cfg>::view::create(sourceData.data());
    seissol::model::getTransposedSourceCoefficientTensor<Cfg>(material, sourceView);
    const auto source = denseOf(sourceView, NQ, Columns);

    auto viewI = init::I<Cfg>::view::create(dofs.data());
    auto viewQ = init::Q<Cfg>::view::create(update.data());
    for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
      auto slicedI = multisim::simtensor<Cfg>(viewI, simulation);
      auto slicedQ = multisim::simtensor<Cfg>(viewQ, simulation);

      Eigen::MatrixXd field = Eigen::MatrixXd::Zero(Basis, NQ);
      for (std::size_t row = 0; row < Basis; ++row) {
        for (std::size_t column = 0; column < NQ; ++column) {
          field(row, column) = slicedI(row, column);
        }
      }

      Eigen::MatrixXd expected = field * source;
      const auto inverse =
          cell.refToSpaceJacobianInverse(VectorT(Cell::ReferenceBarycenter.data()));
      const auto addDirection = [&](auto tag) {
        constexpr std::size_t Dim = decltype(tag)::value;
        Eigen::MatrixXd star = Eigen::MatrixXd::Zero(NQ, Columns);
        for (std::size_t component = 0; component < Cell::Dim; ++component) {
          star += inverse(Dim, component) * directional[component];
        }
        const auto stiffness =
            mathMatrix<Cfg>(init::kDivM<Cfg>::template view<Dim>::create(
                                const_cast<real*>(init::kDivM<Cfg>::Values[Dim])),
                            tensor::kDivM<Cfg>::Shape[Dim][0],
                            tensor::kDivM<Cfg>::Shape[Dim][1]);
        expected += stiffness * field * star;
      };
      addDirection(std::integral_constant<std::size_t, 0>{});
      addDirection(std::integral_constant<std::size_t, 1>{});
      addDirection(std::integral_constant<std::size_t, 2>{});

      const auto addFace = [&](auto tag) {
        constexpr std::size_t Side = decltype(tag)::value;
        const auto rDivM = mathMatrix<Cfg>(init::rDivM<Cfg>::template view<Side>::create(
                                               const_cast<real*>(init::rDivM<Cfg>::Values[Side])),
                                           tensor::rDivM<Cfg>::Shape[Side][0],
                                           tensor::rDivM<Cfg>::Shape[Side][1]);
        const auto fMrT = mathMatrix<Cfg>(init::fMrT<Cfg>::template view<Side>::create(
                                              const_cast<real*>(init::fMrT<Cfg>::Values[Side])),
                                          tensor::fMrT<Cfg>::Shape[Side][0],
                                          tensor::fMrT<Cfg>::Shape[Side][1]);
        const auto aplus =
            denseOf(init::AplusT<Cfg>::view::create(weakAplus[Side].data()), NQ, Columns);
        expected += rDivM * fMrT * field * aplus;
      };
      addFace(std::integral_constant<std::size_t, 0>{});
      addFace(std::integral_constant<std::size_t, 1>{});
      addFace(std::integral_constant<std::size_t, 2>{});
      addFace(std::integral_constant<std::size_t, 3>{});

      // the quantities differ by orders of magnitude -- a stress by the moduli, a velocity by the
      // inverse density -- and entries of one quantity cancel against each other, so each is
      // measured against the size of its own column
      constexpr double Tolerance = godunovTolerance<Cfg>();
      for (std::size_t column = 0; column < Columns; ++column) {
        const double scale = std::max(1.0 / CellSize, expected.col(column).cwiseAbs().maxCoeff());
        for (std::size_t row = 0; row < Basis; ++row) {
          REQUIRE(slicedQ(row, column) ==
                  doctest::Approx(expected(row, column)).epsilon(Tolerance).scale(scale));
        }
      }
    }
  }
}

template <typename Cfg>
void constantState() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  constexpr std::size_t Columns = tensor::star<Cfg>::Shape[0][1];
  constexpr std::size_t Basis = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261007);
  std::normal_distribution<double> gauss(0.0, 1.0);
  const auto cell = testCell();
  const std::array<FaceType, Cell::NumFaces> faceTypes{
      FaceType::Regular, FaceType::Regular, FaceType::Regular, FaceType::Regular};

  for (std::size_t sample = 0; sample < 3; ++sample) {
    const auto base = coefficients::configuredMaterial<Material>(rng);
    // one field for the cell and its neighbours, so that the material is continuous across the
    // faces and varies along them as well as inside the cell
    const auto field = [&](const VectorT& x) { return varying(base, x); };

    LocalIntegrationData<Cfg> local{};
    std::array<std::array<real, tensor::AplusT<Cfg>::size()>, Cell::NumFaces> weakAplus{};
    setupCell<Cfg>(cell, field, faceTypes, local, weakAplus);

    // a constant state: the coefficients of the function one, times a value per quantity
    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    auto viewI = init::I<Cfg>::view::create(dofs.data());
    for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
      auto slicedI = multisim::simtensor<Cfg>(viewI, simulation);
      for (std::size_t quantity = 0; quantity < tensor::star<Cfg>::Shape[0][0]; ++quantity) {
        const double value = gauss(rng);
        for (std::size_t mode = 0; mode < Basis; ++mode) {
          const double coefficient = basis_function::constantCoefficient(mode);
          if (coefficient != 0.0) {
            slicedI(mode, quantity) = static_cast<real>(value * coefficient);
          }
        }
      }
    }

    // the size of what cancels: the correctors of the faces with the cell's own trace alone
    alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> localOnly{};
    // and everything the corrector adds for a regular face
    alignas(Alignment) std::array<real, tensor::Q<Cfg>::size()> update{};

    alignas(Alignment) const FaceTraceT<Cfg> zero{};
    addCorrector<Cfg>(
        dofs.data(),
        [&](const FaceTraceT<Cfg>& /*own*/, std::size_t /*side*/) { return zero.data(); },
        local,
        false,
        localOnly.data());

    // the neighbour's trace of a constant state is the cell's own, which the reflection of the
    // face keeps
    addCorrector<Cfg>(
        dofs.data(),
        [&](const FaceTraceT<Cfg>& own, std::size_t /*side*/) { return own.data(); },
        local,
        true,
        update.data());

    auto viewLocal = init::Q<Cfg>::view::create(localOnly.data());
    auto viewQ = init::Q<Cfg>::view::create(update.data());
    for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
      const auto slicedLocal = multisim::simtensor<Cfg>(viewLocal, simulation);
      const auto slicedQ = multisim::simtensor<Cfg>(viewQ, simulation);
      // a source term acts on a constant state as on any other, so there is nothing that has to
      // vanish where the solver has one, at the sample points or as the one matrix of the cell
      if constexpr (!NodalSource<Cfg> && !volumeterm::ReadsCellSource<kernel::volume<Cfg>>::value) {
        constexpr double Tolerance = std::is_same_v<real, double> ? 1e-10 : 1e-4;
        for (std::size_t column = 0; column < Columns; ++column) {
          double scale = 0.0;
          for (std::size_t row = 0; row < Basis; ++row) {
            scale = std::max(scale, std::abs(static_cast<double>(slicedLocal(row, column))));
          }
          for (std::size_t row = 0; row < Basis; ++row) {
            REQUIRE(std::abs(static_cast<double>(slicedQ(row, column))) <=
                    Tolerance * std::max(scale, 1.0 / CellSize));
          }
        }
      }
    }
  }
}

/// Whether the configuration `Cfg` runs these checks: the cell data they build carries the
/// material, not the star matrices it folds into, and they form the volume term of a time integral
/// of their own.
template <typename Cfg>
constexpr bool StrongFormChecks =
    FactoredStar<Cfg> && volumeterm::FormsVolumeTermOf<Cfg, kernel::volume<Cfg>>;

#endif

} // namespace seissol::unit_test::nodalcorrector

#if defined(SEISSOL_KERNELS_LINEARCK) || defined(SEISSOL_KERNELS_STP)
namespace seissol::unit_test {

TEST_CASE_TEMPLATE_DEFINE(
    "Strong-form corrector is the weak form where the material does not vary" *
        doctest::test_suite("model"),
    Cfg,
    StrongFormWeakEquivalence) {
  if constexpr (nodalcorrector::StrongFormChecks<Cfg>) {
    nodalcorrector::weakEquivalence<Cfg>();
  }
}
TEST_CASE_TEMPLATE_APPLY(StrongFormWeakEquivalence, ConfigsWhere<nodalcorrector::LiftsIntoField>);

TEST_CASE_TEMPLATE_DEFINE("Strong-form corrector keeps a constant state constant" *
                              doctest::test_suite("model"),
                          Cfg,
                          StrongFormConstantState) {
  if constexpr (nodalcorrector::StrongFormChecks<Cfg>) {
    nodalcorrector::constantState<Cfg>();
  }
}
TEST_CASE_TEMPLATE_APPLY(StrongFormConstantState, ConfigsWhere<nodalcorrector::LiftsIntoField>);

} // namespace seissol::unit_test
#endif

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_NODALCORRECTOR_T_H_

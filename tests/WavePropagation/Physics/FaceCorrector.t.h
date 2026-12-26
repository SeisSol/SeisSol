// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACECORRECTOR_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACECORRECTOR_T_H_

// The corrector of a face works from the traces the two cells sharing it write there (see
// _configureTraces in the generator). Checked here against what it stands for: the flux of the
// cell's own field and of the neighbour's, contracted by hand out of the matrices of the volume --
// rDivM(i) fMrT(i) I A+ for the cell's own side of its face i, and rDivM(i) fP(0) rT(j) I' A- for
// the neighbour, whose face j it is -- with the operators of the face the setup forms. Each cell
// writes its traces in its own parametrisation of the face, and the corrector reads the
// neighbour's through the reflection of the face. A face taken for another, a reflection applied
// twice or not at all, or a rotation left out shows up in that comparison and in nothing weaker.
//
// The operator of the cell's own side is the one the corrector of the build applies
// (initializer::toCorrectorForm): in the strong form it is the flux less the normal flux. There the
// corrector applies it alone, to the jump of the two traces, the cell's own less the neighbour's,
// which on a face with a neighbour is the flux of both sides only as long as the operators of the
// two sides add up to the normal flux -- the comparison with the neighbour's operator checks that
// as well. What a skin between two poroelastic cells keeps back of the filtration is not in that
// jump, and there the corrector runs a second time, for the cell's own trace alone
// (initializer::splitGodunovStates).
//
// Where the flux is the scalars at the points of a face, the corrector applies one set of them to
// the jump of the two traces, the neighbour's less the cell's own; the part of either side is then
// checked with the other trace zero, with the scalars of that part. Where it is in the interface
// variables at the points (InterfaceFlux), the face has the matrices of both materials there, and
// lifts without the material of the cell: the reference then is the flux without it.
//
// A face without a neighbour reads a trace of zeros as the neighbour's, against the operator the
// setup stores for the side outside the cell, which is zero where there is none
// (initializer::hasExteriorOperator); it is checked that way, and has to come back with the cell's
// own part alone. A condition that folds a map into the operator of the cell's own side has to
// come back with that operator, where the scalars of the face leave the folded part to a kernel of
// its own (appliesFoldApart).

#include <doctest.h>

// the material builders live with the decomposition they were written for
#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Operands.h"
#include "FaceTraces.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "InterfaceFaces.h"
#include "MaterialBuilders.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CellFlux.h"
#include "WavePropagation/Setup/InterfaceFace.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WeightApplication.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <type_traits>

namespace seissol::unit_test {

namespace facecorrectortest {

/// The configurations whose setup makes the operators of a face from the Godunov state and the
/// coefficient matrix of the normal: not those of a damaged medium, whose flux depends on its
/// state. Their corrector lifts into the field, or with the solver that keeps the memory variables
/// apart into the extended field, which has theirs as well (weightadjusted::Lifted).
template <typename Cfg>
struct HasFaceOperators : std::bool_constant<Cfg::Solver != SolverType::NonLinearCK> {};

/// Those of them whose setup folds the map of a boundary condition into the operator of the cell's
/// own side. Where the cells may be curved, a condition works at the points of the face instead
/// (see CurvedBoundary.t.h).
template <typename Cfg>
struct FoldsCondition : std::bool_constant<HasFaceOperators<Cfg>::value && !Curvilinear<Cfg>> {};

/// Those of them whose faces have one matrix per side, between cells that may have a skin between
/// them.
template <typename Cfg>
struct TakesSkin : std::bool_constant<HasFaceOperators<Cfg>::value && !NodalMaterial<Cfg> &&
                                      model::InterfaceVariables<model::MaterialOf<Cfg>>::Porous> {};

/// The boundary conditions whose operator the flux itself carries, besides a face with a
/// neighbour. Gravity and Dirichlet fold the map of their ghost state into the operator of the
/// cell's own side, checked below (compareFoldedBoundary); what is left of them, and the analytical
/// condition, is a ghost state at the nodes of the face that the neighbour matrix lifts, which is
/// not a question about the traces.
constexpr FaceType LinearFaceTypes[] = {
    FaceType::Regular, FaceType::FreeSurface, FaceType::Outflow};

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

/// The member `Face` of a family of global matrices with one per face, as the mathematics has it.
#define SEISSOL_FACE_MATRIX(NAME, FACE)                                                            \
  mathMatrix<Cfg>(init::NAME<Cfg>::template view<FACE>::create(                                    \
                      const_cast<Real<Cfg>*>(init::NAME<Cfg>::Values[FACE])),                      \
                  tensor::NAME<Cfg>::Shape[FACE][0],                                               \
                  tensor::NAME<Cfg>::Shape[FACE][1])

/// rDivM(i) and fMrT(i) of every face i, and fP(0) M2^-1, which takes the trace a cell writes on
/// one of its faces, M2 rT(j), to the one its neighbour reads there, fP(0) rT(j).
template <typename Cfg>
struct VolumeForm {
  std::array<Eigen::MatrixXd, Cell::NumFaces> rDivM;
  std::array<Eigen::MatrixXd, Cell::NumFaces> fMrT;
  Eigen::MatrixXd neighborRead;

  VolumeForm() {
    const auto setFace = [&](auto tag) {
      constexpr std::size_t Face = decltype(tag)::value;
      rDivM[Face] = SEISSOL_FACE_MATRIX(rDivM, Face);
      fMrT[Face] = SEISSOL_FACE_MATRIX(fMrT, Face);
    };
    setFace(std::integral_constant<std::size_t, 0>{});
    setFace(std::integral_constant<std::size_t, 1>{});
    setFace(std::integral_constant<std::size_t, 2>{});
    setFace(std::integral_constant<std::size_t, 3>{});
    const auto reflected = SEISSOL_FACE_MATRIX(fP, 0);
    const auto inverseMass = mathMatrix<Cfg>(
        init::M2inv<Cfg>::view::create(const_cast<Real<Cfg>*>(init::M2inv<Cfg>::Values)),
        tensor::M2inv<Cfg>::Shape[0],
        tensor::M2inv<Cfg>::Shape[1]);
    neighborRead = reflected * inverseMass;
  }
};

#undef SEISSOL_FACE_MATRIX

/// what a field holds for one fused simulation, as a matrix of modes by quantities
template <typename Cfg, typename ViewT>
auto fieldOf(ViewT view, std::size_t simulation, std::size_t quantities) -> Eigen::MatrixXd {
  constexpr std::size_t Basis = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
  auto sliced = multisim::simtensor<Cfg>(view, simulation);
  Eigen::MatrixXd field = Eigen::MatrixXd::Zero(Basis, quantities);
  for (std::size_t row = 0; row < Basis; ++row) {
    for (std::size_t column = 0; column < quantities; ++column) {
      field(row, column) = sliced(row, column);
    }
  }
  return field;
}

/// The scalars of the flux of a face, read off its operator in face coordinates, `god` times the
/// coefficient matrix of the normal, scaled as the setup scales them. A material that does not vary
/// along the face has the same at every point.
template <typename Cfg, typename GodViewT, typename StarViewT>
void setScalars(const GodViewT& god,
                const StarViewT& star,
                double scale,
                std::size_t face,
                LocalIntegrationData<Cfg>& local) {
  constexpr std::size_t NQ = tensor::QgodLocal<Cfg>::Shape[0];
  for (std::size_t c = 0; c < FluxCoefficientCount<Cfg>; ++c) {
    const auto& source = seissol::generated::OperatorTables<Cfg>::FluxCoefficientSources[c];
    double value = 0.0;
    for (std::size_t inner = 0; inner < NQ; ++inner) {
      const double g = god.isInRange(source.row, inner) ? god(source.row, inner) : 0.0;
      const double a = star.isInRange(inner, source.column) ? star(inner, source.column) : 0.0;
      value += g * a;
    }
    for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
      local.fluxCoefficients[face][c][node] = static_cast<Real<Cfg>>(scale * value);
    }
  }
}

/// The coordinates of a face: a general orthonormal frame, the normal first. The first tangent of a
/// face is one of its edges, so nothing may lean on a particular choice.
struct FaceFrame {
  std::array<CoordinateT, Cell::Dim> directions{};

  [[nodiscard]] const CoordinateT& normal() const { return directions[0]; }

  /// `material` in these coordinates, as the setup turns it before it forms the matrices of a face;
  /// an isotropic one is the same in every frame.
  template <typename MaterialT>
  [[nodiscard]] MaterialT turned(const MaterialT& material) const {
    std::array<double, 36> bond{};
    seissol::model::getBondMatrix(directions[0], directions[1], directions[2], bond);
    return seissol::model::getRotatedMaterialCoefficients(bond, material);
  }
};

/// A random frame, with its rotations.
template <typename Cfg>
FaceFrame randomRotation(std::mt19937& rng, Real<Cfg>* matT, Real<Cfg>* matTinv) {
  std::normal_distribution<double> gauss(0.0, 1.0);
  Eigen::Matrix3d noise;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      noise(i, j) = gauss(rng);
    }
  }
  Eigen::Matrix3d frame = Eigen::HouseholderQR<Eigen::Matrix3d>(noise).householderQ();
  if (frame.determinant() < 0) {
    frame.col(2) *= -1.0;
  }
  FaceFrame result;
  for (int i = 0; i < 3; ++i) {
    result.directions[i] = CoordinateT{frame(0, i), frame(1, i), frame(2, i)};
  }
  auto viewT = init::T<Cfg>::view::create(matT);
  auto viewTinv = init::Tinv<Cfg>::view::create(matTinv);
  seissol::model::getFaceRotationMatrix<Cfg>(
      result.directions[0], result.directions[1], result.directions[2], viewT, viewTinv);
  return result;
}

/// Requires the update `got` of every fused simulation to be `expected` of that simulation.
template <typename Cfg>
void requireUpdate(const Eigen::MatrixXd& got, const Eigen::MatrixXd& expected) {
  // Entries of an output quantity cancel against each other, so what one of them may be off by
  // follows the size of that quantity in the update, not its own. The quantities themselves
  // differ by orders of magnitude -- a stress by the moduli, a velocity by the inverse density --
  // so each is measured against its own column.
  constexpr double Tolerance = godunovTolerance<Cfg>();
  for (Eigen::Index column = 0; column < expected.cols(); ++column) {
    const double scale = std::max(1.0, expected.col(column).cwiseAbs().maxCoeff());
    for (Eigen::Index row = 0; row < expected.rows(); ++row) {
      REQUIRE(got(row, column) ==
              doctest::Approx(expected(row, column)).epsilon(Tolerance).scale(scale));
    }
  }
}

/// Compares the corrector of a face of this type with the flux in the volume form. A regular face
/// may have a skin of the conductance `conductance`, if the cells can have one (TakesSkin).
template <typename Cfg>
void compareAgainstVolumeForm(FaceType faceType, double conductance = model::Unsealed) {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  constexpr std::size_t NQ = tensor::QgodLocal<Cfg>::Shape[0];
  constexpr std::size_t Written = tensor::AplusT<Cfg>::Shape[1];

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261020);
  std::uniform_real_distribution<double> positive(0.4, 2.5);
  std::normal_distribution<double> gauss(0.0, 1.0);
  const VolumeForm<Cfg> volume;

  for (std::size_t sample = 0; sample < 4; ++sample) {
    const auto local = coefficients::configuredMaterial<Material>(rng);
    // a face without neighbor has the material of the cell on both sides
    const auto neighbor =
        faceType == FaceType::Regular ? coefficients::configuredMaterial<Material>(rng) : local;

    alignas(Alignment) std::array<real, tensor::T<Cfg>::size()> matT{};
    alignas(Alignment) std::array<real, tensor::Tinv<Cfg>::size()> matTinv{};
    const auto frame = randomRotation<Cfg>(rng, matT.data(), matTinv.data());

    const double fluxScale = -0.37 * positive(rng);

    // the operator of either side in face coordinates, and the star the setup folds in
    alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> godLocal{};
    alignas(Alignment) std::array<real, tensor::QgodNeighbor<Cfg>::size()> godNeighbor{};
    auto viewGodLocal = init::QgodLocal<Cfg>::view::create(godLocal.data());
    auto viewGodNeighbor = init::QgodNeighbor<Cfg>::view::create(godNeighbor.data());
    const bool skin = !std::isinf(conductance);
    if (!skin) {
      seissol::model::getTransposedGodunovState(
          frame.turned(local), frame.turned(neighbor), faceType, viewGodLocal, viewGodNeighbor);
    }
    if constexpr (TakesSkin<Cfg>::value) {
      if (skin) {
        const auto godunov = seissol::model::coupledGodunov(local, neighbor, conductance);
        for (std::size_t from = 0; from < NQ; ++from) {
          for (std::size_t to = 0; to < NQ; ++to) {
            viewGodLocal(from, to) = static_cast<real>(godunov.local(to, from));
            viewGodNeighbor(from, to) = static_cast<real>(godunov.neighbor(to, from));
          }
        }
      }
    }
    takeOwnTraceOff<Cfg>(viewGodLocal);
    alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> star{};
    auto viewStar = init::star<Cfg>::template view<0>::create(star.data());
    initializer::liftedCoefficientMatrix<Cfg>(
        frame.turned(local), AlwaysWeightAdjusted<Cfg>, viewStar);

    // the operator of either side with the rotation folded in, from the kernels the setup runs
    alignas(Alignment) std::array<real, tensor::AplusT<Cfg>::size()> aplus{};
    alignas(Alignment) std::array<real, tensor::AminusT<Cfg>::size()> aminus{};
    alignas(Alignment) std::array<real, tensor::QcorrLocal<Cfg>::size()> qcorrLocal{};
    alignas(Alignment) std::array<real, tensor::QcorrNeighbor<Cfg>::size()> qcorrNeighbor{};
    kernel::computeFluxSolverLocal<Cfg> localSolver{};
    localSolver.fluxScale = fluxScale;
    localSolver.AplusT = aplus.data();
    localSolver.QgodLocal = godLocal.data();
    localSolver.QcorrLocal = qcorrLocal.data();
    localSolver.T = matT.data();
    localSolver.Tinv = matTinv.data();
    localSolver.star(0) = star.data();
    localSolver.execute();
    kernel::computeFluxSolverNeighbor<Cfg> neighborSolver{};
    neighborSolver.fluxScale = fluxScale;
    neighborSolver.AminusT = aminus.data();
    neighborSolver.QgodNeighbor = godNeighbor.data();
    neighborSolver.QcorrNeighbor = qcorrNeighbor.data();
    neighborSolver.T = matT.data();
    neighborSolver.Tinv = matTinv.data();
    neighborSolver.star(0) = star.data();
    if (initializer::hasExteriorOperator(faceType)) {
      neighborSolver.execute();
    }
    const auto aplusDense = denseOf(init::AplusT<Cfg>::view::create(aplus.data()), NQ, Written);
    const auto aminusDense = denseOf(init::AminusT<Cfg>::view::create(aminus.data()), NQ, Written);

    // at a skin, the corrector applies the two in another form: one for the jump of the traces, and
    // one for the cell's own trace alone
    if (skin) {
      initializer::splitGodunovStates<Cfg>(godLocal.data(), godNeighbor.data());
      localSolver.execute();
      neighborSolver.execute();
    }

    // the fields of the cell and of its neighbour
    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> neighborDofs{};
    for (auto& value : dofs) {
      value = static_cast<real>(gauss(rng));
    }
    for (auto& value : neighborDofs) {
      value = static_cast<real>(gauss(rng));
    }

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      LocalIntegrationData<Cfg> localData{};
      if constexpr (NodalFlux<Cfg>) {
        std::copy(matT.begin(), matT.end(), localData.faceRotation[face]);
      } else if constexpr (InterfaceFlux<Cfg>) {
        FaceMaterials<Cfg> ownAtFace{};
        FaceMaterials<Cfg> neighborAtFace{};
        ownAtFace.fill(local);
        neighborAtFace.fill(neighbor);
        setInterfaceFace<Cfg>(
            initializer::InterfaceFace<Cfg>::straightNormals(frame.normal(), -fluxScale),
            ownAtFace,
            neighborAtFace,
            faceType,
            face,
            localData);
      } else {
        std::copy(aplus.begin(), aplus.end(), localData.nApNm1[face]);
      }

      // only a regular face has a neighbour; the others keep the trace of zeros as its trace
      const bool hasNeighbor = faceType == FaceType::Regular;
      for (std::size_t neighborFace = 0; neighborFace < (hasNeighbor ? Cell::NumFaces : 1);
           ++neighborFace) {
        // the traces the two cells write on the face, each in its own parametrisation of it
        alignas(Alignment) FaceTraceT<Cfg> own{};
        alignas(Alignment) FaceTraceT<Cfg> across{};
        alignas(Alignment) const FaceTraceT<Cfg> zero{};
        writeFaceTrace<Cfg>(dofs.data(), face, own.data());
        if (hasNeighbor) {
          writeFaceTrace<Cfg>(neighborDofs.data(), neighborFace, across.data());
        }

        alignas(Alignment) std::array<real, Lifted::Tensor::size()> update{};
        if constexpr (NodalFlux<Cfg>) {
          // the jump of the traces is the neighbour's less the cell's own, so the cell's own part
          // takes its scalars negated
          setScalars<Cfg>(viewGodLocal, viewStar, -fluxScale, face, localData);
          applyFaceCorrector<Cfg>(own.data(), zero.data(), localData, face, update.data());
          if (hasNeighbor) {
            setScalars<Cfg>(viewGodNeighbor, viewStar, fluxScale, face, localData);
            applyFaceCorrector<Cfg>(zero.data(), across.data(), localData, face, update.data());
          }
        } else {
          applyFaceCorrector<Cfg>(own.data(), across.data(), localData, face, update.data());
          if (skin) {
            LocalIntegrationData<Cfg> ownTraceData{};
            std::copy(aminus.begin(), aminus.end(), ownTraceData.nApNm1[face]);
            applyFaceCorrector<Cfg>(own.data(), zero.data(), ownTraceData, face, update.data());
          }
        }

        const auto viewI = init::I<Cfg>::view::create(dofs.data());
        const auto viewNeighbor = init::I<Cfg>::view::create(neighborDofs.data());
        const auto viewLifted = Lifted::Init::view::create(update.data());
        // the operator is shared by the simulations a configuration bundles, the field is not,
        // so every one of them has to come back right
        for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
          const auto field = fieldOf<Cfg>(viewI, simulation, NQ);
          const auto fieldAcross = fieldOf<Cfg>(viewNeighbor, simulation, NQ);
          const auto got = fieldOf<Cfg>(viewLifted, simulation, Written);
          Eigen::MatrixXd expected = volume.rDivM[face] * volume.fMrT[face] * field * aplusDense;
          if (hasNeighbor) {
            expected += volume.rDivM[face] * volume.neighborRead * volume.fMrT[neighborFace] *
                        fieldAcross * aminusDense;
          }
          requireUpdate<Cfg>(got, expected);
        }
      }
    }
  }
}

/// A Dirichlet face takes a ghost state that is a map of the cell's own state, constant over the
/// face, which the setup folds into the operator of the cell's own side (foldDirichlet). What the
/// cell's own side adds is then the flux of the operator with the map folded in.
template <typename Cfg>
void compareFoldedBoundary() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  constexpr std::size_t NQ = tensor::QgodLocal<Cfg>::Shape[0];
  constexpr std::size_t Written = tensor::AplusT<Cfg>::Shape[1];

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261021);
  std::uniform_real_distribution<double> positive(0.4, 2.5);
  std::normal_distribution<double> gauss(0.0, 1.0);
  const VolumeForm<Cfg> volume;

  const auto material = coefficients::configuredMaterial<Material>(rng);

  alignas(Alignment) std::array<real, tensor::T<Cfg>::size()> matT{};
  alignas(Alignment) std::array<real, tensor::Tinv<Cfg>::size()> matTinv{};
  const auto frame = randomRotation<Cfg>(rng, matT.data(), matTinv.data());
  // the ghost state is given in the coordinates of the face already
  alignas(Alignment) std::array<real, tensor::Tinv<Cfg>::size()> identityTinv{};
  {
    const auto identity =
        init::identityT<Cfg>::view::create(const_cast<real*>(init::identityT<Cfg>::Values));
    init::Tinv<Cfg>::view::create(identityTinv.data()).forall([&](const auto* entry, real& value) {
      value = identity.isInRange(entry[0], entry[1]) ? identity(entry[0], entry[1]) : 0;
    });
  }

  const double fluxScale = -0.37 * positive(rng);

  // the face has the cell's own material on both sides, as a boundary face has
  alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> godLocal{};
  alignas(Alignment) std::array<real, tensor::QgodNeighbor<Cfg>::size()> godNeighbor{};
  auto viewGodLocal = init::QgodLocal<Cfg>::view::create(godLocal.data());
  auto viewGodNeighbor = init::QgodNeighbor<Cfg>::view::create(godNeighbor.data());
  const auto materialInFace = frame.turned(material);
  seissol::model::getTransposedGodunovState(
      materialInFace, materialInFace, FaceType::Dirichlet, viewGodLocal, viewGodNeighbor);
  takeOwnTraceOff<Cfg>(viewGodLocal);
  alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> star{};
  auto viewStar = init::star<Cfg>::template view<0>::create(star.data());
  initializer::liftedCoefficientMatrix<Cfg>(materialInFace, AlwaysWeightAdjusted<Cfg>, viewStar);

  alignas(Alignment) std::array<real, tensor::AplusT<Cfg>::size()> aplus{};
  alignas(Alignment) std::array<real, tensor::AminusT<Cfg>::size()> aminus{};
  alignas(Alignment) std::array<real, tensor::QcorrLocal<Cfg>::size()> qcorrLocal{};
  alignas(Alignment) std::array<real, tensor::QcorrNeighbor<Cfg>::size()> qcorrNeighbor{};
  kernel::computeFluxSolverLocal<Cfg> localSolver{};
  localSolver.fluxScale = fluxScale;
  localSolver.AplusT = aplus.data();
  localSolver.QgodLocal = godLocal.data();
  localSolver.QcorrLocal = qcorrLocal.data();
  localSolver.T = matT.data();
  localSolver.Tinv = matTinv.data();
  localSolver.star(0) = star.data();
  localSolver.execute();
  kernel::computeFluxSolverNeighbor<Cfg> neighborSolver{};
  neighborSolver.fluxScale = fluxScale;
  neighborSolver.AminusT = aminus.data();
  neighborSolver.QgodNeighbor = godNeighbor.data();
  neighborSolver.QcorrNeighbor = qcorrNeighbor.data();
  neighborSolver.T = matT.data();
  neighborSolver.Tinv = identityTinv.data();
  neighborSolver.star(0) = star.data();
  neighborSolver.execute();

  // a map that mixes every quantity of the Riemann problem with every other one
  alignas(Alignment) std::array<real, tensor::dirichletMap<Cfg>::size()> dirichletMap{};
  for (auto& value : dirichletMap) {
    value = static_cast<real>(gauss(rng));
  }
  // the part the fold adds, from an operator of zeros
  alignas(Alignment) std::array<real, tensor::AplusT<Cfg>::size()> folded{};
  kernel::foldDirichlet<Cfg> foldSolver{};
  foldSolver.AplusT = folded.data();
  foldSolver.AminusT = aminus.data();
  foldSolver.Tinv = matTinv.data();
  foldSolver.dirichletMap = dirichletMap.data();
  foldSolver.execute();

  const auto aplusDense = denseOf(init::AplusT<Cfg>::view::create(aplus.data()), NQ, Written);
  const auto foldedDense = denseOf(init::AplusT<Cfg>::view::create(folded.data()), NQ, Written);

  alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
  for (auto& value : dofs) {
    value = static_cast<real>(gauss(rng));
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    LocalIntegrationData<Cfg> localData{};
    if constexpr (appliesFoldApart<Cfg>(FaceType::Dirichlet)) {
      // the setup keeps the folded part alone
      std::copy(folded.begin(), folded.end(), localData.nApNm1[face]);
      if constexpr (NodalFlux<Cfg>) {
        std::copy(matT.begin(), matT.end(), localData.faceRotation[face]);
        // a face without a neighbour takes its own part negated against the trace of zeros
        setScalars<Cfg>(viewGodLocal, viewStar, -fluxScale, face, localData);
      } else {
        FaceMaterials<Cfg> atFace{};
        atFace.fill(material);
        setInterfaceFace<Cfg>(
            initializer::InterfaceFace<Cfg>::straightNormals(frame.normal(), -fluxScale),
            atFace,
            atFace,
            FaceType::Dirichlet,
            face,
            localData);
      }
    } else {
      for (std::size_t i = 0; i < aplus.size(); ++i) {
        localData.nApNm1[face][i] = aplus[i] + folded[i];
      }
    }

    alignas(Alignment) FaceTraceT<Cfg> own{};
    alignas(Alignment) const FaceTraceT<Cfg> zero{};
    writeFaceTrace<Cfg>(dofs.data(), face, own.data());

    alignas(Alignment) std::array<real, Lifted::Tensor::size()> update{};
    applyFaceCorrector<Cfg>(own.data(), zero.data(), localData, face, update.data());
    if constexpr (appliesFoldApart<Cfg>(FaceType::Dirichlet)) {
      kernel::foldedBoundaryFlux<Cfg> foldedFlux{};
      foldedFlux.bindGlobals(seissol::Pool<Cfg>::host());
      kernels::bindOperands<Cfg>(foldedFlux,
                                 liftTarget<Cfg>(update.data()),
                                 kernels::operand<tensor::I>(dofs.data()),
                                 kernels::heldBy(localData, face));
      foldedFlux.execute(face);
    }

    const auto viewI = init::I<Cfg>::view::create(dofs.data());
    const auto viewLifted = Lifted::Init::view::create(update.data());
    for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
      const auto field = fieldOf<Cfg>(viewI, simulation, NQ);
      const auto got = fieldOf<Cfg>(viewLifted, simulation, Written);
      const Eigen::MatrixXd expected =
          volume.rDivM[face] * volume.fMrT[face] * field * (aplusDense + foldedDense);
      requireUpdate<Cfg>(got, expected);
    }
  }
}

} // namespace facecorrectortest

TEST_CASE_TEMPLATE_DEFINE("The face corrector is the flux of both sides of a face" *
                              doctest::test_suite("model"),
                          Cfg,
                          FaceCorrectorFlux) {
  for (const auto faceType : facecorrectortest::LinearFaceTypes) {
    facecorrectortest::compareAgainstVolumeForm<Cfg>(faceType);
  }
}
TEST_CASE_TEMPLATE_APPLY(FaceCorrectorFlux, ConfigsWhere<facecorrectortest::HasFaceOperators>);

TEST_CASE_TEMPLATE_DEFINE("The face corrector is the flux of both sides of a face with a skin" *
                              doctest::test_suite("model"),
                          Cfg,
                          FaceCorrectorSkin) {
  for (const double conductance : {0.0, 1e-7}) {
    CAPTURE(conductance);
    facecorrectortest::compareAgainstVolumeForm<Cfg>(FaceType::Regular, conductance);
  }
}
TEST_CASE_TEMPLATE_APPLY(FaceCorrectorSkin, ConfigsWhere<facecorrectortest::TakesSkin>);

TEST_CASE_TEMPLATE_DEFINE("A boundary condition folded into the flux of the cell's own side" *
                              doctest::test_suite("model"),
                          Cfg,
                          FaceCorrectorFold) {
  facecorrectortest::compareFoldedBoundary<Cfg>();
}
TEST_CASE_TEMPLATE_APPLY(FaceCorrectorFold, ConfigsWhere<facecorrectortest::FoldsCondition>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACECORRECTOR_T_H_

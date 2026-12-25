// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_INTERFACEFACE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_INTERFACEFACE_H_

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/InterfaceFlux.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/TraceConversion.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <type_traits>

namespace seissol::initializer {

/**
 * What a face of a cell of the configuration `Cfg`, a companion or a damaged solid, carries at its
 * points where its corrector works in the interface variables of the cell (see
 * model::InterfaceVariables): the scaled outward normal there, and the matrices that make the state
 * at the face, less the one the volume term of the cell has already, out of the variables of both
 * sides.
 *
 * With the state y* = A y_own + B y_neighbor of the Riemann problem at a point
 * (model::interfaceState), the corrector lifts the normal flux of
 *
 * - y* - y_own = B (y_neighbor - y_own) + (A + B - I) y_own on a face towards a neighbor of the
 * same medium (LocalIntegrationData::interfaceFlux has B). Both sides moving alike leave the state
 * as it is, but for the filtration through a skin between them, whose column alone is left of the
 *   second term (LocalIntegrationData::interfaceSkin);
 * - y* - y_own = (I - A) (0 - y_own) on a face without neighbor, which reads zeros in its place,
 *   where a boundary condition adds the state it makes; on a fault face the condition is the whole
 *   state, so that the matrix is the identity;
 * - (A - I) y_own + B y_neighbor on a face towards a medium of another kind, whose trace comes in
 *   the quantities of that medium (kernels::CouplingLayout).
 *
 * Where the cells may be curved, the momentum rows are in the weak form (see kernels::CurvedSplit):
 * the volume term has nothing of the traction on the face, so the corrector lifts the traction of
 * y* rather than that of the difference. On the faces of the first two kinds it adds the one of
 * y_own itself; on those of the third, A keeps it.
 *
 * A damaged solid takes such a corrector only on the faces of the third kind (kernels::
 * TakesCorrector). Its volume term is in the weak form in every row, so that A stays as it is in
 * full, and its density, the one thing of the material that its flux has, is in the matrices of
 * these faces: in the rows of the traction, which the momentum takes.
 *
 * The stress it evaluates has the background of its initial strain in it, which the cells of the
 * other media do not carry. With y0 what a damaged cell at rest has on the face per unit of time
 * (backgroundOf), both sides of the face take the state of the perturbations, and the damaged one
 * puts the background back on top, as its volume term has it: over an interval dt,
 *
 * - A (y_own - dt y0) + B y_neighbor + dt y0 = A y_own + B y_neighbor + dt (I - A) y0 in the
 * damaged cell;
 * - A y_own + B (y_neighbor - dt y0) = A y_own + B y_neighbor - dt B y0 in its neighbor.
 */
template <typename Cfg>
struct InterfaceFace {
  using real = Real<Cfg>;
  using MaterialT = model::MaterialOf<Cfg>;
  using Variables = model::InterfaceVariables<MaterialT>;
  using Matrix = Variables::Matrix;
  static constexpr std::size_t Nodes = FluxFaceNodes<Cfg>;

  static_assert(Variables::Count == InterfaceVariableCount<Cfg> &&
                    Variables::Pairs == InterfacePairs<Cfg>,
                "the kernels and the setup state a face in the same variables");

  /// Whether the cells are of a damaged solid.
  static constexpr bool Damaged = model::CarriesBackgroundStress<MaterialT>;

  /// The scaled outward normal at each point of a face.
  using Normals = std::array<Eigen::Vector3d, Nodes>;

  /// The interface variables that a damaged solid at rest has at each point of a face, per unit of
  /// time: its scaled traction and its velocity.
  using Background = std::array<Eigen::Matrix<double, 6, 1>, Nodes>;

  /// The ones of a straight face with the unit normal `normal`, where the flux takes the scale
  /// `scale`.
  static Normals straightNormals(const CoordinateT& normal, double scale) {
    Normals normals;
    normals.fill(scale * Eigen::Vector3d(normal[0], normal[1], normal[2]));
    return normals;
  }

  /// The ones of the face `face` of a cell that may be curved: scaled with the surface Jacobian, as
  /// the weight of the cell has its Jacobian determinant.
  template <typename FaceTransformT>
  static Normals curvedNormals(const FaceTransformT& face) {
    Normals normals;
    for (std::size_t node = 0; node < Nodes; ++node) {
      normals[node] = face.faceAlignedBasis(CurvedCell<Cfg>::facePoint(node))[0];
    }
    return normals;
  }

  /// Writes `normals` to `target` the way the kernels read them (faceNormal), component after
  /// component.
  static void setNormals(const Normals& normals, real* target) {
    constexpr std::size_t Stride = tensor::faceNormal<Cfg>::size(0);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      for (std::size_t node = 0; node < Nodes; ++node) {
        target[d * Stride + node] = static_cast<real>(normals[node](static_cast<Eigen::Index>(d)));
      }
    }
  }

  /**
   * The matrices of a face towards a neighbor of the same medium: from the material of the cell and
   * of its neighbor at the points, `own` and `neighbor`, and the conductance `conductance` of what
   * lies between them; into `flux`, LocalIntegrationData::interfaceFlux of the face, and in a
   * porous medium into `skin`, LocalIntegrationData::interfaceSkin.
   */
  template <typename NeighborT>
  static void setRegular(const Normals& normals,
                         const std::array<MaterialT, Nodes>& own,
                         const std::array<NeighborT, Nodes>& neighbor,
                         double conductance,
                         real* flux,
                         real* skin) {
    static_assert(model::InterfaceVariables<NeighborT>::Count == Variables::Count,
                  "both sides are of one medium");
    auto fluxView = init::interfaceFlux<Cfg>::view::create(flux);
    for (std::size_t node = 0; node < Nodes; ++node) {
      const auto state =
          model::interfaceState(own[node], neighbor[node], normals[node], conductance);
      setMatrix(fluxView, node, state.neighbor);
      if constexpr (InterfaceSkin<Cfg>) {
        const Matrix rest = state.own + state.neighbor - Matrix::Identity();
        auto skinView = init::interfaceSkin<Cfg>::view::create(skin);
        for (std::size_t l = 0; l < Variables::Count; ++l) {
          skinView(node, l) = static_cast<real>(rest(l, Variables::Count - 1));
        }
      }
    }
  }

  /// The same for a face of the type `faceType` that reads zeros in place of a neighbor: a boundary
  /// or a fault.
  static void setBoundary(const Normals& normals,
                          const std::array<MaterialT, Nodes>& own,
                          FaceType faceType,
                          real* flux,
                          real* skin) {
    auto fluxView = init::interfaceFlux<Cfg>::view::create(flux);
    for (std::size_t node = 0; node < Nodes; ++node) {
      Matrix matrix = Matrix::Identity();
      if (faceType != FaceType::DynamicRupture) {
        matrix -= model::boundaryInterfaceState(own[node], normals[node], faceType);
      }
      setMatrix(fluxView, node, matrix);
      if constexpr (InterfaceSkin<Cfg>) {
        auto skinView = init::interfaceSkin<Cfg>::view::create(skin);
        for (std::size_t l = 0; l < Variables::Count; ++l) {
          skinView(node, l) = 0;
        }
      }
    }
  }

  /**
   * What the damaged cell on one side of a face, of the configuration `DamagedCfg`, has there as
   * long as nothing moves, from what it writes on the face then, `trace` (backgroundTrace): the
   * cell itself, or its neighbor, whose trace the cell reads as any other of it (kernels::
   * convertNeighborTrace). So the corrector of the face takes off what the damaged cell writes, to
   * rounding.
   */
  template <typename DamagedCfg>
  static Background backgroundOf(const Real<DamagedCfg>* trace, const Normals& normals) {
    constexpr std::size_t Stride = tensor::faceNormal<Cfg>::size(0);
    alignas(Alignment) real normalData[Cell::Dim * Stride]{};
    setNormals(normals, normalData);

    kernel::backgroundVariables<Cfg> krnl;
    krnl.bindGlobals(seissol::Pool<Cfg>::host());
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      krnl.faceNormal(d) = normalData + d * Stride;
    }
    // (written where the configurations differ)
    // NOLINTNEXTLINE(misc-const-correctness)
    alignas(Alignment) real converted[kernels::neighborTraceSize<Cfg>()]{};
    if constexpr (std::is_same_v<DamagedCfg, Cfg>) {
      krnl.faceTrace = trace;
    } else {
      // (into the quantities of the neighbor, which needs neither a matrix nor the interval)
      kernels::convertNeighborTrace<Cfg, DamagedCfg>(trace, converted, nullptr, 0);
      krnl.coupledTrace(kernels::FamilyOf<DamagedCfg>) = converted;
    }
    alignas(Alignment) real values[tensor::backgroundVariables<Cfg>::size()]{};
    krnl.backgroundVariables = values;
    krnl.execute();

    Background background;
    const auto view = init::backgroundVariables<Cfg>::view::create(values);
    for (std::size_t node = 0; node < Nodes; ++node) {
      for (Eigen::Index k = 0; k < background[node].size(); ++k) {
        background[node](k) = view(node, k);
      }
    }
    return background;
  }

  /**
   * What a face towards a neighbor of the configuration `NeighborCfg` whose medium is of another
   * kind keeps, into `coupling`, LTS::Coupling of the face in the layout kernels::CouplingLayout;
   * the rest as for setRegular. If one of the two cells is of a damaged solid, `background` is what
   * that one has at the face at rest (backgroundOf); if it is the cell itself, `density` is the
   * density its step takes.
   */
  template <typename NeighborCfg>
  static void setCoupled(const Normals& normals,
                         const std::array<MaterialT, Nodes>& own,
                         const std::array<typename model::MaterialOf<NeighborCfg>, Nodes>& neighbor,
                         double conductance,
                         [[maybe_unused]] double density,
                         [[maybe_unused]] const Background& background,
                         real* coupling) {
    using Layout = kernels::CouplingLayout<Cfg>;
    constexpr auto Family = kernels::FamilyOf<NeighborCfg>;
    setNormals(normals, coupling + Layout::NormalOffset);
    auto ownView = init::couplingOwn<Cfg>::view::create(coupling + Layout::OwnOffset);
    auto neighborView = init::couplingNeighbor<Cfg>::template view<Family>::create(
        coupling + Layout::NeighborOffset);
    // the rows whose volume term is in the strong form: the variables like a traction come first
    constexpr std::size_t FirstStrongLinear = Curvilinear<Cfg> ? Variables::Pairs : 0;
    constexpr std::size_t FirstStrong = Damaged ? Variables::Count : FirstStrongLinear;
    for (std::size_t node = 0; node < Nodes; ++node) {
      auto state = model::interfaceState(own[node], neighbor[node], normals[node], conductance);
      if constexpr (Layout::background(Family)) {
        typename Variables::Vector rest;
        if constexpr (Damaged) {
          rest = background[node] - state.own * background[node];
          rest.template head<Variables::Pairs>() /= density;
        } else {
          rest = -(state.neighbor * background[node]);
        }
        auto view = init::couplingBackground<Cfg>::view::create(coupling +
                                                                Layout::backgroundOffset(Family));
        for (std::size_t l = 0; l < Variables::Count; ++l) {
          view(node, l) = static_cast<real>(rest(l));
        }
      }
      if constexpr (Damaged) {
        // the rate of the momentum over the density
        state.own.template topRows<Variables::Pairs>() /= density;
        state.neighbor.template topRows<Variables::Pairs>() /= density;
      }
      for (std::size_t l = FirstStrong; l < Variables::Count; ++l) {
        state.own(l, l) -= 1;
      }
      setMatrix(ownView, node, state.own);
      setMatrix(neighborView, node, state.neighbor);
    }
  }

  private:
  /// Writes `matrix` as the one of the point `node` into `view`, which has the variables it reads
  /// before those it makes.
  template <typename ViewT, typename MatrixT>
  static void setMatrix(ViewT& view, std::size_t node, const MatrixT& matrix) {
    for (Eigen::Index l = 0; l < matrix.rows(); ++l) {
      for (Eigen::Index k = 0; k < matrix.cols(); ++k) {
        view(node, k, l) = static_cast<real>(matrix(l, k));
      }
    }
  }
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_INTERFACEFACE_H_

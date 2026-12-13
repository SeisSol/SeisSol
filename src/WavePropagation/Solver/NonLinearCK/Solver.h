// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_SOLVER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_SOLVER_H_

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Numerical/TimeBasis.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/TimeCoefficients.h"

#include <cstddef>
#include <yateto/InitTools.h>

namespace seissol::kernels::solver::nonlinearck {

template <typename Cfg>
struct NonLinearLocalData;
template <typename Cfg>
struct NonLinearNeighborData;

template <typename Cfg>
class Spacetime;
template <typename Cfg>
class Time;
template <typename Cfg>
class Local;
template <typename Cfg>
class Neighbor;

/// The predictor of a material whose flux is nonlinear in its state (see codegen
/// kernels/aderdg/nonlinearck.py and docs/damage.rst), as a configuration `Cfg` runs it. A cell
/// hands its neighbours what it transports -- the time-integrated state it couples through, the
/// time-integrated stress, its internal variables and the bounds its faces scale their dissipation
/// with -- as the trace of that tensor on each face, and the corrector of a face forms the flux of
/// the face from the two traces there.
template <typename Cfg>
struct Solver {
  using SpacetimeKernelT = Spacetime<Cfg>;
  using TimeKernelT = Time<Cfg>;
  using LocalKernelT = Local<Cfg>;
  using NeighborKernelT = Neighbor<Cfg>;

  /// The bases of every expansion this solver keeps. The state expands in the basis its recursion
  /// produces; what it carries beyond the state has to be won from samples, and a monomial basis
  /// loses five digits at order six doing it. An operation of the basis gives the coefficients of
  /// both (CompoundCoefficients), and the predictor of a step takes the integral over the step and
  /// the quadrature it samples its flux with (CompoundStep).
  using TimeBasis = CompoundTimeBasis<seissol::numerical::MonomialBasis<Real<Cfg>>,
                                      seissol::numerical::LegendreBasis<Real<Cfg>>,
                                      Real<Cfg>,
                                      Cfg::ConvergenceOrder>;

  /// Which boundary conditions this solver's kernels implement.
  ///
  /// A face without a neighbor needs a ghost rule that folds into the pair of flux matrices, and
  /// for a transported tensor that means a mirror of the transported quantities: outflow needs
  /// none, a free surface has one, and a fault carries the flux its friction imposes. The
  /// conditions that impose a value instead act on the quantities of the Riemann problem, which is
  /// a narrower thing than what this solver transports -- so their kernels are not generated for
  /// this layout at all (codegen/kernels/nodalbc.py), and Setup.h has no rule to build the pair
  /// from. Stating it here turns that into a rejection at startup with the reason.
  static constexpr FaceTypeSupport implementsFaceType(FaceType faceType) {
    if (faceType == FaceType::FreeSurfaceGravity) {
      return faceTypeUnsupported("the surface elevation is imposed on the quantities of the "
                                 "Riemann problem, which is not what this solver transports");
    }
    if (faceType == FaceType::Dirichlet) {
      return faceTypeUnsupported("the Dirichlet datum is folded into the rows of the local flux "
                                 "solver, and a transported tensor has more than those rows");
    }
    if (faceType == FaceType::Analytical) {
      return faceTypeUnsupported("this predictor evaluates no time-dependent boundary condition");
    }
    if (faceType == FaceType::DynamicRupture && isDeviceOn()) {
      return faceTypeUnsupported("the friction of a point that takes its impedance from the "
                                 "damage of both sides runs on the host only, so far");
    }
    return faceTypeSupported();
  }

  /// No memory variables.
  static constexpr bool FusedMechanisms = true;

  /// The flux solvers of a face are built from the flux of the face normal, as there is no Godunov
  /// state of what the cells transport (SolverSetup::assembleTabulatedFaceFlux).
  static constexpr bool FluxSolverFromTable = true;

  /// The volume term is in the weak form, so the corrector of a face applies the whole flux of the
  /// face; a fault face supplies its flux through the fault, and takes no corrector.
  static constexpr bool CorrectsFaultFaces = false;

  /// The device kernels of a face take one face, with a member of their family per side, as the
  /// host kernels do (see kernels::FusesFaces).
  static constexpr bool FusesFaces = false;

  /// The trace of a step folds into the buffer of a coarser neighbour by a kernel of its own
  /// (kernel::accumulateFaceTrace): the bounds of the dissipation are a maximum, not a sum (see
  /// kernels::accumulateFaceTrace).
  static void accumulateFaceTrace(Real<Cfg>* buffer, const Real<Cfg>* trace);

  /// The same, on the device, for the `count` pairs of `buffers` and `traces`, on `stream`.
  static void accumulateFaceTracesBatched(Real<Cfg>** buffers,
                                          const Real<Cfg>** traces,
                                          std::size_t count,
                                          void* stream);

  static constexpr std::size_t IntegralsSize = tensor::I<Cfg>::size();

  /// The expansion of the state, and behind it the expansion of what the cell carries beyond it.
  /// The second has no recursion to come out of, so it is projected from the samples of the step --
  /// and a neighbour on a coarser cluster reconstructs a subinterval of the stress from it rather
  /// than rebuilding the stress out of this cell's material.
  static constexpr std::size_t DerivativesSize = yateto::computeFamilySize<tensor::dQ<Cfg>>() +
                                                 kernels::familySize<tensor::transportDer<Cfg>>();

  /// What a cell writes on a face: the trace of what it transports, and the traces of the two
  /// expansions and of the bounds (see codegen NonLinearCK.faceDerivativeTraces).
  static constexpr std::size_t FaceTraceSize = kernels::size<tensor::faceTrace<Cfg>>();
  static constexpr std::size_t FaceDerivativesSize =
      yateto::computeFamilySize<tensor::faceDerivatives<Cfg>>();

  using LocalData = NonLinearLocalData<Cfg>;
  using NeighborData = NonLinearNeighborData<Cfg>;
};

} // namespace seissol::kernels::solver::nonlinearck
#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_SOLVER_H_

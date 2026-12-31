// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_BASICTYPEDEFS_H_
#define SEISSOL_SRC_CORE_COMMON_BASICTYPEDEFS_H_

#include <array>
#include <cstdint>
#include <string_view>
namespace seissol {

/// What the cells of a layer are to the halo exchange: ghost cells belong to other ranks and get
/// their data from it, copy cells belong to this rank and have a face to another rank, and interior
/// cells are the rest. A copy layer may hold the interior cells of its time cluster as well (see
/// initializer::combineCopyInterior()).
enum class HaloType { Ghost, Copy, Interior };

/**
 * What happens at a face of a cell: it joins two cells, directly or by a fault, or it closes the
 * domain with a boundary condition.
 *
 * A type also has to be in FaceTypes, in faceTypeName() and in getBCType(); what enumerates or
 * names face types derives from those. Every material states whether the type is defined for it
 * (MaterialSetup::supportsFaceType), and every solver whether it implements it
 * (implementsFaceType).
 */
enum class FaceType : uint8_t {
  /// joins two cells, also across a periodic boundary
  Regular = 0,

  /// free surface: the traction vanishes
  FreeSurface = 1,

  /// free surface that moves, with the hydrostatic pressure of its own elevation
  FreeSurfaceGravity = 2,

  /// fault: joins two cells with a friction law between them
  DynamicRupture = 3,

  /// the state outside is an affine map of the one inside, read from a file
  Dirichlet = 4,

  /// absorbing: waves leave, nothing comes in
  Outflow = 5,

  // periodic boundary (obsolete; now equivalent to Regular)
  // Periodic = 6,

  /// the state outside is the analytical solution of the initial condition
  Analytical = 7,

  /// wall without friction, and plane of symmetry: nothing moves across it, and it takes no
  /// traction along it
  Roller = 8,

  /// rigid wall: nothing moves at it
  Fixed = 9
};

/// All face types. The enum values are not contiguous, so iterate this array instead of a
/// numeric range.
constexpr std::array<FaceType, 9> FaceTypes = {FaceType::Regular,
                                               FaceType::FreeSurface,
                                               FaceType::FreeSurfaceGravity,
                                               FaceType::DynamicRupture,
                                               FaceType::Dirichlet,
                                               FaceType::Outflow,
                                               FaceType::Analytical,
                                               FaceType::Roller,
                                               FaceType::Fixed};

/// The name a face type is referred to by in the mesh face map and in diagnostics.
constexpr std::string_view faceTypeName(FaceType faceType) {
  switch (faceType) {
  case FaceType::Regular:
    return "regular";
  case FaceType::FreeSurface:
    return "freeSurface";
  case FaceType::FreeSurfaceGravity:
    return "freeSurfaceGravity";
  case FaceType::DynamicRupture:
    return "dynamicRupture";
  case FaceType::Dirichlet:
    return "dirichlet";
  case FaceType::Outflow:
    return "outflow";
  case FaceType::Analytical:
    return "analytical";
  case FaceType::Roller:
    return "roller";
  case FaceType::Fixed:
    return "fixed";
  }
  return "unknown";
}

/**
 * Whether a face type is available in a given context, and if not, why.
 *
 * Two independent contexts use this: a material model states which boundary conditions are
 * defined for it, and a solver states which ones its kernels implement. The distinction
 * matters because the two are fixed by different things -- a missing solver implementation
 * can be added, while a boundary condition that is not formulated for a material cannot.
 */
struct FaceTypeSupport {
  bool supported{true};
  std::string_view reason;
};

constexpr FaceTypeSupport faceTypeSupported() { return {}; }

constexpr FaceTypeSupport faceTypeUnsupported(std::string_view reason) {
  return {.supported = false, .reason = reason};
}

/// Whether a face joins its cell to another one or closes the domain (see getBCType()).
enum class BCType {
  /// a face between two cells
  Internal,

  /// a face at the boundary of the domain, which the local kernel computes completely
  External,

  /// a face type that getBCType() does not know
  Unknown
};

// Once the FaceType enum is updated, make sure to update these methods here as well.

constexpr BCType getBCType(FaceType faceType) {
  if (faceType == FaceType::Regular || faceType == FaceType::DynamicRupture) {
    return BCType::Internal;
  }
  if (faceType == FaceType::FreeSurface || faceType == FaceType::FreeSurfaceGravity ||
      faceType == FaceType::Dirichlet || faceType == FaceType::Analytical ||
      faceType == FaceType::Outflow || faceType == FaceType::Roller ||
      faceType == FaceType::Fixed) {
    return BCType::External;
  }

  // should never happen, unless you forgot to implement something
  return BCType::Unknown;
}

/// Checks if a face type is an internal face (i.e. there are two cells adjacent to it).
/// That includes all interior and dynamic rupture faces, but also periodic faces.
constexpr bool isInternalFaceType(FaceType faceType) {
  return getBCType(faceType) == BCType::Internal;
}

/// Whether the domain ends at the face with something that holds some of the quantities at values
/// of its own: a free surface the tractions, a wall velocities. The waves that it sends back into
/// the cell give the others.
constexpr bool holdsQuantities(FaceType faceType) {
  return faceType == FaceType::FreeSurface || faceType == FaceType::Roller ||
         faceType == FaceType::Fixed;
}

/// The work of a layer on the device that it keeps as a compute graph to launch it again; a part of
/// the key of the graph (see initializer::GraphKey).
enum class ComputeGraphType {
  /// the prediction, in a step that starts the buffers of the cells anew
  AccumulatedVelocities = 0,
  /// the prediction, in a step that adds to the buffers of the cells
  StreamedVelocities,
  /// the correction
  NeighborIntegral,
  /// the interpolation to the faces of the faults, with their friction if it is on the device
  DynamicRuptureInterface,
  /// the plastic correction
  Plasticity,
  Sponge,
  Equilibrium,
  Count
};

} // namespace seissol

#endif // SEISSOL_SRC_CORE_COMMON_BASICTYPEDEFS_H_

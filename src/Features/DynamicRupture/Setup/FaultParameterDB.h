// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FAULTPARAMETERDB_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FAULTPARAMETERDB_H_

#include "Core/Data/DataReader.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/QueryGenerator.h"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::initializer {

/// The quadrature points of the given fault faces, in the quadrature rule of the configuration
/// `Cfg`.
template <typename Cfg>
class FaultGPGenerator : public QueryGenerator {
  public:
  FaultGPGenerator(const seissol::geometry::MeshReader& meshReader,
                   const std::vector<std::size_t>& faceIDs)
      : meshReader_(meshReader), faceIDs_(faceIDs) {}
  [[nodiscard]] data::DataTable generate() const override;

  private:
  const seissol::geometry::MeshReader& meshReader_;
  const std::vector<std::size_t>& faceIDs_;
};

/// One of the two sides of a fault face of the mesh.
struct FaultSide {
  std::size_t meshFace{};
  //! 0 for the plus side of the face, 1 for the minus side
  std::uint8_t side{};
};

/**
 * Sides of fault faces of the mesh at the points `points` of a face, given in the coordinates of
 * the plus face (see dr::quadraturePoint()): per side, in the order of `sides`, the points, each
 * pulled by InwardPull into the cell of that side and asked for with the group of that cell, which
 * may be a ghost cell.
 */
class FaultSidesGenerator : public QueryGenerator {
  public:
  FaultSidesGenerator(const seissol::geometry::MeshReader& meshReader,
                      std::vector<FaultSide> sides,
                      std::vector<seissol::geometry::FaceTransform::FaceVectorT> points)
      : meshReader_(meshReader), sides_(std::move(sides)), points_(std::move(points)) {}
  [[nodiscard]] data::DataTable generate() const override;

  private:
  const seissol::geometry::MeshReader& meshReader_;
  std::vector<FaultSide> sides_;
  std::vector<seissol::geometry::FaceTransform::FaceVectorT> points_;
};

/// A fault face, and where the arrays that its parameters go to hold it.
struct FaultFacePosition {
  //! its index in the faults of the mesh
  std::size_t meshFace{};
  std::size_t position{};
};

/**
 * The parameters that the fault files give at the points of the fault faces. The layers of the
 * faces first say what they need (see request()). Then evaluate() opens each file once, and
 * evaluates it once for the points of all layers together, however many clusters and
 * configurations the faces have.
 */
class FaultParameterDB {
  public:
  /// For the faults of `meshReader`, which has to outlive this, with the files that `models` opens.
  FaultParameterDB(const seissol::geometry::MeshReader& meshReader, data::ModelLoader models)
      : meshReader_(meshReader), models_(std::move(models)) {}

  /**
   * Asks for parameters at the quadrature points of fault faces, in the quadrature rule of the
   * configuration `Cfg`.
   * @param fileName the fault file. The processes have to ask for the same files, also for one that
   * none of their own faces needs: opening it can take all of them.
   * @param faces the faces, which may be none
   * @param simulations the simulations that take the values, of those that `Cfg` fuses
   * @param parameters the parameters by their names in the file, each with the reals of `Cfg` that
   * evaluate() writes to: one per face, padded point and fused simulation, the simulations next to
   * each other
   */
  template <typename Cfg>
  void request(const std::string& fileName,
               const std::vector<FaultFacePosition>& faces,
               const std::vector<std::size_t>& simulations,
               const std::unordered_map<std::string, void*>& parameters);

  /// Writes the values of all requests, which are done with then.
  void evaluate();

  private:
  /// What one call of request() asks for: some parameters at the points of some faces.
  struct Request {
    data::DataTable points;
    /// writes the values of a parameter at the points to where they go
    std::function<void(const std::string& parameter, const double* values)> store;
  };

  const seissol::geometry::MeshReader& meshReader_;
  data::ModelLoader models_;
  /// The requests by their files, and by the parameters they ask for: a file may give some of its
  /// parameters for a part of the faults only, e.g. the pore pressure in a porous medium.
  std::map<std::string, std::map<std::set<std::string>, std::vector<Request>>> requests_;
};

/// The parameters that the fault parameter file `fileName` provides, which `models` opens; none if
/// there is no file.
std::set<std::string> faultProvides(const data::ModelLoader& models, const std::string& fileName);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FAULTPARAMETERDB_H_

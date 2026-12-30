// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_BASEDRINITIALIZER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_BASEDRINITIALIZER_H_

#include "Core/Common/InputAux.h"
#include "Core/Data/DataReader.h"
#include "Core/Geometry/MeshReader.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>

namespace seissol::dr::initializer {

/// What the initializers of the rupture use of the run: its mesh, and where its fault faces lie in
/// the storage.
struct FaultMesh {
  const seissol::geometry::MeshReader& mesh;
  const DynamicRupture::Backmap& backmap;
};

/// Sets what the fault faces in the storage start from: reads the parameters that vary along the
/// fault from easi files (see FaultParameterDB), and derives the initial state of the friction law
/// (e.g. its friction coefficient) from them and from the DRParameters. Each friction law has an
/// initializer derived from this one.
class BaseDRInitializer {
  protected:
  //! (none without fault files: see the constructor that takes no mesh)
  std::optional<FaultMesh> faultMesh_;
  /**
   * reference to the dynamic rupture parameters, which describe the global behaviour
   */
  std::shared_ptr<seissol::initializer::parameters::DRParameters> drParameters_;

  /**
   * opens the fault parameter files
   */
  data::ModelLoader models_;

  /// The names of the parameters that the fault file of the first simulation provides (see
  /// DRParameters::faultFileNames); those of the others have to provide the same ones.
  seissol::initializer::FaultParameterNames faultParameterNames_;

  /**
   * Characterizes how the initial stress on the fault is provided.
   */
  enum class Parametrization { Traction, Cartesian };

  public:
  /// For the faults of `faultMesh`, with their parameters in the fault files that `drParameters`
  /// names and `models` opens.
  BaseDRInitializer(
      const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
      const FaultMesh& faultMesh,
      data::ModelLoader models)
      : faultMesh_(faultMesh), drParameters_(drParameters), models_(std::move(models)),
        faultParameterNames_(models_, drParameters->faultFileNames.at(0).value_or("")) {};

  /**
   * Without a mesh and fault files: such an initializer only derives the initial state of the
   * friction law from parameters already in the storage (see deriveInitialState()), e.g. on the
   * synthetic faults of the proxy.
   */
  explicit BaseDRInitializer(
      const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters)
      : drParameters_(drParameters) {}

  virtual ~BaseDRInitializer() = default;

  /**
   * Main function to initialize all fault dependent parameters: reads them (readFault()), and
   * derives the initial state of the friction law from them (deriveInitialState()).
   */
  void initializeFault(DynamicRupture::Storage& drStorage);

  /**
   * Derives what the friction law starts from (e.g. its friction coefficient and its state, and
   * the variables of the outputs) from the parameters in the storage, which readFault() reads;
   * needs neither the mesh nor the fault files.
   */
  virtual void deriveInitialState(DynamicRupture::Storage& drStorage);

  /**
   * The parameters that the fault files give per point besides the stresses, by their names there:
   * those of the friction law (see addAdditionalParameters()), of the drag of the roughness and of
   * the opening of the faults, with where they go in the storage, for the faces of `layer`.
   */
  std::unordered_map<std::string, void*> lawParameters(DynamicRupture::Layer& layer);

  protected:
  /**
   * Reads the parameters of the faults from the fault files, at the points of the faces of the
   * mesh: the initial and the nucleation stresses, which it rotates to the coordinate systems of
   * the faces, and the others (see lawParameters()).
   */
  virtual void readFault(DynamicRupture::Storage& drStorage);

  /// Takes the values that the fault files gave for the faces of a layer to the storage.
  using StoreLayer = std::function<void()>;

  /**
   * Reads the fault files once for all layers of `drStorage`: `request` asks for the parameters of
   * a layer (see requestParameters()), and returns what takes them to the storage after the files
   * have been read. The faults between porous media also get the skins that the files give them.
   */
  void readLayers(
      DynamicRupture::Storage& drStorage,
      const std::function<StoreLayer(seissol::initializer::FaultParameterDB& faultParameterDB,
                                     DynamicRupture::Layer& layer)>& request);

  /// the mesh of the faults; only an initializer that has one reads them
  [[nodiscard]] const FaultMesh& faultMesh() const;

  /**
   * Adds the parameters that the friction law reads from the fault files besides the stresses; none
   * by default. The initializers of the friction laws override it.
   * @param parameterToStorageMap the parameters by their names in the fault files, each with the
   * memory for its values at the points of all faces of `layer`, in the reals of the configuration
   * of the layer
   * @param layer the faces of the fault
   */
  virtual void
      addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                              DynamicRupture::Layer& layer);

  /**
   * Initialize all other variables:
   * ruptureTimePending
   * peakSlipRate
   * ruptureTime
   * dynStressTime
   * accumulatedSlipMagnitude
   * slip1
   * slip2
   * slipRateMagnitude
   * traction1
   * traction2
   * @param layer reference to a Storage layer
   */
  static void initializeOtherVariables(DynamicRupture::Layer& layer);

  /**
   * Asks `faultParameterDB` for the parameters of `parameterToStorageMap` for the faces of `layer`,
   * which compute in the configuration `Cfg`: every copy of the faces from the fault files of the
   * simulations it holds.
   */
  template <typename Cfg>
  void requestParameters(seissol::initializer::FaultParameterDB& faultParameterDB,
                         DynamicRupture::Layer& layer,
                         const std::unordered_map<std::string, void*>& parameterToStorageMap);

  /**
   * The fault file of the simulation `simid`: the simulations after the last one of the run repeat
   * the first ones, and one without a fault file of its own takes that of the first.
   */
  [[nodiscard]] const std::string& faultFileOf(std::size_t simid) const;

  /// Logs the quadrature rule of every configuration that fault faces compute in.
  static void logQuadratureRules(DynamicRupture::Storage& drStorage);

  /// Whether the fault file provides the parameter (see faultParameterNames_).
  [[nodiscard]] bool faultProvides(const std::string& parameter) const;

  /// The name under which the fault file provides a parameter with deprecated names (see
  /// FaultParameterNames::alternatives()).
  [[nodiscard]] std::string faultNameAlternatives(const std::vector<std::string>& parameter) const;

  private:
  /**
   * Asks `faultParameterDB` for the hydraulic conductance of the faults at the faces of `layer`, if
   * they lie between porous media, and returns what gives them the skins that follow from it (see
   * addSkins()).
   */
  StoreLayer requestSkins(seissol::initializer::FaultParameterDB& faultParameterDB,
                          DynamicRupture::Layer& layer);

  /**
   * Checks how the initial stress (nucleation stress) is characterized. The user can either provide
   * the traction "T_n", "T_s", "T_d" ("Tnuc_n", "Tnuc_s", "Tnuc_d") or the full stress tensor
   * "s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz" ("nuc_xx", "nuc_yy", "nuc_zz", "nuc_xy",
   * "nuc_yz", "nuc_xz"). The user either has to provide all three traction components or all six
   * stress components, but no mixture.
   * @param readNucleation the number of the nucleation, from 1, or 0 for the initial stress; from
   * the second one on, it is part of the names ("Tnuc2_n", "nuc2_xx")
   * @param withPressure whether the faces lie in a porous medium, whose pore pressure the stress
   * comes with
   * @return the names of the components, the pore pressure last if it is one of them, and which of
   * the two ways they stand for
   */
  std::pair<std::vector<std::string>, Parametrization> stressIdentifiers(int readNucleation,
                                                                         bool withPressure);

  /**
   * The fault parameter that carries the onset of a nucleation, per point. Where the fault does
   * not provide it, the onset of the parameter file holds for all points of that nucleation.
   */
  static std::string onsetIdentifier(int readNucleation);

  /**
   * The fault parameter that carries the rise time of a nucleation, per point. Where the fault
   * does not provide it, the rise time of the parameter file holds for all points of that
   * nucleation.
   */
  static std::string riseTimeIdentifier(int readNucleation);
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_BASEDRINITIALIZER_H_

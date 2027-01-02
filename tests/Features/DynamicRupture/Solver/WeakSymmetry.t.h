// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// The additional stress fields of the cells at the faults (see LTSWeakSymmetry): which cells have
// them, and what the kernels of a time step make of them in one cell, against integrals over the
// cell and its face on the fault. tests/python/codegen/test_weak_symmetry.py is about the fields
// themselves; what a fault gains from them, the exact solutions of tests/verification show.

#include <doctest.h>

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/TimeStepping/Layout/Halo.h"
#include "Features/DynamicRupture/Setup/WeakSymmetryMatrices.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryFields.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/Solver.h"

#include <Eigen/Cholesky>
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/LU>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>
#include <random>
#include <type_traits>
#include <utility>
#include <vector>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryRecorder.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStage.h"
#include "WavePropagation/Solver/Storage.h"

#include <Device/device.h>
#include <functional>
#include <memory>
#endif

namespace seissol::unit_test {

namespace weaksymmetry {

template <typename Cfg>
struct HasFields : std::bool_constant<LTSWeakSymmetry::Available<Cfg>> {};
/// The configurations built into the executable whose cells can have the fields.
using Configs = ConfigsWhere<HasFields>;

/// The components of a symmetric tensor in the order of the quantities.
constexpr std::array<std::array<Eigen::Index, 2>, 6> Components{
    {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};

/// A solid with numbers of the order one, so that the tests of single precision have none that are
/// small next to the others.
template <typename Cfg>
model::MaterialOf<Cfg> solid() {
  model::MaterialOf<Cfg> material{};
  if constexpr (requires { material.c11; }) {
    model::ElasticMaterial isotropic{};
    isotropic.rho = 1.3;
    isotropic.mu = 1.7;
    isotropic.lambda = 2.1;
    material = model::MaterialOf<Cfg>(isotropic);
    material.c11 *= 1.3;
    material.c55 *= 0.8;
    material.c14 = 0.2;
    material.c26 = -0.1;
  } else {
    material.rho = 1.3;
    material.mu = 1.7;
    material.lambda = 2.1;
  }
  return material;
}

/// A cell of which one face is on a fault, with its fields and with arbitrary unknowns, and the
/// integrals that the kernels compute, as sums over points. All of them are for one simulation, and
/// over the volume of the reference cell.
template <typename Cfg>
class CellAtFault {
  public:
  using real = Real<Cfg>;
  static constexpr std::size_t Simulations = Cfg::NumSimulations;
  static constexpr std::size_t Functions = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
  static constexpr std::size_t Quantities = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg> + 1];
  static constexpr std::size_t Fields = weakSymmetryFields::tensor::solve<Cfg>::Shape[0];
  static constexpr std::size_t VelocityOffset = 6;

  using Coefficients = Eigen::MatrixXd;
  using Amplitudes = Eigen::VectorXd;

  /// The size of a tensor, or of any member of a family whose members are alike.
  template <typename TensorT>
  static constexpr std::size_t sizeOf() {
    if constexpr (requires { TensorT::size(); }) {
      return TensorT::size();
    } else {
      return TensorT::size(0);
    }
  }

  template <typename TensorT>
  struct Array {
    static constexpr std::size_t Size = sizeOf<TensorT>();
    alignas(Alignment) real data[Size]{};
    // NOLINTNEXTLINE(google-explicit-constructor,misc-explicit-constructor)
    operator real*() { return data; }
  };
  using Dofs = Array<tensor::Q<Cfg>>;

  CellAtFault(std::size_t cellSide, dr::FaultSide faultSide, bool mirrored)
      : side(cellSide), onSide(faultSide), material(solid<Cfg>()) {
    // a cell without any symmetry; its mirror image has a negative determinant
    std::array<CoordinateT, Cell::NumVertices> vertices{
        {{0.1, 0.2, -0.1}, {1.3, 0.1, 0.2}, {0.3, 1.1, 0.1}, {0.2, 0.5, 0.9}}};
    if (mirrored) {
      for (auto& vertex : vertices) {
        vertex[0] = -vertex[0];
      }
    }
    jacobian = geometry::AffineTransform(vertices).jacobian();
    volumeRatio = std::abs(jacobian.determinant());

    const auto corner = [&](int node) -> Eigen::Vector3d {
      return Eigen::Vector3d(vertices[node].data());
    };
    const auto& nodes = MeshTools::FACE2NODES[side];
    Eigen::Vector3d normal =
        (corner(nodes[1]) - corner(nodes[0])).cross(corner(nodes[2]) - corner(nodes[0]));
    doubledArea = normal.norm();
    normal /= doubledArea;
    if (normal.dot(corner(MeshTools::FACE2MISSINGNODE[side]) - corner(nodes[0])) > 0) {
      normal = -normal;
    }
    // that of the fault points from its plus side to its minus side
    outward = onSide == dr::FaultSide::Plus ? 1 : -1;
    normal *= outward;
    const Eigen::Vector3d tangent = normal.cross(Eigen::Vector3d(0.3, -0.5, 0.8)).normalized();
    frame << normal, tangent, normal.cross(tangent);

    std::copy_n(frame.col(0).data(), Cell::Dim, face.normal.data());
    std::copy_n(frame.col(1).data(), Cell::Dim, face.tangent1.data());
    std::copy_n(frame.col(2).data(), Cell::Dim, face.tangent2.data());
    face.side = static_cast<std::int8_t>(side);
    face.neighborSide = static_cast<std::int8_t>(side);

    dr::setupWeakSymmetryCell<Cfg>(jacobian, material, face, side, matrices);
    tractions = dr::tractionOfFields(jacobian, face, onSide);
    auto tractionOfFields =
        weakSymmetryFields::init::tractionOfFields<Cfg>::view::create(tractionMatrix);
    tractionOfFields.setZero();
    for (std::size_t component = 0; component < Cell::Dim; ++component) {
      for (std::size_t i = 0; i < TractionQuantities.size(); ++i) {
        tractionOfFields(component, TractionQuantities[i]) =
            static_cast<real>(tractions(i, component));
      }
    }
  }

  /// The place of the points of the fault among the relations of the cells of a face.
  [[nodiscard]] std::size_t relation() const { return onSide == dr::FaultSide::Plus ? 0 : 1; }

  // --- the values of an array ------------------------------------------------

  void fillRandom(real* data, std::size_t count) {
    std::uniform_real_distribution<double> value(-1, 1);
    std::generate_n(data, count, [&] { return static_cast<real>(value(generator)); });
  }

  template <typename TensorT>
  void fillRandom(Array<TensorT>& array) {
    fillRandom(array.data, array.Size);
  }

  static Coefficients coefficients(real* data, std::size_t simulation) {
    auto view = init::Q<Cfg>::view::create(data);
    auto ofSimulation = multisim::simtensor<Cfg>(view, simulation);
    Coefficients result(Functions, Quantities);
    for (std::size_t k = 0; k < Functions; ++k) {
      for (std::size_t p = 0; p < Quantities; ++p) {
        result(k, p) = ofSimulation(k, p);
      }
    }
    return result;
  }

  static Amplitudes amplitudes(real* data, std::size_t simulation) {
    auto view = weakSymmetryFields::init::amplitude<Cfg>::view::create(data);
    auto ofSimulation = multisim::simtensor<Cfg>(view, simulation);
    Amplitudes result(Fields);
    for (std::size_t i = 0; i < Fields; ++i) {
      result(i) = ofSimulation(i);
    }
    return result;
  }

  // --- the fields ------------------------------------------------------------

  /// What the prediction adds to the unknowns for the amplitudes, on top of `dofs`.
  void startPrediction(real* dofs, real* saved, const real* amplitude) {
    weakSymmetry::kernel::startPrediction<Cfg> krnl;
    krnl.bindGlobals(seissol::Pool<Cfg>::host());
    krnl.Q = dofs;
    krnl.saved = saved;
    krnl.amplitude = amplitude;
    krnl.stressOfFields = matrices.stressOfFields;
    krnl.execute(side);
  }

  /// Ends a prediction of the length `timestep` with the derivatives `derivatives`.
  void endPrediction(real* derivatives,
                     real* integral,
                     real* dofs,
                     const real* saved,
                     const real* amplitude,
                     real* misfit,
                     real* forFaces,
                     double timestep) {
    weakSymmetry::kernel::endPrediction<Cfg> krnl;
    krnl.bindGlobals(seissol::Pool<Cfg>::host());
    const auto timeBasis = kernels::timeBasis<Cfg>();
    const auto powers = timeBasis.integrate(0, timestep, timestep);
    const auto atEnd = timeBasis.point(timestep, timestep);
    for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
      krnl.dQ(i) = derivatives + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
      krnl.integralPower(i) = powers[i];
      if (i > 0) {
        krnl.changePower(i) = atEnd[i];
      }
    }
    krnl.I = integral;
    krnl.Q = dofs;
    krnl.saved = saved;
    krnl.amplitude = amplitude;
    krnl.misfit = misfit;
    krnl.forFaces = forFaces;
    krnl.stressOfFields = matrices.stressOfFields;
    krnl.strainForFields = matrices.strainForFields;
    krnl.velocityForFields = matrices.velocityForFields;
    krnl.execute(side);
  }

  /// The part of the fields with the amplitudes `amplitude` that the degrees of freedom hold, as
  /// their coefficients: what its neighbors do not see of the cell.
  Coefficients heldBy(const real* amplitude, std::size_t simulation) {
    Dofs dofs;
    Dofs saved;
    Dofs integral;
    startPrediction(dofs, saved, amplitude);
    alignas(Alignment) real derivatives[yateto::computeFamilySize<tensor::dQ<Cfg>>()]{};
    std::copy_n(dofs.data, tensor::Q<Cfg>::size(), derivatives);
    Array<weakSymmetryFields::tensor::misfit<Cfg>> misfit;
    Array<weakSymmetryFields::tensor::forFaces<Cfg>> forFaces;
    endPrediction(derivatives, integral, dofs, saved, amplitude, misfit, forFaces, 1);
    return -coefficients(derivatives, simulation);
  }

  /// heldBy() for each of the fields with the amplitude one.
  std::vector<Coefficients> heldByEach() {
    std::vector<Coefficients> held(Fields);
    for (std::size_t i = 0; i < Fields; ++i) {
      Array<weakSymmetryFields::tensor::amplitude<Cfg>> amplitude;
      auto view = weakSymmetryFields::init::amplitude<Cfg>::view::create(amplitude);
      multisim::simtensor<Cfg>(view, 0)(i) = 1;
      held[i] = heldBy(amplitude, 0);
    }
    return held;
  }

  // --- the integrals ---------------------------------------------------------

  /// The strain of a stress, from the stiffness of the material.
  [[nodiscard]] Eigen::Matrix3d strainOf(const Eigen::Matrix3d& stress) const {
    using Vector6 = Eigen::Vector<double, 6>;
    std::array<double, 81> data{};
    material.getFullStiffnessTensor(data);
    const auto stiffness = seissol::general::init::stiffnessTensor::view::create(data.data());
    // in components whose sum of squares is that of the tensor, so that the matrix is symmetric
    const auto factor = [](std::size_t component) {
      return component < Cell::Dim ? 1.0 : std::numbers::sqrt2;
    };
    Eigen::Matrix<double, 6, 6> matrix;
    Vector6 given;
    for (std::size_t row = 0; row < Components.size(); ++row) {
      const auto [i, j] = Components[row];
      given(row) = factor(row) * stress(i, j);
      for (std::size_t column = 0; column < Components.size(); ++column) {
        const auto [k, l] = Components[column];
        matrix(row, column) = factor(row) * factor(column) * stiffness(i, j, k, l);
      }
    }
    const Vector6 solution = matrix.llt().solve(given);
    Eigen::Matrix3d strain;
    for (std::size_t row = 0; row < Components.size(); ++row) {
      const auto [i, j] = Components[row];
      strain(i, j) = solution(row) / factor(row);
      strain(j, i) = strain(i, j);
    }
    return strain;
  }

  static Eigen::Matrix3d stressOf(const Eigen::RowVectorXd& quantities) {
    Eigen::Matrix3d stress;
    for (std::size_t i = 0; i < Components.size(); ++i) {
      stress(Components[i][0], Components[i][1]) = quantities(i);
      stress(Components[i][1], Components[i][0]) = quantities(i);
    }
    return stress;
  }

  /// (C^-1 sigma, S_i) for the stresses sigma of `coefficients`.
  Amplitudes strainTimesFields(const Coefficients& coefficients) {
    const auto held = heldByEach();
    const auto [points, weights] = quadrature::simplexRule<Cell::Dim>(Cfg::ConvergenceOrder + 1);
    Amplitudes result = Amplitudes::Zero(Fields);
    for (std::size_t q = 0; q < points.size(); ++q) {
      const auto values = functionsAt(points[q]);
      const Eigen::Matrix3d strain = strainOf(stressOf(values * coefficients));
      for (std::size_t i = 0; i < Fields; ++i) {
        result(i) += weights[q] * strain.cwiseProduct(stressOf(values * held[i])).sum();
      }
    }
    return result;
  }

  /// <v, tau_i n> over the face on the fault, n the outward normal: for the velocity `velocityAt`
  /// at a point of the face, in the coordinates of the fault, and with the rule of `points` and
  /// `weights`.
  template <typename VelocityT>
  [[nodiscard]] Amplitudes velocityTimesTractions(const std::vector<std::array<double, 2>>& points,
                                                  const std::vector<double>& weights,
                                                  const VelocityT& velocityAt) const {
    Amplitudes result = Amplitudes::Zero(Fields);
    for (std::size_t q = 0; q < points.size(); ++q) {
      const Eigen::Vector3d velocity = velocityAt(q);
      result += weights[q] * outward * tractionsAt(points[q], dr::FieldPart::Whole).transpose() *
                velocity;
    }
    return result * doubledArea / volumeRatio;
  }

  /// The tractions of the fields at a point of the face in the coordinates of the cell, for the
  /// normal of the fault and along its vectors.
  [[nodiscard]] Eigen::Matrix3Xd tractionsAt(const std::array<double, 2>& point,
                                             dr::FieldPart part) const {
    return dr::tractionsOfFieldsAt<Cfg>({point[0], point[1]}, side, tractions, part);
  }

  /// The place in the reference cell of a point of its face, in the coordinates of the cell.
  [[nodiscard]] std::array<double, Cell::Dim> inCell(const std::array<double, 2>& point) const {
    const auto corner = [](int node) -> Eigen::Vector3d {
      return node == 0 ? Eigen::Vector3d(Eigen::Vector3d::Zero())
                       : Eigen::Vector3d(Eigen::Vector3d::Unit(node - 1));
    };
    const auto& nodes = MeshTools::FACE2NODES[side];
    const Eigen::Vector3d place = corner(nodes[0]) +
                                  point[0] * (corner(nodes[1]) - corner(nodes[0])) +
                                  point[1] * (corner(nodes[2]) - corner(nodes[0]));
    return {place(0), place(1), place(2)};
  }

  static Eigen::RowVectorXd functionsAt(const std::array<double, Cell::Dim>& point) {
    const auto sampled = basis_function::SampledBasisFunctions<double>(
        Cfg::ConvergenceOrder, point[0], point[1], point[2]);
    return Eigen::Map<const Eigen::RowVectorXd>(sampled.data().data(), Functions);
  }

  /// The derivatives of the functions along the axes of space: functions x axes.
  [[nodiscard]] Coefficients gradientsAt(const std::array<double, Cell::Dim>& point) const {
    const auto sampled = basis_function::SampledBasisFunctionDerivatives<double>(
        Cfg::ConvergenceOrder, point[0], point[1], point[2]);
    const Coefficients reference =
        Eigen::Map<const Coefficients>(sampled.data().data(), Functions, Cell::Dim);
    return reference * jacobian.inverse();
  }

  static constexpr std::array<std::size_t, Cell::Dim> TractionQuantities{0, 3, 5};

  std::size_t side;
  dr::FaultSide onSide;
  model::MaterialOf<Cfg> material;
  Fault face;
  Eigen::Matrix3d jacobian;
  double volumeRatio{};
  double doubledArea{};
  /// the sign of the normal of the fault as a normal of the cell
  double outward{};
  /// the vectors of the fault as columns
  Eigen::Matrix3d frame;
  LTSWeakSymmetry::CellMatrices<Cfg> matrices{};
  Eigen::Matrix3d tractions;
  alignas(Alignment) real
      tractionMatrix[weakSymmetryFields::tensor::tractionOfFields<Cfg>::size()]{};
  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator{20261230};
};

/// Runs `check` with a cell for each of its sides, on either side of a fault, and with both signs
/// of the determinant of its map.
template <typename Cfg, typename CheckT>
void forEachCell(const CheckT& check) {
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    for (const auto faultSide : {dr::FaultSide::Plus, dr::FaultSide::Minus}) {
      for (const bool mirrored : {false, true}) {
        CAPTURE(side);
        CAPTURE(static_cast<int>(faultSide));
        CAPTURE(mirrored);
        CellAtFault<Cfg> cell(side, faultSide, mirrored);
        check(cell);
      }
    }
  }
}

/// That `computed` is `expected` up to rounding, which goes with the largest entry of `size`.
template <typename Cfg>
void checkClose(const Eigen::MatrixXd& computed, const Eigen::MatrixXd& expected, double size) {
  constexpr double Digits = 5e3 * std::numeric_limits<Real<Cfg>>::epsilon();
  CHECK((computed - expected).cwiseAbs().maxCoeff() <= Digits * size);
}

#ifdef ACL_DEVICE
/// An array of `size` numbers for each of the cells `cells`, on the host and on the device.
template <typename RealT>
struct CellArrays {
  CellArrays(std::size_t cells, std::size_t sizeOfCell)
      : size(sizeOfCell), host(cells * sizeOfCell, memory::Memkind::Standard),
        device(cells * sizeOfCell, memory::Memkind::DeviceGlobalMemory) {}

  std::size_t size;
  memory::MemkindArray<RealT> host;
  memory::MemkindArray<RealT> device;
};

/// A layer of cells with the stage that works on their fields: one cell at a fault for each of the
/// sides, on either side of the fault, and with both signs of the determinant, and before them one
/// cell away from the faults. What the stage gets of the cells is arbitrary.
template <typename Cfg>
class StageOfLayer {
  public:
  using At = CellAtFault<Cfg>;
  using real = Real<Cfg>;
  using Place = initializer::AllocationPlace;

  StageOfLayer()
      : integrals_(CellCount, tensor::I<Cfg>::size()),
        derivatives_(CellCount,
                     kernels::SolverOf<Cfg>::DerivativesSize +
                         LTSWeakSymmetry::valuesBehindDerivatives<Cfg>()),
        imposed_(CellCount, At::template sizeOf<weakSymmetryFields::tensor::imposed<Cfg>>()) {
    using namespace initializer;
    LTS::addTo(cells_);
    cells_.add<LTS::Dofs>(
        LayerMask(), PagesizeHeap, LTS::allocationModeWP(LTS::AllocationPreset::Dofs));
    cells_.add<LTS::DerivativesDevice>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
    cells_.add<LTS::DRMapping>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
    cells_.add<LTS::DRMappingDevice>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
    LTSWeakSymmetry::addToCells(cells_, true);
    cells_.setLayerCount(LTSColorMap(EnumLayer(std::vector<HaloType>{HaloType::Interior}),
                                     EnumLayer(std::vector<std::size_t>{0}),
                                     EnumLayer(std::vector<ConfigId>{configIdOf<Cfg>()})));
    cells_.fixate();
    cells_.layer(0).setNumberOfCells(CellCount);
    cells_.allocateVariables();
    cells_.touchVariables();

    std::vector<At> atFault;
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      for (const auto faultSide : {dr::FaultSide::Plus, dr::FaultSide::Minus}) {
        for (const bool mirrored : {false, true}) {
          atFault.emplace_back(side, faultSide, mirrored);
        }
      }
    }
    REQUIRE(atFault.size() + 1 == CellCount);
    auto& layer = cells_.layer(0);
    auto* information = layer.template var<LTS::CellInformation>();
    information[0].faceTypes.fill(FaceType::Regular);
    for (std::size_t cell = 1; cell < CellCount; ++cell) {
      const auto& given = atFault[cell - 1];
      information[cell].faceTypes.fill(FaceType::Regular);
      information[cell].faceTypes[given.side] = FaceType::DynamicRupture;
      auto& onHost = layer.template var<LTS::DRMapping>(Cfg())[cell][given.side];
      onHost.side = static_cast<std::int8_t>(given.side);
      onHost.faceRelation = static_cast<std::int8_t>(given.relation());
      onHost.godunov = imposed_.host.data() + cell * imposed_.size;
      auto& onDevice = layer.template var<LTS::DRMappingDevice>(Cfg())[cell][given.side];
      onDevice = onHost;
      onDevice.godunov = imposed_.device.data() + cell * imposed_.size;
    }

    LTSWeakSymmetry::addTo(fields_, cells_);
    LTSWeakSymmetry::layoutCells(fields_, cells_);
    REQUIRE(fields_.layer(0).size() == atFault.size());
    for (std::size_t place = 0; place < atFault.size(); ++place) {
      fields_.layer(0).template var<LTSWeakSymmetry::Matrices>(Cfg())[place] =
          atFault[place].matrices;
    }

    // the batches, on top of what the wave propagation records of all cells
    std::vector<real*> integrals(CellCount);
    for (std::size_t cell = 0; cell < CellCount; ++cell) {
      integrals[cell] = integrals_.device.data() + cell * integrals_.size;
      layer.template var<LTS::DerivativesDevice>(Cfg())[cell] =
          derivatives_.device.data() + cell * derivatives_.size;
    }
    layer
        .getConditionalTable()[recording::ConditionalKey(recording::KernelNames::Time ||
                                                         recording::KernelNames::Volume)]
        .set(recording::inner_keys::Wp::Id::Idofs, integrals);
    dr::recordWeakSymmetry(cells_, fields_);

    initializer::GlobalDataInitializerOnDevice::init<Cfg>(
        onDevice_, allocator_, memory::Memkind::DeviceGlobalMemory);
    stageBase_ = dr::makeWeakSymmetryStage<Cfg>(
        flopCounter_,
        CompoundGlobalData<Cfg>{.onHost = &onHost_, .onDevice = &onDevice_},
        cells_.layer(0),
        fields_.layer(0));
    stage_ = dynamic_cast<solver::DiscretizationStage<Cfg>*>(stageBase_.get());
    REQUIRE(stage_ != nullptr);
  }

  /// What the parts of the stage leave in the cells in two time steps on the host or on the device
  /// (`place`), whose data are the same each time.
  std::vector<Eigen::MatrixXd> run(Place place) {
    const bool onDevice = place == Place::Device;
    generator_.seed(20261231);
    results_.clear();
    auto* amplitudes = fields_.layer(0).template var<LTSWeakSymmetry::Amplitudes>(Cfg());
    for (std::size_t i = 0; i < fields_.layer(0).size(); ++i) {
      setRandom(amplitudes[i], LTSWeakSymmetry::amplitudeCount<Cfg>());
    }
    fields_.synchronizeTo(Place::Device, runtime_.stream());
    runtime_.wait();

    // (a second step, for what the first one has recorded)
    for (const double timestep : {0.3, 0.2}) {
      setDofs();
      if (onDevice) {
        stage_->beforePredictionDevice(runtime_);
      } else {
        forEachCell(
            [&](std::size_t cell, LTS::Ref<Cfg>& data) { stage_->beforePrediction(cell, data); });
      }
      keepDofs(place);

      setRandom(derivatives_);
      setRandom(integrals_);
      if (onDevice) {
        stage_->afterPredictionDevice(timestep, runtime_);
      } else {
        forEachCell([&](std::size_t cell, LTS::Ref<Cfg>& data) {
          stage_->afterPrediction(cell,
                                  data,
                                  timestep,
                                  integrals_.host.data() + cell * integrals_.size,
                                  derivatives_.host.data() + cell * derivatives_.size);
        });
      }
      keepDofs(place);
      keepPrediction(place);

      setDofs();
      if (onDevice) {
        stage_->afterLocalIntegralDevice(timestep, runtime_);
      } else {
        forEachCell([&](std::size_t cell, LTS::Ref<Cfg>& data) {
          stage_->afterLocalIntegral(cell, data, timestep);
        });
      }
      keepDofs(place);

      setDofs();
      if (onDevice) {
        stage_->beforeNeighborIntegralDevice(runtime_);
        runtime_.wait();
      } else {
        forEachCell([&](std::size_t cell, LTS::Ref<Cfg>& data) {
          stage_->beforeNeighborIntegral(cell, data);
        });
      }
      setDofs();
      setRandom(imposed_);
      if (onDevice) {
        stage_->correctDevice(solver::StepParams{}, true, runtime_);
      } else {
        forEachCell(
            [&](std::size_t cell, LTS::Ref<Cfg>& data) { stage_->correctCell(cell, data); });
      }
      keepDofs(place);
      keepAmplitudes(place);
    }
    return results_;
  }

  private:
  static constexpr std::size_t CellCount = 1 + Cell::NumFaces * 2 * 2;

  template <typename PartT>
  void forEachCell(const PartT& part) {
    for (std::size_t cell = 0; cell < CellCount; ++cell) {
      auto data = cells_.layer(0).template cellRef<Cfg>(cell);
      std::invoke(part, cell, data);
    }
  }

  // --- arbitrary numbers, the same on the host and on the device ---------------

  void setRandom(real* data, std::size_t count) {
    std::uniform_real_distribution<double> value(-1, 1);
    std::generate_n(data, count, [&] { return static_cast<real>(value(generator_)); });
  }

  void setRandom(CellArrays<real>& arrays) {
    runtime_.wait();
    setRandom(arrays.host.data(), arrays.host.size());
    arrays.device.copyFrom(arrays.host);
  }

  void setDofs() {
    runtime_.wait();
    auto* dofs = cells_.layer(0).template var<LTS::Dofs>(Cfg());
    for (std::size_t cell = 0; cell < CellCount; ++cell) {
      setRandom(dofs[cell], tensor::Q<Cfg>::size());
    }
    cells_.varSynchronizeTo<LTS::Dofs>(Place::Device, runtime_.stream());
    runtime_.wait();
  }

  // --- the results ------------------------------------------------------------

  void keepDofs(Place place) {
    if (place == Place::Device) {
      cells_.varSynchronizeTo<LTS::Dofs>(Place::Host, runtime_.stream());
      runtime_.wait();
    }
    auto* dofs = cells_.layer(0).template var<LTS::Dofs>(Cfg());
    for (std::size_t cell = 0; cell < CellCount; ++cell) {
      keepCoefficients(dofs[cell]);
    }
  }

  void keepCoefficients(real* data) {
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      results_.push_back(At::coefficients(data, sim));
    }
  }

  /// The time integral, what the derivatives start with, and the amplitudes behind them.
  void keepPrediction(Place place) {
    if (place == Place::Device) {
      integrals_.host.copyFrom(integrals_.device);
      derivatives_.host.copyFrom(derivatives_.device);
    }
    for (std::size_t cell = 0; cell < CellCount; ++cell) {
      auto* derivatives = derivatives_.host.data() + cell * derivatives_.size;
      keepCoefficients(integrals_.host.data() + cell * integrals_.size);
      keepCoefficients(derivatives);
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        results_.push_back(
            At::amplitudes(LTSWeakSymmetry::amplitudesBehind<Cfg>(derivatives), sim));
      }
    }
  }

  void keepAmplitudes(Place place) {
    if (place == Place::Device) {
      fields_.varSynchronizeTo<LTSWeakSymmetry::Amplitudes>(Place::Host, runtime_.stream());
      runtime_.wait();
    }
    auto* amplitudes = fields_.layer(0).template var<LTSWeakSymmetry::Amplitudes>(Cfg());
    for (std::size_t i = 0; i < fields_.layer(0).size(); ++i) {
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        results_.push_back(At::amplitudes(amplitudes[i], sim));
      }
    }
  }

  LTS::Storage cells_;
  LTSWeakSymmetry::Storage fields_;
  CellArrays<real> integrals_;
  CellArrays<real> derivatives_;
  CellArrays<real> imposed_;

  memory::ManagedAllocator allocator_;
  GlobalData<Cfg> onHost_{seissol::Pool<Cfg>::host()};
  GlobalData<Cfg> onDevice_{};
  monitoring::FlopCounter flopCounter_;
  std::unique_ptr<solver::CellStageBase> stageBase_;
  solver::DiscretizationStage<Cfg>* stage_{nullptr};
  parallel::runtime::StreamRuntime runtime_;

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator_{20261231};
  std::vector<Eigen::MatrixXd> results_;
};
#endif

} // namespace weaksymmetry

TEST_CASE("The fields of a weak symmetry belong to the first face on a fault" *
          doctest::test_suite("dr")) {
  CellLocalInformation cell{};
  cell.faceTypes.fill(FaceType::Regular);
  CHECK_FALSE(LTSWeakSymmetry::sideOf(cell).has_value());

  cell.faceTypes[3] = FaceType::DynamicRupture;
  CHECK(LTSWeakSymmetry::sideOf(cell) == std::optional<std::uint8_t>(3));
  cell.faceTypes[1] = FaceType::DynamicRupture;
  CHECK(LTSWeakSymmetry::sideOf(cell) == std::optional<std::uint8_t>(1));
  cell.faceTypes[0] = FaceType::FreeSurface;
  CHECK(LTSWeakSymmetry::sideOf(cell) == std::optional<std::uint8_t>(1));

  // whichever face comes first
  cell.faceTypes[2] = FaceType::FreeSurfaceGravity;
  CHECK_FALSE(LTSWeakSymmetry::sideOf(cell).has_value());
}

TEST_CASE("The cells with a weak symmetry have a storage of their own" *
          doctest::test_suite("dr")) {
  // which of the cells of a layer are at a fault; those of the copy and the ghost layer in two
  // regions
  const std::vector<std::pair<HaloType, std::vector<bool>>> atFault{
      {HaloType::Interior, {false, true, false, true, true}},
      {HaloType::Copy, {true, false, false, false, true, true}},
      {HaloType::Ghost, {false, false, true, false}}};
  const std::vector<std::pair<HaloType, std::vector<std::size_t>>> regions{
      {HaloType::Interior, {}}, {HaloType::Copy, {4, 2}}, {HaloType::Ghost, {1, 3}}};
  const bool available = dispatchConfig(
      defaultConfig(), [](auto cfg) { return LTSWeakSymmetry::Available<decltype(cfg)>; });
  const auto find = [](const auto& list, HaloType halo) {
    return std::find_if(
               list.begin(), list.end(), [&](const auto& entry) { return entry.first == halo; })
        ->second;
  };

  LTS::Storage cells;
  LTS::addTo(cells);
  LTSWeakSymmetry::addToCells(cells, true);
  cells.setLayerCount(
      initializer::LTSColorMap(initializer::EnumLayer(std::vector<HaloType>{
                                   HaloType::Ghost, HaloType::Copy, HaloType::Interior}),
                               initializer::EnumLayer(std::vector<std::size_t>{0}),
                               initializer::EnumLayer(std::vector<ConfigId>{defaultConfig()})));
  cells.fixate();
  for (auto& layer : cells.leaves()) {
    layer.setNumberOfCells(find(atFault, layer.getIdentifier().halo).size());
  }
  cells.allocateVariables();
  cells.touchVariables();
  initializer::MeshLayout layout(cells.getColorMap().size());
  for (auto& layer : cells.leaves()) {
    const auto& faults = find(atFault, layer.getIdentifier().halo);
    auto* information = layer.var<LTS::CellInformation>();
    for (std::size_t i = 0; i < faults.size(); ++i) {
      information[i].faceTypes.fill(FaceType::Regular);
      if (faults[i]) {
        information[i].faceTypes[i % Cell::NumFaces] = FaceType::DynamicRupture;
      }
    }
    for (const auto count : find(regions, layer.getIdentifier().halo)) {
      layout[layer.id()].regions.emplace_back(count, layer.id(), 7, count, 3);
    }
  }

  LTSWeakSymmetry::Storage fields;
  LTSWeakSymmetry::addTo(fields, cells);
  LTSWeakSymmetry::layoutCells(fields, cells);
  const auto exchanged = LTSWeakSymmetry::exchangedCells(layout, cells);
  REQUIRE(exchanged.size() == layout.size());

  for (auto& layer : fields.leaves()) {
    CAPTURE(static_cast<int>(layer.getIdentifier().halo));
    const auto& faults = find(atFault, layer.getIdentifier().halo);
    const auto* slots = cells.layer(layer.id()).var<LTSWeakSymmetry::Slot>();
    const auto* owners = layer.var<LTSWeakSymmetry::Owner>();
    std::size_t count = 0;
    for (std::size_t i = 0; i < faults.size(); ++i) {
      if (faults[i] && available) {
        // in the order of the cells
        REQUIRE(slots[i] == ++count);
        CHECK(owners[slots[i] - 1].cell == i);
        CHECK(owners[slots[i] - 1].side == i % Cell::NumFaces);
      } else {
        CHECK(slots[i] == 0);
      }
    }
    CHECK(layer.size() == count);

    // the messages of the cells, with those cells that have fields
    const auto& given = layout[layer.id()].regions;
    const auto& region = exchanged[layer.id()].regions;
    REQUIRE(region.size() == given.size());
    std::size_t first = 0;
    for (std::size_t r = 0; r < region.size(); ++r) {
      const auto begin = faults.begin() + first;
      const auto expected = std::count(begin, begin + given[r].count, true);
      CHECK(region[r].count == (available ? expected : 0));
      CHECK(region[r].tag == given[r].tag);
      CHECK(region[r].rank == given[r].rank);
      CHECK(region[r].localId == given[r].localId);
      CHECK(region[r].remoteId == given[r].remoteId);
      first += given[r].count;
    }
  }
}

TEST_CASE_TEMPLATE_DEFINE("The prediction of a cell with a weak symmetry" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          WeakSymmetryPrediction) {
  using namespace weaksymmetry;
  forEachCell<Cfg>([](CellAtFault<Cfg>& cell) {
    using At = CellAtFault<Cfg>;
    using real = Real<Cfg>;
    constexpr double Timestep = 0.3;
    constexpr std::size_t StackSize = yateto::computeFamilySize<tensor::dQ<Cfg>>();

    typename At::Dofs before;
    typename At::Dofs dofs;
    typename At::Dofs saved;
    typename At::Dofs integral;
    typename At::template Array<weakSymmetryFields::tensor::amplitude<Cfg>> amplitude;
    typename At::template Array<weakSymmetryFields::tensor::misfit<Cfg>> misfit;
    typename At::template Array<weakSymmetryFields::tensor::forFaces<Cfg>> forFaces;
    cell.fillRandom(before);
    cell.fillRandom(amplitude);
    std::copy_n(before.data, tensor::Q<Cfg>::size(), dofs.data);

    cell.startPrediction(dofs, saved, amplitude);
    // any derivatives do here
    alignas(Alignment) real derivatives[StackSize]{};
    cell.fillRandom(derivatives, StackSize);
    std::copy_n(dofs.data, tensor::Q<Cfg>::size(), derivatives);
    cell.endPrediction(derivatives, integral, dofs, saved, amplitude, misfit, forFaces, Timestep);

    // The integral over the step is to the last digit what a neighbor makes of the derivatives:
    // whether it takes the one or the others depends on the ranks.
    const auto timeBasis = kernels::timeBasis<Cfg>();
    const auto powers = timeBasis.integrate(0, Timestep, Timestep);
    typename At::Dofs ofNeighbor;
    kernels::Time<Cfg> time;
    time.evaluate(powers.data(), derivatives, ofNeighbor);

    // the changes of the predictor in the step
    auto changePowers = timeBasis.point(Timestep, Timestep);
    changePowers[0] = 0;
    typename At::Dofs change;
    time.evaluate(changePowers.data(), derivatives, change);

    // (Clang 18 cannot capture a structured binding where OpenMP is on)
    const auto rule = quadrature::simplexRule<Face::Dim>(Cfg::ConvergenceOrder + 1);
    const auto& points = rule.first;
    const auto& weights = rule.second;
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      CAPTURE(sim);
      const typename At::Coefficients received = At::coefficients(integral, sim);
      CHECK(received.cwiseEqual(At::coefficients(ofNeighbor, sim)).all());

      // the cell gets its degrees of freedom back, and the faces its amplitudes
      const typename At::Coefficients restored = At::coefficients(dofs, sim);
      CHECK(restored.cwiseEqual(At::coefficients(before, sim)).all());
      checkClose<Cfg>(At::amplitudes(forFaces, sim), At::amplitudes(amplitude, sim), 1);

      // the neighbors see the stress less the fields
      const auto held = cell.heldBy(amplitude, sim);
      const auto seen = At::coefficients(derivatives, sim);
      const typename At::Coefficients expected = At::coefficients(before, sim) - held;
      checkClose<Cfg>(seen, expected, 1 + held.cwiseAbs().maxCoeff());

      // -<v, tau_i n> dt + (C^-1 (change of the stress), S_i)
      const typename At::Amplitudes atFace =
          cell.velocityTimesTractions(points, weights, [&](std::size_t q) -> Eigen::Vector3d {
            const Eigen::RowVectorXd quantities =
                At::functionsAt(cell.inCell(points[q])) * received;
            return cell.frame.transpose() *
                   quantities.segment<Cell::Dim>(At::VelocityOffset).transpose();
          });
      const typename At::Amplitudes inCell = cell.strainTimesFields(At::coefficients(change, sim));
      checkClose<Cfg>(At::amplitudes(misfit, sim),
                      inCell - atFace,
                      inCell.cwiseAbs().maxCoeff() + atFace.cwiseAbs().maxCoeff());
    }
  });
}
TEST_CASE_TEMPLATE_APPLY(WeakSymmetryPrediction, weaksymmetry::Configs);

TEST_CASE_TEMPLATE_DEFINE("The local integral of a cell with a weak symmetry" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          WeakSymmetryLocalIntegral) {
  using namespace weaksymmetry;
  forEachCell<Cfg>([](CellAtFault<Cfg>& cell) {
    using At = CellAtFault<Cfg>;
    constexpr double Timestep = 0.3;

    typename At::Dofs before;
    typename At::Dofs dofs;
    typename At::Dofs saved;
    typename At::Dofs change;
    typename At::template Array<weakSymmetryFields::tensor::amplitude<Cfg>> amplitude;
    typename At::template Array<weakSymmetryFields::tensor::misfit<Cfg>> misfit;
    typename At::template Array<weakSymmetryFields::tensor::misfit<Cfg>> total;
    cell.fillRandom(before);
    cell.fillRandom(saved);
    cell.fillRandom(amplitude);
    cell.fillRandom(misfit);
    std::copy_n(before.data, before.Size, dofs.data);
    std::copy_n(saved.data, saved.Size, change.data);
    std::copy_n(misfit.data, misfit.Size, total.data);

    weakSymmetry::kernel::endVolume<Cfg> krnl;
    krnl.bindGlobals(seissol::Pool<Cfg>::host());
    krnl.timeStep = Timestep;
    krnl.Q = dofs;
    krnl.saved = change;
    krnl.amplitude = amplitude;
    krnl.misfit = total;
    krnl.strainForFields = cell.matrices.strainForFields;
    krnl.velocityOfForce = cell.matrices.velocityOfForce;
    krnl.execute(cell.side);

    const auto [points, weights] = quadrature::simplexRule<Cell::Dim>(Cfg::ConvergenceOrder + 1);
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      CAPTURE(sim);
      // (C^-1 (change of the stress), S_i)
      const auto unknowns = At::coefficients(before, sim);
      const typename At::Amplitudes expected =
          At::amplitudes(misfit, sim) +
          cell.strainTimesFields(At::coefficients(saved, sim) - unknowns);
      checkClose<Cfg>(At::amplitudes(total, sim), expected, 1 + expected.cwiseAbs().maxCoeff());

      // The fields take from the momentum what they do against a motion v of the cell:
      // rho (v, change of v) = -(grad v, sum a_i S_i) dt, the traction at the fault being up to
      // the friction.
      const auto held = cell.heldBy(amplitude, sim);
      const typename At::Coefficients gain = At::coefficients(dofs, sim) - unknowns;
      Eigen::MatrixXd power = Eigen::MatrixXd::Zero(At::Functions, Cell::Dim);
      Eigen::MatrixXd gained = Eigen::MatrixXd::Zero(At::Functions, Cell::Dim);
      for (std::size_t q = 0; q < points.size(); ++q) {
        const auto values = At::functionsAt(points[q]);
        power -= weights[q] * Timestep * cell.gradientsAt(points[q]) * At::stressOf(values * held);
        gained += weights[q] * cell.material.rho * values.transpose() * values *
                  gain.middleCols(At::VelocityOffset, Cell::Dim);
      }
      checkClose<Cfg>(gained, power, 1 + power.cwiseAbs().maxCoeff());
      // and nothing else
      checkClose<Cfg>(gain.leftCols(At::VelocityOffset),
                      Eigen::MatrixXd::Zero(At::Functions, At::VelocityOffset),
                      0);
    }
  });
}
TEST_CASE_TEMPLATE_APPLY(WeakSymmetryLocalIntegral, weaksymmetry::Configs);

TEST_CASE_TEMPLATE_DEFINE("The correction of a cell with a weak symmetry" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          WeakSymmetryCorrection) {
  using namespace weaksymmetry;
  forEachCell<Cfg>([](CellAtFault<Cfg>& cell) {
    using At = CellAtFault<Cfg>;

    typename At::Dofs dofs;
    typename At::Dofs saved;
    typename At::template Array<weakSymmetryFields::tensor::amplitude<Cfg>> amplitude;
    typename At::template Array<weakSymmetryFields::tensor::amplitude<Cfg>> corrected;
    typename At::template Array<weakSymmetryFields::tensor::misfit<Cfg>> misfit;
    typename At::template Array<weakSymmetryFields::tensor::misfit<Cfg>> total;
    typename At::template Array<weakSymmetryFields::tensor::imposed<Cfg>> imposed;
    cell.fillRandom(dofs);
    cell.fillRandom(saved);
    cell.fillRandom(amplitude);
    cell.fillRandom(misfit);
    cell.fillRandom(imposed);
    std::copy_n(amplitude.data, amplitude.Size, corrected.data);
    std::copy_n(misfit.data, misfit.Size, total.data);
    typename At::Dofs unchanged;
    std::copy_n(saved.data, tensor::Q<Cfg>::size(), unchanged.data);

    weakSymmetry::kernel::endCorrection<Cfg> krnl;
    krnl.bindGlobals(seissol::Pool<Cfg>::host());
    krnl.Q = dofs;
    krnl.saved = saved;
    krnl.amplitude = corrected;
    krnl.misfit = total;
    krnl.imposed = imposed;
    krnl.strainForFields = cell.matrices.strainForFields;
    krnl.imposedForFields = cell.matrices.imposedForFields;
    krnl.solve = cell.matrices.solve;
    krnl.execute(cell.side, cell.relation());

    // the points of the fault, whose coordinates the minus side swaps
    const auto rule = init::quadpointsF64<Cfg>::view::create(
        const_cast<double*>(init::quadpointsF64<Cfg>::Values));
    const auto ruleWeights = init::quadweightsF64<Cfg>::view::create(
        const_cast<double*>(init::quadweightsF64<Cfg>::Values));
    std::vector<std::array<double, 2>> points(rule.shape(0));
    std::vector<double> weights(points.size());
    for (std::size_t q = 0; q < points.size(); ++q) {
      points[q] = {rule(q, 0), rule(q, 1)};
      if (cell.onSide == dr::FaultSide::Minus) {
        std::swap(points[q][0], points[q][1]);
      }
      weights[q] = ruleWeights(q);
    }

    // the solution with the energies of the fields beyond the degrees of freedom
    const auto solve = weakSymmetryFields::init::solve<Cfg>::view::create(cell.matrices.solve);
    Eigen::MatrixXd inverse(At::Fields, At::Fields);
    for (std::size_t i = 0; i < At::Fields; ++i) {
      for (std::size_t j = 0; j < At::Fields; ++j) {
        inverse(i, j) = solve(i, j);
      }
    }

    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      CAPTURE(sim);
      auto imposedView = weakSymmetryFields::init::imposed<Cfg>::view::create(imposed);
      auto states = multisim::simtensor<Cfg>(imposedView, sim);

      // <v*, tau_i n> dt + (C^-1 (change of the stress), S_i)
      const typename At::Amplitudes atFace =
          cell.velocityTimesTractions(points, weights, [&](std::size_t q) {
            return Eigen::Vector3d(states(q, At::VelocityOffset),
                                   states(q, At::VelocityOffset + 1),
                                   states(q, At::VelocityOffset + 2));
          });
      const typename At::Coefficients change =
          At::coefficients(unchanged, sim) - At::coefficients(dofs, sim);
      const typename At::Amplitudes expected =
          At::amplitudes(misfit, sim) + cell.strainTimesFields(change) + atFace;
      checkClose<Cfg>(At::amplitudes(total, sim), expected, expected.cwiseAbs().maxCoeff());
      const typename At::Amplitudes moved =
          At::amplitudes(amplitude, sim) + inverse * At::amplitudes(total, sim);
      checkClose<Cfg>(At::amplitudes(corrected, sim), moved, moved.cwiseAbs().maxCoeff());
    }
  });
}
TEST_CASE_TEMPLATE_APPLY(WeakSymmetryCorrection, weaksymmetry::Configs);

TEST_CASE_TEMPLATE_DEFINE("The energy of the fields of a weak symmetry" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          WeakSymmetryEnergy) {
  using namespace weaksymmetry;
  forEachCell<Cfg>([](CellAtFault<Cfg>& cell) {
    using At = CellAtFault<Cfg>;
    using Table = weakSymmetryFields::init::above<Cfg>;
    // the parts of the fields that the degrees of freedom do not hold, in orthonormal functions on
    // the reference cell
    Eigen::MatrixXd energy = Eigen::MatrixXd::Zero(At::Fields, At::Fields);
    const auto add = [&](const auto& view) {
      const double scale = std::pow(cell.volumeRatio, 2.0 / 3.0);
      std::vector<std::vector<std::array<Eigen::Matrix3d, 2>>> parts(
          view.shape(0),
          std::vector<std::array<Eigen::Matrix3d, 2>>(
              At::Fields, {Eigen::Matrix3d::Zero(), Eigen::Matrix3d::Zero()}));
      view.forall([&](const auto* entry, const double& value) {
        auto& [symmetric, antisymmetric] = parts[entry[0]][entry[2]];
        if (entry[1] < Components.size()) {
          const auto [i, j] = Components[entry[1]];
          symmetric(i, j) = value;
          symmetric(j, i) = value;
        } else {
          const Eigen::Index axis = entry[1] - Components.size();
          antisymmetric((axis + 1) % 3, (axis + 2) % 3) = value;
          antisymmetric((axis + 2) % 3, (axis + 1) % 3) = -value;
        }
      });
      for (auto& ofFunction : parts) {
        for (auto& ofField : ofFunction) {
          for (auto& part : ofField) {
            part = cell.jacobian * part * cell.jacobian.transpose() / scale;
          }
        }
        for (std::size_t i = 0; i < At::Fields; ++i) {
          const Eigen::Matrix3d strain = cell.strainOf(ofFunction[i][0]);
          for (std::size_t j = 0; j < At::Fields; ++j) {
            energy(i, j) += strain.cwiseProduct(ofFunction[j][0]).sum() +
                            ofFunction[i][1].cwiseProduct(ofFunction[j][1]).sum() /
                                (2 * cell.material.getMuBar());
          }
        }
      }
    };
    switch (cell.side) {
    case 0:
      add(Table::template view<0>::create(Table::Values[0]));
      break;
    case 1:
      add(Table::template view<1>::create(Table::Values[1]));
      break;
    case 2:
      add(Table::template view<2>::create(Table::Values[2]));
      break;
    default:
      add(Table::template view<3>::create(Table::Values[3]));
      break;
    }

    const auto solve = weakSymmetryFields::init::solve<Cfg>::view::create(cell.matrices.solve);
    Eigen::MatrixXd inverse(At::Fields, At::Fields);
    for (std::size_t i = 0; i < At::Fields; ++i) {
      for (std::size_t j = 0; j < At::Fields; ++j) {
        inverse(i, j) = solve(i, j);
      }
    }
    checkClose<Cfg>(inverse * energy,
                    Eigen::MatrixXd::Identity(At::Fields, At::Fields),
                    inverse.cwiseAbs().maxCoeff() * energy.cwiseAbs().maxCoeff());
  });
}
TEST_CASE_TEMPLATE_APPLY(WeakSymmetryEnergy, weaksymmetry::Configs);

TEST_CASE_TEMPLATE_DEFINE("The tractions of the fields of a weak symmetry" *
                              doctest::test_suite("kernel"),
                          Cfg,
                          WeakSymmetryTractions) {
  using namespace weaksymmetry;
  forEachCell<Cfg>([](CellAtFault<Cfg>& cell) {
    using At = CellAtFault<Cfg>;
    typename At::template Array<weakSymmetryFields::tensor::amplitude<Cfg>> amplitude;
    cell.fillRandom(amplitude);

    // what the friction gets of the states of the cell, at all points of the rule in time, and
    // what the outputs get
    using States = At::template Array<weakSymmetryFields::tensor::ofFault<Cfg>>;
    std::array<States, Cfg::ConvergenceOrder> states;
    States before;
    cell.fillRandom(before);
    weakSymmetry::kernel::addTraction<Cfg> krnl;
    krnl.bindGlobals(seissol::Pool<Cfg>::host());
    for (std::size_t step = 0; step < states.size(); ++step) {
      std::copy_n(before.data, before.Size, states[step].data);
      krnl.ofFault(step) = states[step];
    }
    krnl.amplitude = amplitude;
    krnl.tractionOfFields = cell.tractionMatrix;
    krnl.execute(cell.side, cell.relation());

    typename At::template Array<weakSymmetryFields::tensor::atPoints<Cfg>> output;
    weakSymmetry::kernel::addTractionAbove<Cfg> outputKrnl;
    outputKrnl.bindGlobals(seissol::Pool<Cfg>::host());
    outputKrnl.atPoints = output;
    outputKrnl.amplitude = amplitude;
    outputKrnl.tractionOfFields = cell.tractionMatrix;
    outputKrnl.execute(cell.side, cell.relation());

    const auto rule = init::quadpointsF64<Cfg>::view::create(
        const_cast<double*>(init::quadpointsF64<Cfg>::Values));
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      CAPTURE(sim);
      const auto amplitudes = At::amplitudes(amplitude, sim);
      const auto held = cell.heldBy(amplitude, sim);
      auto outputView = weakSymmetryFields::init::atPoints<Cfg>::view::create(output);
      auto outputs = multisim::simtensor<Cfg>(outputView, sim);
      auto beforeView = weakSymmetryFields::init::atPoints<Cfg>::view::create(before);
      auto startedFrom = multisim::simtensor<Cfg>(beforeView, sim);
      for (std::size_t q = 0; q < rule.shape(0); ++q) {
        CAPTURE(q);
        std::array<double, 2> point{rule(q, 0), rule(q, 1)};
        if (cell.onSide == dr::FaultSide::Minus) {
          std::swap(point[0], point[1]);
        }
        const Eigen::Vector3d whole = cell.tractionsAt(point, dr::FieldPart::Whole) * amplitudes;
        const Eigen::Vector3d beside =
            cell.tractionsAt(point, dr::FieldPart::BesideDofs) * amplitudes;
        const double size = 1 + whole.norm() + beside.norm();

        // the rest is what the stresses of the cell give there
        const Eigen::Vector3d inDofs = cell.frame.transpose() *
                                       At::stressOf(At::functionsAt(cell.inCell(point)) * held) *
                                       cell.frame.col(0);
        checkClose<Cfg>(inDofs, whole - beside, size);

        for (auto& state : states) {
          auto stateView = weakSymmetryFields::init::atPoints<Cfg>::view::create(state);
          auto after = multisim::simtensor<Cfg>(stateView, sim);
          Eigen::RowVectorXd added(At::Quantities);
          for (std::size_t p = 0; p < At::Quantities; ++p) {
            added(p) = static_cast<double>(after(q, p)) - startedFrom(q, p);
          }
          Eigen::RowVectorXd expected = Eigen::RowVectorXd::Zero(At::Quantities);
          for (std::size_t i = 0; i < Cell::Dim; ++i) {
            expected(At::TractionQuantities[i]) = whole(i);
          }
          checkClose<Cfg>(added, expected, size);
        }
        for (std::size_t i = 0; i < Cell::Dim; ++i) {
          checkClose<Cfg>(Eigen::MatrixXd::Constant(1, 1, outputs(q, At::TractionQuantities[i])),
                          Eigen::MatrixXd::Constant(1, 1, beside(i)),
                          size);
        }
      }
    }
  });
}
TEST_CASE_TEMPLATE_APPLY(WeakSymmetryTractions, weaksymmetry::Configs);

#ifdef ACL_DEVICE
// A kernel on the device may lose what the host computes, and a plane wave would not notice: it
// leaves the fields alone.
TEST_CASE("On GPUs the fields of a weak symmetry change as on the host" *
          doctest::test_suite("kernel")) {
  using initializer::AllocationPlace;
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();

  forEachConfig([](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (LTSWeakSymmetry::Available<Cfg>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      weaksymmetry::StageOfLayer<Cfg> stage;
      const auto onHost = stage.run(AllocationPlace::Host);
      const auto onDevice = stage.run(AllocationPlace::Device);
      REQUIRE(onDevice.size() == onHost.size());
      for (std::size_t i = 0; i < onHost.size(); ++i) {
        CAPTURE(i);
        weaksymmetry::checkClose<Cfg>(onDevice[i], onHost[i], 1 + onHost[i].cwiseAbs().maxCoeff());
      }
    }
  });

  // as in main(); otherwise, the device is torn down only by static destructors at exit
  device.api().finalize();
}
#endif

} // namespace seissol::unit_test

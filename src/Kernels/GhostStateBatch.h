// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_KERNELS_GHOSTSTATEBATCH_H_
#define SEISSOL_SRC_KERNELS_GHOSTSTATEBATCH_H_

#include "Common/Real.h"
#include "Equations/Datastructures.h"
#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Program.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Model/ScriptParameters.h"
#include "Physics/GhostState.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"
#include "Solver/MultipleSimulations.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <type_traits>
#include <utils/logger.h>
#include <vector>

namespace seissol::kernels {

/// The ghost state of a boundary whose script is integrated over a time step at once
/// (physics::GhostStateIntegral), for all faces of a batch in one kernel -- e.g. the faces of all
/// sides of the cells of a layer, as the recorder lays them out for a device. The kernel reads the
/// nodes of the faces, the parameters of the materials of their cells and, where the script reads
/// it, the state inside at the time points of the step, all where they are; it writes the integral
/// of each component the program gives into the tensor of the face, shaped like INodal (or, with
/// `Aligned`, like INodalAligned, in the face-aligned basis). What the program does not give, it
/// leaves as it is, or writes zero into (Data::zeroOthers).
///
/// The points of the kernel are the nodes of the faces, face by face. A simulation of a fused run
/// is one call, which moves the bases of the state inside and of the ghost state to its slice.
template <typename Cfg, bool Aligned>
class GhostStateBatch {
  public:
  using real = Real<Cfg>;
  using TargetTensor = std::conditional_t<Aligned, tensor::INodalAligned<Cfg>, tensor::INodal<Cfg>>;
  using TargetInit = std::conditional_t<Aligned, init::INodalAligned<Cfg>, init::INodal<Cfg>>;

  static constexpr std::size_t NodeCount = TargetTensor::Shape[multisim::BasisDim<Cfg>];
  static constexpr std::size_t Columns = TargetTensor::Shape[multisim::BasisDim<Cfg> + 1];
  static constexpr std::size_t TargetSize = TargetTensor::size();
  static constexpr std::size_t ParameterCount = model::ScriptParameterCount<model::MaterialOf<Cfg>>;

  /// Where the kernel reads and writes, in the memory it runs in.
  struct Data {
    std::size_t faces{0};
    /// coordinate d of node p of face e at nodes[(e * NodeCount + p) * 3 + d]
    const real* nodes{nullptr};
    /// the parameters of the material of the cell of face e at parameters[cells[e] *
    /// ParameterCount], in the order of model::scriptParameterNames
    const real* parameters{nullptr};
    const std::uint32_t* cells{nullptr};
    /// the state inside of face e at time point t, a tensor like the target, at
    /// inner + e * innerStride + t * TargetSize; read only where the script reads the state inside
    const real* inner{nullptr};
    std::size_t innerStride{0};
    /// the times of the points of the quadrature of the step (physics::GhostStateIntegral::
    /// timePoints()), one per point, in binary64 where the kernel runs: on a device, they are
    /// written there before the kernel of a step runs (kernels::timepoints::timePoints); the
    /// program rounds them to its compute type
    const double* times{nullptr};
    /// the ghost state of face e, a tensor like the target, at ghost + e * ghostStride
    real* ghost{nullptr};
    std::size_t ghostStride{TargetSize};
    /// whether the kernel writes zero into the components the program does not give, so that the
    /// ghost state needs no fill before: for a boundary whose ghost state is zero there
    bool zeroOthers{false};
    /// face e across the partition, on the host (the global id of its cell, times the faces of a
    /// cell, plus its side), which the evaluation record names node p of it by (e.g.
    /// identities[e] * NodeCount + p); none where empty
    std::vector<std::uint64_t> identities;
  };

  /// The kernel of `integral` for the faces of `data`, on the backend `options` asks for; it falls
  /// back as expr::makeKernel does, which kind() tells.
  GhostStateBatch(const physics::GhostStateIntegral& integral,
                  const Data& data,
                  const expr::BackendOptions& options)
      : integral_(&integral), data_(data), preferred_(options.preferred),
        table_(std::make_unique<reader::scripting::DataTable>(data.faces * NodeCount)),
        program_(integral.program()) {
    using reader::scripting::Direction;
    using Input = physics::GhostStateIntegral::Input;
    for (std::size_t j = 0; j < program_.outputs().size(); ++j) {
      components_.push_back(integral.outputComponent(j));
    }
    if (data.zeroOthers) {
      // the components the program does not give, as outputs of their own that are zero
      for (std::size_t component = 0; component < Columns; ++component) {
        if (std::find(components_.begin(), components_.end(), component) == components_.end()) {
          program_.addOutput("$zero" + std::to_string(component),
                             reader::scripting::DataTypeTraits<real>::Type,
                             program_.arena().konst(0.0));
          components_.push_back(component);
        }
      }
    }
    const auto& program = program_;
    const std::size_t innerCount = integral.innerCount();
    if (innerCount > 0 && data.innerStride < integral.timePointCount() * TargetSize) {
      logError() << "The state inside of a face at the time points of a step needs"
                 << integral.timePointCount() * TargetSize << "reals per face, it has"
                 << data.innerStride << ".";
    }
    const std::size_t nodeStride = nodeStrideOf();

    shifts_.assign(Cfg::NumSimulations * (program.inputs().size() + program.outputs().size()), 0);
    const auto shiftsOf = [&](std::size_t column, std::size_t component) {
      for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
        shifts_[s * columnCount() + column] =
            static_cast<std::ptrdiff_t>(offsetOf(0, component, s)) -
            static_cast<std::ptrdiff_t>(offsetOf(0, component, 0));
      }
    };

    auto& table = *table_;
    if (data.identities.size() == data.faces) {
      table.setIdentity([identities = data.identities](std::size_t point) {
        return identities[point / NodeCount] * NodeCount + point % NodeCount;
      });
    }
    for (std::size_t i = 0; i < program.inputs().size(); ++i) {
      const auto& name = program.inputs()[i].name;
      const auto index = integral.inputIndex(i);
      switch (integral.input(i)) {
      case Input::X:
        table.bindCellPointViewConst<real>(name, data.nodes, NodeCount, NodeCount * 3, 3, 0);
        break;
      case Input::Y:
        table.bindCellPointViewConst<real>(name, data.nodes, NodeCount, NodeCount * 3, 3, 1);
        break;
      case Input::Z:
        table.bindCellPointViewConst<real>(name, data.nodes, NodeCount, NodeCount * 3, 3, 2);
        break;
      case Input::Time:
        // the same at all points, and read where the kernel runs, when it runs
        table.bindViewConst<double>(name, Direction::In, data.times + index, 0);
        break;
      case Input::Weight:
      case Input::Simulation:
        // the same at all points, and passed by value per call
        table.bindConstant<double>(name, 0.0);
        break;
      case Input::Parameter:
        table.bindCellView<real>(
            name, data.parameters, NodeCount, ParameterCount, index, data.cells);
        break;
      case Input::Inner: {
        const std::size_t point = index / innerCount;
        const std::size_t component = index % innerCount;
        checkColumn(component);
        table.bindCellPointViewConst<real>(name,
                                           data.inner,
                                           NodeCount,
                                           data.innerStride,
                                           nodeStride,
                                           point * TargetSize + offsetOf(0, component, 0));
        shiftsOf(i, component);
        break;
      }
      }
    }
    for (std::size_t j = 0; j < program.outputs().size(); ++j) {
      const auto component = components_[j];
      checkColumn(component);
      table.bindCellPointView<real>(program.outputs()[j].name,
                                    Direction::Out,
                                    data.ghost,
                                    NodeCount,
                                    data.ghostStride,
                                    nodeStride,
                                    offsetOf(0, component, 0));
      shiftsOf(program.inputs().size() + j, component);
    }

    inputs_.resize(program.inputs().size());
    outputs_.resize(program.outputs().size());
    if ((program.outputs().empty() && program.checks().empty()) || data.faces == 0) {
      // nothing to compute: the script gives none of the components
      return;
    }
    binding_ = std::make_unique<expr::Binding>(expr::Binding::bind(program, table));
    kernel_ = expr::makeKernel(program, *binding_, reader::datafield::sharedGridStore(), options);
    kernel_->precompute(table);
  }

  /// The integral over a step of the width `width`, at the times Data::times holds, for the
  /// simulation `simulation` of the run, whose script reads `scriptSimulation` as `sim`, on
  /// `stream`.
  void evaluate(double width, std::size_t simulation, double scriptSimulation, void* stream) {
    using Input = physics::GhostStateIntegral::Input;
    if (kernel_ == nullptr) {
      return;
    }
    weights_.resize(integral_->timePointCount());
    integral_->weights(width, weights_.data());
    simulation_ = scriptSimulation;
    const auto& program = program_;
    const auto* shifts = shifts_.data() + simulation * columnCount();
    for (std::size_t i = 0; i < program.inputs().size(); ++i) {
      switch (integral_->input(i)) {
      case Input::Weight:
        inputs_[i] = weights_.data() + integral_->inputIndex(i);
        break;
      case Input::Simulation:
        inputs_[i] = &simulation_;
        break;
      case Input::Inner:
        inputs_[i] = data_.inner + shifts[i];
        break;
      default:
        // where it is bound
        inputs_[i] = nullptr;
        break;
      }
    }
    for (std::size_t j = 0; j < program.outputs().size(); ++j) {
      outputs_[j] = data_.ghost + shifts[program.inputs().size() + j];
    }
    expr::KernelArgs args;
    args.inputs = inputs_.data();
    args.inputCount = inputs_.size();
    args.outputs = outputs_.data();
    args.outputCount = outputs_.size();
    args.first = 0;
    args.count = data_.faces * NodeCount;
    args.stream = stream;
    // to the slice of another simulation, of the same faces
    args.fixedPoints = true;
    kernel_->run(args);
  }

  /// The backend of the kernel; the one asked for if there is nothing to compute.
  [[nodiscard]] expr::BackendKind kind() const {
    return kernel_ == nullptr ? preferred_ : kernel_->kind();
  }

  private:
  [[nodiscard]] std::size_t columnCount() const {
    return program_.inputs().size() + program_.outputs().size();
  }

  /// The element of node `node`, component `component` and simulation `simulation` in a tensor
  /// like the target.
  static std::size_t offsetOf(std::size_t node, std::size_t component, std::size_t simulation) {
    static std::array<real, TargetSize> probe{};
    auto view = TargetInit::view::create(probe.data());
    auto slice = multisim::simtensor<Cfg>(view, simulation);
    return static_cast<std::size_t>(&slice(node, component) - probe.data());
  }

  /// The elements from one node of a component to the next: the same for every node, component
  /// and simulation, as a kernel per point of a face reads the tensor.
  static std::size_t nodeStrideOf() {
    const std::size_t stride = NodeCount > 1 ? offsetOf(1, 0, 0) - offsetOf(0, 0, 0) : 1;
    for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
      for (std::size_t k = 0; k < Columns; ++k) {
        for (std::size_t p = 0; p < NodeCount; ++p) {
          if (offsetOf(p, k, s) != offsetOf(0, k, s) + p * stride) {
            logError() << "The nodes of a face are no column with a fixed stride in its tensor.";
          }
        }
      }
    }
    return stride;
  }

  static void checkColumn(std::size_t component) {
    if (component >= Columns) {
      logError() << "The ghost state of a face has" << Columns << "components; a script gives"
                 << "component" << component << ".";
    }
  }

  const physics::GhostStateIntegral* integral_;
  Data data_;
  expr::BackendKind preferred_;
  std::unique_ptr<reader::scripting::DataTable> table_;
  /// the program of the integral, with the outputs of zero (Data::zeroOthers), and per output the
  /// component of the target it gives
  expr::Program program_;
  std::vector<std::size_t> components_;
  std::unique_ptr<expr::Binding> binding_;
  std::unique_ptr<expr::Kernel> kernel_;
  /// per simulation and column (the inputs, then the outputs), how far its base moves, in reals
  std::vector<std::ptrdiff_t> shifts_;
  std::vector<const void*> inputs_;
  std::vector<void*> outputs_;
  /// the weights of the quadrature of the step of the call, read when it is packed
  std::vector<double> weights_;
  double simulation_{0};
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_KERNELS_GHOSTSTATEBATCH_H_

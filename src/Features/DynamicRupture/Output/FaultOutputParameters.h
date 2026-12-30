// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTOUTPUTPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTOUTPUTPARAMETERS_H_

#include "Core/IO/WriterParameters.h"
#include "WavePropagation/Output/ReceiverParameters.h"

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace seissol::initializer::parameters {

/// The outputs of a fault: none, its on-fault receivers (pickpoints), its whole surface
/// (elementwise), or both. As a setting (outputpointtype), only its values count; the fault output
/// tells its two outputs apart by AtPickpoint and Elementwise.
enum class OutputType : int {
  None = 0,
  AtPickpoint = 3,
  Elementwise = 4,
  AtPickpointAndElementwise = 5
};

/// How a level of refinement divides a triangle of the elementwise output: into three that share
/// its barycenter, into four through the midpoints of its sides, or not at all (see
/// dr::output::refiner::FaultRefiner).
enum class FaultRefinement { Triple = 1, Quad = 2, None = 3 };

/// How many variables the fault output has to choose from, each with a bit of the output mask (see
/// dr::output::VariableID).
constexpr std::size_t FaultOutputVariableCount = 13;

/// The settings of the output of the whole fault (elementwise), with the times in seconds.
/// `refinement` counts the levels of `refinementStrategy`. With a negative `vtkorder`, the output
/// is Xdmf with one value per triangle, otherwise VTKHDF of that order.
struct ElementwiseFaultParameters {
  double printTimeIntervalSec{1.0};
  std::array<bool, FaultOutputVariableCount> outputMask{true, true, true, true, true, true};
  FaultRefinement refinementStrategy{FaultRefinement::None};
  int refinement{2};
  int vtkorder{-1};
  // none if the parameters choose none (see TimeSeriesMode)
  std::optional<TimeSeriesMode> timeSeries;
  // times to write at besides the multiples of the interval
  std::vector<double> extraTimes;
};

/// The settings of an output of receivers on the fault (pickpoints): the file with their positions,
/// the variables, and how often they are sampled (see `samplingInterval`) and written (every
/// `writeInterval` seconds).
struct PickpointParameters {
  int printTimeInterval{1};
  double writeInterval{VeryLongTime};
  std::array<bool, FaultOutputVariableCount> outputMask{true, true, true, true, true, true};
  std::optional<std::string> pickpointFileName;
  bool collectiveio{false};
  ReceiverOutputFormat format{ReceiverOutputFormat::Csv};
  //! @brief As ReceiverOutputParameters::samplechunk, for the on-fault receivers.
  std::size_t samplechunk{0};
  /**
   * @brief The time between two samples of the on-fault receivers (`pickdt`); zero samples every
   * `printTimeInterval` time steps of the finest time cluster with fault faces instead.
   */
  double samplingInterval{0};
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTOUTPUTPARAMETERS_H_

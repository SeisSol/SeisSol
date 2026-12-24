// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "OutputParameters.h"

#include "Common/ConfigLayout.h"
#include "Common/ConfigRegistry.h"
#include "Initializer/InputAux.h"
#include "Initializer/Parameters/ParameterReader.h"
#include "Model/PlasticityQuantities.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <unordered_set>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer::parameters {

namespace {
/**
 * A mask over the quantities of the material of every configuration in `configs`, by its id: the
 * first entries of `mask`, as many as the material has quantities; those `mask` does not give are
 * off.
 */
std::vector<std::vector<bool>> quantityMasks(const std::string& mask,
                                             const std::vector<ConfigId>& configs) {
  std::vector<std::vector<bool>> masks(builtConfigCount());
  for (const auto config : configs) {
    masks[config] = convertStringToVector<bool>(mask, configLayout(config).numQuantities, false);
  }
  return masks;
}

ProjectionMethod readProjectionMethod(ParameterReader* reader,
                                      const std::string& field,
                                      const std::string& defaultValue) {
  return reader->readWithDefaultStringEnum<ProjectionMethod>(
      field,
      defaultValue,
      {
          {"pointwise", ProjectionMethod::Pointwise},
          {"l2", ProjectionMethod::L2},
      });
}

// the mode that `field` chooses, or else `fallback`
std::optional<TimeSeriesMode> readTimeSeriesMode(ParameterReader* reader,
                                                 const std::string& field,
                                                 std::optional<TimeSeriesMode> fallback) {
  if (!reader->hasField(field)) {
    return fallback;
  }
  return reader->readWithDefaultStringEnum<TimeSeriesMode>(
      field,
      "snapshot",
      {
          {"snapshot", TimeSeriesMode::Snapshot},
          {"incremental", TimeSeriesMode::Incremental},
          {"monolith", TimeSeriesMode::Monolith},
      });
}

/**
 * The times that `field` lists, separated by spaces or semicolons; none without the field.
 */
std::vector<double> readTimes(ParameterReader* reader, const std::string& field) {
  auto list = reader->readWithDefault<std::string>(field, "");
  std::ranges::replace(list, ';', ' ');
  std::istringstream words(list);

  std::vector<double> times;
  for (std::string word; words >> word;) {
    std::istringstream stream(word);
    double time = -1;
    stream >> time;
    if (stream.fail() || !stream.eof() || time < 0) {
      logError() << "The field" << field << "lists times (in s) from 0 on, but holds" << word;
    }
    times.push_back(time);
  }
  return times;
}
} // namespace

void warnIntervalAndDisable(bool& enabled,
                            double interval,
                            const std::string& valName,
                            const std::string& intName) {
  if (enabled && interval <= 0) {
    const auto intPhrase = valName + " = 0";
    logInfo() << "In your parameter file, you have specified a non-positive interval for" << intName
              << ". This mechanism is deprecated and may be removed in a future version of "
                 "SeisSol. Consider disabling the whole module by setting"
              << valName << "to 0 instead by adding" << intPhrase
              << "to the \"output\" section of your parameter file instead.";
    // still, replicate the old behavior.
    enabled = false;
  }
}

CheckpointParameters readCheckpointParameters(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("output");

  // a run writes checkpoints if it says how often, unless it switches them off
  auto enabled = reader->readWithDefault("checkpoint", reader->hasField("checkpointinterval"));
  double interval = 0.0;
  if (enabled) {
    interval = reader->readWithDefault("checkpointinterval", 0.0);
    warnIntervalAndDisable(enabled, interval, "checkpoint", "checkpointinterval");
  } else {
    reader->markUnused({"checkpointinterval"});
  }

  reader->warnDeprecated({"checkpointbackend", "checkpointfile"});

  return CheckpointParameters{.enabled = enabled, .interval = interval};
}

ElementwiseFaultParameters
    readElementwiseParameters(ParameterReader* baseReader,
                              std::optional<TimeSeriesMode> defaultTimeSeries) {
  auto* reader = baseReader->readSubNode("elementwise");

  const auto printTimeIntervalSec = reader->readWithDefault("printtimeinterval_sec", 1.0);
  const auto outputMaskString =
      reader->readWithDefault<std::string>("outputmask", "1 1 1 1 1 1 0 0 0 0 0 0");
  const std::array<bool, 12> outputMask = convertStringToArray<bool, 12>(outputMaskString, false);
  const auto refinementStrategy = reader->readWithDefaultEnum<FaultRefinement>(
      "refinement_strategy",
      FaultRefinement::None,
      {FaultRefinement::Triple, FaultRefinement::Quad, FaultRefinement::None});
  const int refinement = reader->readWithDefault("refinement", 2);
  reader->warnDeprecated({"printintervalcriterion"});

  const auto vtkorder = reader->readWithDefault("vtkorder", -1);

  const auto timeSeries = readTimeSeriesMode(reader, "timeseries", defaultTimeSeries);

  const auto extraTimes = readTimes(reader, "extratimes");

  return ElementwiseFaultParameters{.printTimeIntervalSec = printTimeIntervalSec,
                                    .outputMask = outputMask,
                                    .refinementStrategy = refinementStrategy,
                                    .refinement = refinement,
                                    .vtkorder = vtkorder,
                                    .timeSeries = timeSeries,
                                    .extraTimes = extraTimes};
}

EnergyOutputParameters readEnergyParameters(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("output");

  bool enabled = reader->readWithDefault("energyoutput", false);
  const auto interval = reader->readWithDefault("energyoutputinterval", VeryLongTime);
  warnIntervalAndDisable(enabled, interval, "energyoutput", "energyoutputinterval");

  const auto computeVolumeEnergiesEveryOutput =
      reader->readWithDefault("computevolumeenergieseveryoutput", 1);
  const auto terminalOutput = reader->readWithDefault("energyterminaloutput", false);
  const auto terminalPrecision = reader->readWithDefault("energyterminalprecision", 6);

  auto* abortCriteriaReader = baseReader->readSubNode("abortcriteria");
  const auto terminatorMaxTimePostRupture = abortCriteriaReader->readWithDefault(
      "terminatormaxtimepostrupture", std::numeric_limits<double>::infinity());
  const auto terminatorMomentRateThreshold = abortCriteriaReader->readWithDefault(
      "terminatormomentratethreshold", -std::numeric_limits<double>::infinity());

  return EnergyOutputParameters{.enabled = enabled,
                                .computeVolumeEnergiesEveryOutput =
                                    computeVolumeEnergiesEveryOutput,
                                .interval = interval,
                                .terminalOutput = terminalOutput,
                                .terminalPrecision = terminalPrecision,
                                .terminatorMaxTimePostRupture = terminatorMaxTimePostRupture,
                                .terminatorMomentRateThreshold = terminatorMomentRateThreshold};
}

FreeSurfaceOutputParameters
    readFreeSurfaceParameters(ParameterReader* baseReader,
                              std::optional<TimeSeriesMode> defaultTimeSeries,
                              const std::vector<ConfigId>& configs) {
  auto* reader = baseReader->readSubNode("output");

  auto enabled = reader->readWithDefault("surfaceoutput", false);
  const auto interval = reader->readWithDefault("surfaceoutputinterval", VeryLongTime);
  warnIntervalAndDisable(enabled, interval, "surfaceoutput", "surfaceoutputinterval");

  const auto refinement = reader->readWithDefault("surfaceoutputrefinement", 0U);

  // Every level splits each output triangle into four, and the whole refined surface is held in
  // memory while the output is assembled. There is no level at which that stops working, so this
  // states the price rather than refusing to pay it.
  constexpr unsigned RefinementWarningDepth = 3;
  if (refinement > RefinementWarningDepth) {
    logWarning() << "surfaceoutputrefinement =" << refinement << "puts" << (1U << (2 * refinement))
                 << "output cells on every surface face. Memory and output size grow by a factor "
                    "of four with every level.";
  }

  const auto vtkorder = reader->readWithDefault("surfacevtkorder", -1);

  // the velocities by default, wherever the material has them (e.g. acoustic or elastic)
  const auto surfaceOutputMaskString = reader->read<std::string>("surfaceoutputmask");
  std::vector<std::vector<bool>> surfaceOutputMask(builtConfigCount());
  for (const auto config : configs) {
    const auto& layout = configLayout(config);
    std::string velocities;
    for (std::size_t i = 0; i < layout.velocityOffset; ++i) {
      velocities += "0 ";
    }
    velocities += "1 1 1";
    surfaceOutputMask[config] = convertStringToVector<bool>(
        surfaceOutputMaskString.value_or(velocities), layout.numQuantities, false);
  }

  // The free-surface output has always been an average over each output subcell (cf. the former
  // FreeSurfaceIntegrator::computeSubTriangleAverages), i.e. an L2 projection.
  const auto projection = readProjectionMethod(reader, "surfaceprojection", "l2");

  const auto timeSeries = readTimeSeriesMode(reader, "surfacetimeseries", defaultTimeSeries);

  const auto extraTimes = readTimes(reader, "surfaceextratimes");

  return FreeSurfaceOutputParameters{.enabled = enabled,
                                     .refinement = refinement,
                                     .interval = interval,
                                     .vtkorder = vtkorder,
                                     .outputMask = surfaceOutputMask,
                                     .projection = projection,
                                     .timeSeries = timeSeries,
                                     .extraTimes = extraTimes};
}

PickpointParameters readPickpointParameters(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("pickpoint");

  const auto printTimeInterval = reader->readWithDefault("printtimeinterval", 1);
  if (printTimeInterval < 1) {
    logError() << "printtimeinterval of the on-fault receivers has to be at least 1, but is"
               << printTimeInterval;
  }

  // zero: every printtimeinterval time steps of the finest time cluster with fault faces
  const auto samplingInterval = reader->readWithDefault("pickdt", 0.0);
  if (samplingInterval < 0) {
    logError() << "pickdt of the on-fault receivers must not be negative, but is"
               << samplingInterval;
  }

  const auto interval = reader->readWithDefault("outputinterval", VeryLongTime);

  const auto outputMaskString =
      reader->readWithDefault<std::string>("outputmask", "1 1 1 1 1 1 0 0 0 0 0 0");
  const std::array<bool, 12> outputMask = convertStringToArray<bool, 12>(outputMaskString, false);

  const auto pickpointFileName = reader->readPath("ppfilename");

  const auto collectiveio = reader->readWithDefault("receivercollectiveio", false);
  const auto format = reader->readWithDefaultStringEnum<ReceiverOutputFormat>(
      "format",
      "csv",
      {
          {"csv", ReceiverOutputFormat::Csv},
          {"hdf5", ReceiverOutputFormat::Hdf5},
      });
  const auto samplechunk = reader->readWithDefault("samplechunk", static_cast<std::size_t>(0));
  if (reader->readWithDefault("aggregateperrank", false)) {
    logWarning() << "aggregateperrank is no longer supported: the text output writes a file per "
                    "on-fault receiver, and format = 'hdf5' writes all of them into a single file.";
  }

  if (collectiveio && format != ReceiverOutputFormat::Hdf5) {
    logError() << "Collective IO for the on-fault receiver output is still under construction.";
  }

  reader->warnDeprecated({"noutpoints", "maxpickstore"});

  return PickpointParameters{.printTimeInterval = printTimeInterval,
                             .writeInterval = interval,
                             .outputMask = outputMask,
                             .pickpointFileName = pickpointFileName,
                             .collectiveio = collectiveio,
                             .format = format,
                             .samplechunk = samplechunk,
                             .samplingInterval = samplingInterval};
}

ReceiverOutputParameters readReceiverParameters(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("output");

  const auto interval = reader->readWithDefault("receiveroutputinterval", VeryLongTime);
  // a run writes the off-fault receivers if it gives their points, unless it switches them off
  auto enabled = reader->readWithDefault("receiveroutput", reader->hasField("rfilename"));
  warnIntervalAndDisable(enabled, interval, "receiveroutput", "receiveroutputinterval");

  const auto format = reader->readWithDefaultStringEnum<ReceiverOutputFormat>(
      "receiverformat",
      "csv",
      {
          {"csv", ReceiverOutputFormat::Csv},
          {"hdf5", ReceiverOutputFormat::Hdf5},
      });

  const auto computeRotation = reader->readWithDefault("receivercomputerotation", false);
  const auto computeStrain = reader->readWithDefault("receivercomputestrainrate", false);
  const auto samplingInterval = reader->readWithDefault("pickdt", 0.005);
  const auto fileName = reader->readPath("rfilename");

  warnIntervalAndDisable(enabled, samplingInterval, "receiveroutput", "pickdt");

  const auto collectiveio = reader->readWithDefault("receivercollectiveio", false);
  const auto samplechunk =
      reader->readWithDefault("receiversamplechunk", static_cast<std::size_t>(0));

  if (enabled && !fileName.has_value()) {
    logError() << "The off-fault receiver output is enabled, but no receiver point file was given.";
  }

  // note: we'll need to supply a filename, even if we don't use the receivers
  return ReceiverOutputParameters{.enabled = enabled,
                                  .format = format,
                                  .computeRotation = computeRotation,
                                  .computeStrain = computeStrain,
                                  .writeInterval = interval,
                                  .samplingInterval = samplingInterval,
                                  .fileName = fileName.value_or(""),
                                  .collectiveio = collectiveio,
                                  .samplechunk = samplechunk};
}

WaveFieldOutputParameters readWaveFieldParameters(ParameterReader* baseReader,
                                                  std::optional<TimeSeriesMode> defaultTimeSeries,
                                                  const std::vector<ConfigId>& configs) {
  auto* reader = baseReader->readSubNode("output");

  bool enabled = false;
  const auto enabledPre = reader->read<bool>("wavefieldoutput");
  if (enabledPre.has_value()) {
    enabled = enabledPre.value();
  } else if (reader->hasField("format")) {
    const auto format = reader->readWithDefaultEnum<OutputFormat>(
        "format", OutputFormat::None, {OutputFormat::None, OutputFormat::Xdmf});

    // TODO: deprecate the "format" value at some point (not yet though)
    logInfo()
        << "Disabling/enabling the wavefield output via the \"format\" option is deprecated "
           "and may be removed in a future version of SeisSol. Consider using the parameter "
           "\"wavefieldoutput\" instead. To enable/disable wavefield output, add \"wavefieldoutput "
           "= 1\" or \"wavefieldoutput = 0\" to the \"output\" section of your parameters file, "
           "respectively.";

    enabled = format == OutputFormat::Xdmf;
  }

  const auto interval = reader->readWithDefault("timeinterval", VeryLongTime);
  warnIntervalAndDisable(enabled, interval, "wavefieldoutput", "timeinterval");
  const auto refinement =
      reader->readWithDefaultEnum<VolumeRefinement>("refinement",
                                                    VolumeRefinement::NoRefine,
                                                    {VolumeRefinement::NoRefine,
                                                     VolumeRefinement::Refine4,
                                                     VolumeRefinement::Refine8,
                                                     VolumeRefinement::Refine32});

  const auto boundsString =
      reader->readWithDefault("outputregionbounds", std::string("0.0 0.0 0.0 0.0 0.0 0.0"));
  const auto boundsRaw = convertStringToArray<double, 6>(boundsString);
  // only six zeros, the default, stand for no bounds; a zero among others is a bound as they are
  const auto boundsEnabled = std::ranges::any_of(boundsRaw, [](double d) { return d != 0; });
  const OutputInterval intervalX = {.lower = boundsRaw[0], .upper = boundsRaw[1]};
  const OutputInterval intervalY = {.lower = boundsRaw[2], .upper = boundsRaw[3]};
  const OutputInterval intervalZ = {.lower = boundsRaw[4], .upper = boundsRaw[5]};
  const OutputBounds bounds(boundsEnabled, intervalX, intervalY, intervalZ);

  const auto outputMaskString =
      reader->readOrFail<std::string>("ioutputmask", "No output mask given.");
  const auto outputMask = quantityMasks(outputMaskString, configs);

  const auto plasticityMaskString =
      reader->readWithDefault("iplasticitymask", std::string("0 0 0 0 0 0 1"));
  const auto plasticityMask = convertStringToArray<bool, seissol::model::PlasticityQuantityCount>(
      plasticityMaskString, false);

  const auto integrationMaskString =
      reader->readWithDefault("integrationmask", std::string("0 0 0 0 0 0 0 0 0"));
  const auto integrationMask = quantityMasks(integrationMaskString, configs);

  const auto groupsRaw = reader->readList<int>("outputgroups");
  const auto groups = std::unordered_set<int>(groupsRaw.begin(), groupsRaw.end());

  const auto vtkorder = reader->readWithDefault("wavefieldvtkorder", -1);

  const auto computeRotation = reader->readWithDefault("wavefieldcomputerotation", false);
  const auto computeStrain = reader->readWithDefault("wavefieldcomputestrain", false);

  // The wavefield output has always been a point evaluation at the output points (cf. the former
  // refinement::VariableSubsampler), unlike the free-surface output.
  const auto projection = readProjectionMethod(reader, "wavefieldprojection", "pointwise");

  const auto timeSeries = readTimeSeriesMode(reader, "wavefieldtimeseries", defaultTimeSeries);

  const auto extraTimes = readTimes(reader, "wavefieldextratimes");

  if (enabledPre.has_value()) {
    reader->warnDeprecated({"format"});
  }

  return WaveFieldOutputParameters{.enabled = enabled,
                                   .vtkorder = vtkorder,
                                   .interval = interval,
                                   .refinement = refinement,
                                   .bounds = bounds,
                                   .outputMask = outputMask,
                                   .plasticityMask = plasticityMask,
                                   .integrationMask = integrationMask,
                                   .groups = groups,
                                   .computeRotation = computeRotation,
                                   .computeStrain = computeStrain,
                                   .projection = projection,
                                   .timeSeries = timeSeries,
                                   .extraTimes = extraTimes};
}

OutputParameters readOutputParameters(ParameterReader* baseReader,
                                      const std::vector<ConfigId>& configs) {
  auto* reader = baseReader->readSubNode("output");

  const auto hdfcompress = reader->readWithDefault("hdfcompress", 0);

  // Each output has a field of its own that falls back to this one; where neither is given, the
  // writer chooses by the format of the output (see TimeSeriesMode).
  const auto defaultTimeSeries = readTimeSeriesMode(reader, "outputtimeseries", std::nullopt);
  const auto format = reader->readWithDefaultEnum<OutputFormat>(
      "format", OutputFormat::None, {OutputFormat::None, OutputFormat::Xdmf});
  const auto xdmfWriterBackend =
      reader->readWithDefaultStringEnum<XdmfBackend>("xdmfwriterbackend",
                                                     "posix",
                                                     {
                                                         {"posix", XdmfBackend::Posix},
#ifdef USE_HDF
                                                         {"hdf5", XdmfBackend::Hdf5},
#endif
                                                     });

  // the directory and the name of the outputs: outdir and outname, or the older outputfile, which
  // gives both at once; each of the former takes the place of its part of the latter (e.g. outdir
  // given on the command line, for a parameter file with outputfile)
  const auto outputDirR = reader->read<std::string>("outdir");
  const auto outputNameR = reader->read<std::string>("outname");
  std::string outputDir;
  std::string outputName;
  if (outputDirR.has_value() && outputNameR.has_value()) {
    reader->warnDeprecatedSingle("outputfile");
  } else if (const auto prefix = reader->read<std::string>("outputfile"); prefix.has_value()) {
    const auto prefixPath = std::filesystem::path(prefix.value());
    outputDir = prefixPath.parent_path().string();
    outputName = prefixPath.filename().string();
  }
  outputDir = outputDirR.value_or(outputDir);
  outputName = outputNameR.value_or(outputName);
  if (outputName.empty()) {
    logError() << "The outputs have no name: give outname (and outdir), or outputfile.";
  }

  const auto dirPerSim = reader->readWithDefault("outsimdir", false);
  const auto epochInterval = reader->readWithDefault("epochinterval", 0.0);
  const auto vertexWeightOutput = reader->readWithDefault("vertexweightoutput", false);

  const auto checkpointParameters = readCheckpointParameters(baseReader);
  if (checkpointParameters.enabled && configs.size() > 1) {
    logError() << "Checkpoints are not supported yet for runs whose cells compute in several "
                  "configurations.";
  }
  const auto elementwiseParameters = readElementwiseParameters(baseReader, defaultTimeSeries);
  const auto energyParameters = readEnergyParameters(baseReader);
  const auto freeSurfaceParameters =
      readFreeSurfaceParameters(baseReader, defaultTimeSeries, configs);
  const auto pickpointParameters = readPickpointParameters(baseReader);
  const auto receiverParameters = readReceiverParameters(baseReader);
  const auto waveFieldParameters = readWaveFieldParameters(baseReader, defaultTimeSeries, configs);

  reader->warnDeprecated({"projection",
                          "rotation",
                          "interval",
                          "nrecordpoints",
                          "printintervalcriterion",
                          "pickdttype",
                          "ioutputmaskmaterial",
                          "faultoutputflag",
                          "loopstatisticsnetcdfoutput"});

  auto parameters = OutputParameters(format,
                                     xdmfWriterBackend,
                                     hdfcompress,
                                     outputDir,
                                     outputName,
                                     dirPerSim,
                                     checkpointParameters,
                                     elementwiseParameters,
                                     energyParameters,
                                     freeSurfaceParameters,
                                     pickpointParameters,
                                     receiverParameters,
                                     waveFieldParameters);
  parameters.epochInterval = epochInterval;
  parameters.vertexWeightOutput = vertexWeightOutput;
  return parameters;
}
} // namespace seissol::initializer::parameters

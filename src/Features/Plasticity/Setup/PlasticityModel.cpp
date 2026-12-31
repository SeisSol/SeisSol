// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PlasticityModel.h"

#include "Core/Data/DataReader.h"
#include "Features/Plasticity/Setup/PlasticityPointGenerator.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Setup/CellStresses.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"

#include <cassert>
#include <cstddef>
#include <vector>

namespace seissol::initializer {

namespace {

template <typename ParametersT>
std::vector<ParametersT> evaluateAs(data::DataReader& model,
                                    const PlasticityPointGenerator& points) {
  std::vector<ParametersT> parameters;
  MaterialParameterDB<ParametersT> parameterDB;
  parameterDB.setMaterialVector(&parameters);
  parameterDB.evaluate(model, points);
  return parameters;
}

} // namespace

std::vector<model::Plasticity> evaluatePlasticity(data::DataReader& model,
                                                  const PlasticityPointGenerator& points,
                                                  bool withoutStress) {
  if (withoutStress) {
    const auto strength = evaluateAs<model::PlasticityStrength>(model, points);
    return {strength.begin(), strength.end()};
  }
  return evaluateAs<model::Plasticity>(model, points);
}

void setInitialStress(const CellStresses& stresses,
                      const PlasticityPointGenerator& points,
                      std::vector<model::Plasticity>& parameters) {
  const auto pointsPerCell = points.outputPerCell();
  const auto cells = stresses.ids.size();
  assert(parameters.size() == cells * pointsPerCell);
#pragma omp parallel for schedule(static)
  for (std::size_t cell = 0; cell < cells; ++cell) {
    const auto places = points.placesIn(cell);
    for (std::size_t point = 0; point < pointsPerCell; ++point) {
      const auto stress = stresses.at(cell, places[point]);
      auto& ofPoint = parameters[cell * pointsPerCell + point];
      ofPoint.sXX = stress[0];
      ofPoint.sYY = stress[1];
      ofPoint.sZZ = stress[2];
      ofPoint.sXY = stress[3];
      ofPoint.sYZ = stress[4];
      ofPoint.sXZ = stress[5];
    }
  }
}

} // namespace seissol::initializer

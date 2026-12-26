// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Energies.h"

#include "Core/Common/Unit.h"
#include "WavePropagation/Physics/EnergyBase.h"

#include <algorithm>
#include <cstddef>
#include <string>
#include <string_view>
#include <utils/logger.h>
#include <vector>

namespace seissol::writer {

const SIUnit& siUnit(model::EnergyUnit unit) {
  switch (unit) {
  case model::EnergyUnit::Energy:
    return UnitEnergy;
  case model::EnergyUnit::Power:
    return UnitPower;
  case model::EnergyUnit::Moment:
    return UnitMoment;
  case model::EnergyUnit::Momentum:
    return UnitMomentum;
  case model::EnergyUnit::Scalar:
    return UnitScalar;
  }
  logError() << "Unhandled energy unit.";
  return UnitScalar;
}

void EnergiesStorage::setSimcount(size_t count) { simcount_ = count; }

size_t EnergiesStorage::addEnergy(const model::EnergyDescriptor& descriptor) {
  if (descriptor.name.empty()) {
    logError() << "Attempted to register an energy without a name. This usually means that an"
               << "EnergyCompute specialization declares more energies than it names.";
  }
  if (handles_.contains(descriptor.name)) {
    logError() << "Energy" << std::string(descriptor.name) << "registered twice.";
  }
  const auto index = descriptors_.size();
  handles_.emplace(std::string(descriptor.name), index);
  descriptors_.emplace_back(descriptor);
  values_.resize(values_.size() + simcount_, 0);
  return index;
}

double& EnergiesStorage::energy(size_t handle, size_t sim) {
  return values_[simcount_ * handle + sim];
}

[[nodiscard]] double EnergiesStorage::energy(size_t handle, size_t sim) const {
  return values_[simcount_ * handle + sim];
}

[[nodiscard]] size_t EnergiesStorage::handleOf(std::string_view name) const {
  const auto it = handles_.find(name);
  if (it == handles_.end()) {
    // Deliberately fatal: silently returning zero turns a typo into a
    // plausible-looking number that nobody notices.
    logError() << "Unknown energy" << std::string(name).c_str()
               << "-- use EnergiesStorage::has() to test for optional quantities.";
  }
  return it->second;
}

double& EnergiesStorage::energy(std::string_view name, size_t sim) {
  return energy(handleOf(name), sim);
}

[[nodiscard]] double EnergiesStorage::energy(std::string_view name, size_t sim) const {
  return energy(handleOf(name), sim);
}

[[nodiscard]] bool EnergiesStorage::has(std::string_view name) const {
  return handles_.contains(name);
}

[[nodiscard]] const std::vector<model::EnergyDescriptor>& EnergiesStorage::descriptors() const {
  return descriptors_;
}

std::vector<double>& EnergiesStorage::values() { return values_; }

void EnergiesStorage::reset() { std::ranges::fill(values_, 0); }

std::vector<std::size_t> EnergiesStorage::computed(bool volume) const {
  std::vector<std::size_t> handles;
  for (std::size_t handle = 0; handle < descriptors_.size(); ++handle) {
    if (volume || descriptors_[handle].everyOutput) {
      handles.push_back(handle);
    }
  }
  return handles;
}

} // namespace seissol::writer

// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_KERNELS_BATCHRECORDERS_RECORDERS_H_
#define SEISSOL_SRC_CORE_KERNELS_BATCHRECORDERS_RECORDERS_H_

#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Tree/Layer.h"

#include <cstddef>
#include <memory>
#include <utils/logger.h>
#include <vector>

namespace seissol::recording {

/// Records which cells or faces of a layer each kernel on the device works on: as batches, in the
/// table of the layer (see initializer::Layer::getConditionalTable()). An implementation of
/// record() starts with setUpContext().
class AbstractRecorder {
  public:
  virtual ~AbstractRecorder() = default;

  virtual void record(initializer::Layer& layer) = 0;

  protected:
  void checkKey(const ConditionalKey& key) {
    if (currentTable_->contains(key)) {
      logError()
          << "Table key conflict detected. Problems with hashing in batch recording subsystem";
    }
  }

  virtual void setUpContext(initializer::Layer& layer) {
    currentTable_ = &layer.getConditionalTable();
    currentLayer_ = &layer;
  }

  ConditionalTable* currentTable_{nullptr};
  initializer::Layer* currentLayer_{nullptr};
};

/// Runs the recorders added to it on a layer, in the order in which they were added.
class CompositeRecorder : public AbstractRecorder {
  public:
  void record(initializer::Layer& layer) override {
    for (const auto& recorder : concreteRecorders_) {
      recorder->record(layer);
    }
  }

  /// Adds a recorder, which belongs to this one from then on.
  void addRecorder(AbstractRecorder* recorder) {
    concreteRecorders_.push_back(std::shared_ptr<AbstractRecorder>(recorder));
  }

  void removeRecorder(size_t recorderIndex) {
    if (recorderIndex < concreteRecorders_.size()) {
      concreteRecorders_.erase(concreteRecorders_.begin() + recorderIndex);
    }
  }

  private:
  std::vector<std::shared_ptr<AbstractRecorder>> concreteRecorders_;
};

} // namespace seissol::recording

#endif // SEISSOL_SRC_CORE_KERNELS_BATCHRECORDERS_RECORDERS_H_

// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#ifndef SEISSOL_SRC_CORE_IO_EASI_ASAGIMODULE_H_
#define SEISSOL_SRC_CORE_IO_EASI_ASAGIMODULE_H_

#ifdef USE_ASAGI

#include "Core/Modules/Module.h"
#include "Core/Modules/Modules.h"
#include "Core/Parallel/Pin.h"

#include <string>
#include <utils/env.h>

namespace seissol::asagi {

/// How ASAGI shares the data of a file between the ranks (`SEISSOL_ASAGI_MPI_MODE`): every rank
/// holds all of it (`Off`), or they exchange it over MPI windows or a communication thread.
/// `Unknown` stands for any other setting, which ends the program once MPI is set up.
enum class AsagiMPIMode { Off, Windows, CommThread, Unknown };

/**
 * The settings of ASAGI of the process, from the environment before MPI is set up (see Main), with
 * which the runs read the files of ASAGI of their easi models (see data::EasiContext); in the MPI
 * mode CommThread, it runs the communication thread of ASAGI while a run reads its models.
 */
class AsagiModule : public Module {
  private:
  utils::Env env_;

  /** The MPI mode used for ASAGI communication */
  AsagiMPIMode mpiMode_;

  /** The real name set via the environment variable */
  std::string mpiModeName_;

  /** The total number of threads (including the communication thread) */
  int totalThreads_;

  /** Whether the MPI mode had to be downgraded, so that postMPIInit can say so */
  bool warnDowngrade_{false};

  /** The pinning of the SeisSol instance, for the CPU of the communication thread */
  const parallel::Pinning* pinning_{nullptr};

  public:
  explicit AsagiModule(utils::Env& env);
  ~AsagiModule() override = default;
  AsagiModule(const AsagiModule&) = delete;
  void operator=(const AsagiModule&) = delete;
  AsagiModule(AsagiModule&&) = delete;
  void operator=(AsagiModule&&) = delete;

  utils::Env& getEnv();

  /**
   * Set the pinning of the SeisSol instance; the communication thread runs on the first CPU it
   * leaves free.
   *
   * Has to be called before the mesh is read.
   */
  void setPinning(const parallel::Pinning& pinning);

  /**
   * Register for the hooks this module needs, given the MPI mode determined at construction.
   *
   * Has to be called before the initialization phase reaches the earliest of those hooks.
   */
  void registerHooks(Modules& modules);

  /**
   * At the moment this function will only be registered when this warning/error
   * needs to be emitted.
   */
  void postMPIInit() override;

  /**
   * This hook is only registered if the comm thread is required
   */
  void preMesh() override;

  /**
   * This hook is only registered if the comm thread is required
   */
  void postModel() override;

  private:
  /**
   * First guess on the MPI mode
   *
   * The final decision will be made before starting the communication thread
   *
   * @warning This function is called before MPI initialization
   */
  static AsagiMPIMode getMPIMode(utils::Env& env);

  /**
   * @warning This function is called before MPI initialization
   */
  static int getTotalThreads(utils::Env& env);

  public:
  /**
   * @return The MPI mode for ASAGI
   */
  [[nodiscard]] AsagiMPIMode mpiMode() const { return mpiMode_; }

  /**
   * @return The total number of threads available for ASAGI
   */
  [[nodiscard]] int totalThreads() const { return totalThreads_; }

  private:
  static const inline std::string EnvMpiMode = "ASAGI_MPI_MODE";
};

} // namespace seissol::asagi

#endif // USE_ASAGI

#endif // SEISSOL_SRC_CORE_IO_EASI_ASAGIMODULE_H_

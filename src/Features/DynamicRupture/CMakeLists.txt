# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

add_library(seissol-dynamicrupture OBJECT
    Misc.cpp
    Output/Builders/ReceiverBasedOutputBuilder.cpp
    Output/CohesiveZoneReport.cpp
    Output/ConvergenceReport.cpp
    Output/FacePlace.cpp
    Output/FaultEnergies.cpp
    Output/FaultRefiner/FaultRefiners.cpp
    Output/OutputAux.cpp
    Output/OutputManager.cpp
    Output/PickpointOutput.cpp
    Output/ReceiverBasedOutput.cpp
    Setup/DynamicRuptureFeature.cpp
    Setup/DynamicRuptureMatrices.cpp
    Setup/FacePatch.cpp
    Setup/FaultParameterDB.cpp
    Setup/Factory.cpp
    Setup/Initializer/BaseDRInitializer.cpp
    Setup/Initializer/ImposedSlipRatesInitializer.cpp
    Setup/Initializer/LinearSlipWeakeningInitializer.cpp
    Setup/Initializer/NonlinearDampingInitializer.cpp
    Setup/Initializer/RateAndStateInitializer.cpp
    Setup/Initializer/RegularizedNormalStressInitializer.cpp
    Setup/Initializer/ThermalPressurizationInitializer.cpp
    Setup/RateAndStateFactory.cpp
    Setup/ReadParameters.cpp
    Setup/SlipWeakeningFactory.cpp
    Setup/StrengthCorrection.cpp
    Setup/StrengthCorrectionMatrices.cpp
    Setup/WeakSymmetryFeature.cpp
    Setup/WeakSymmetryMatrices.cpp
    Solver/DynamicRupture.cpp
    Solver/DynamicRuptureCluster.cpp
    Solver/DynamicRuptureClusterFactory.cpp
    Solver/DynamicRuptureRecorder.cpp
    Solver/FrictionLaws/FrictionSolver.cpp
    Solver/Storage.cpp
    Solver/WeakSymmetryFields.cpp
    Solver/WeakSymmetryRecorder.cpp
    Solver/WeakSymmetryStage.cpp
    Solver/WeakSymmetryStorage.cpp
)

target_link_libraries(seissol-dynamicrupture PUBLIC seissol-common-properties)
# a feature uses the wave propagation, and the core below it
target_link_libraries(seissol-dynamicrupture PUBLIC seissol-wavepropagation)
target_link_libraries(seissol-lib PUBLIC seissol-dynamicrupture)

# The loops of the friction laws over the points of a face: GCC vectorizes them only if it may
# evaluate both sides of a selection (which could raise a floating-point exception that the source
# does not), and GCC and Clang the ones with square roots only if these need not set errno; see
# Core/Numerical/VectorMath.h. The factories instantiate the friction laws.
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set_source_files_properties(
        Setup/Factory.cpp
        Setup/RateAndStateFactory.cpp
        Setup/SlipWeakeningFactory.cpp
        PROPERTIES COMPILE_OPTIONS "-fno-math-errno;-fno-trapping-math")
endif()

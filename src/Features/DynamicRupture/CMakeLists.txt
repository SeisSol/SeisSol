# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# these factories instantiate the friction laws
set(SEISSOL_FRICTION_LAW_SOURCES
    Setup/Factory.cpp
    Setup/Laws/AgingLaw.cpp
    Setup/Laws/FastVelocityWeakening.cpp
    Setup/Laws/LinearSlipWeakening.cpp
    Setup/Laws/LinearSlipWeakeningTPApprox.cpp
    Setup/Laws/SevereVelocityWeakening.cpp
    Setup/Laws/SlipLaw.cpp
)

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
    Setup/FaultParameterDB.cpp
    Setup/Initializer/BaseDRInitializer.cpp
    Setup/Initializer/DilatancyInitializer.cpp
    Setup/Initializer/FaultSkins.cpp
    Setup/Initializer/ImposedSlipRatesInitializer.cpp
    Setup/Initializer/LinearSlipWeakeningInitializer.cpp
    Setup/Initializer/NonlinearDampingInitializer.cpp
    Setup/Initializer/OpeningInitializer.cpp
    Setup/Initializer/RateAndStateInitializer.cpp
    Setup/Initializer/RegularizedNormalStressInitializer.cpp
    Setup/Initializer/RoughnessDragInitializer.cpp
    Setup/Initializer/ThermalPressurizationInitializer.cpp
    Setup/Initializer/ViscousFlowInitializer.cpp
    Setup/ReadParameters.cpp
    Solver/DynamicRupture.cpp
    Solver/DynamicRuptureCluster.cpp
    Solver/DynamicRuptureClusterFactory.cpp
    Solver/DynamicRuptureRecorder.cpp
    Solver/FrictionLaws/FrictionSolver.cpp
    Solver/Storage.cpp
    ${SEISSOL_FRICTION_LAW_SOURCES}
)

target_link_libraries(seissol-dynamicrupture PUBLIC seissol-common-properties)
# a feature uses the wave propagation, and the core below it
target_link_libraries(seissol-dynamicrupture PUBLIC seissol-wavepropagation)
target_link_libraries(seissol-lib PUBLIC seissol-dynamicrupture)

# The loops of the friction laws over the points of a face: GCC vectorizes them only if it may
# evaluate both sides of a selection (which could raise a floating-point exception that the source
# does not), and GCC and Clang the ones with square roots only if these need not set errno; see
# Core/Numerical/VectorMath.h.
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set_source_files_properties(
        ${SEISSOL_FRICTION_LAW_SOURCES}
        PROPERTIES COMPILE_OPTIONS "-fno-math-errno;-fno-trapping-math")
endif()

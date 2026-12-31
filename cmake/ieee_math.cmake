# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# The options for the sources whose results others are compared with to the bit -- the interpreter
# of the scripts, the interpolation in grids, and the tests of both: the compiler computes as
# IEEE 754 says, each operation rounded by itself, whatever the options before these allow.
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
    # icpx takes -fp-model=fast from -O2 on: reassociation, reciprocals, no sign of zero.
    # -fp-model=precise is not enough against it, as it contracts a * b + c into a fused
    # multiply-add within a statement, also after -ffp-contract=off.
    set(IEEE_MATH_OPTIONS -fno-fast-math -ffp-contract=off)
elseif (CMAKE_CXX_COMPILER_ID MATCHES "NVHPC|PGI")
    set(IEEE_MATH_OPTIONS -Kieee -Mnofma)
else()
    set(IEEE_MATH_OPTIONS)
endif()

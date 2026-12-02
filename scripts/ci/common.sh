# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# Sourced by the scripts of the CI jobs (scripts/ci/jobs): the environment MPI runs in on the
# runners and in the containers of the CI, with more ranks than cores and as root; the root of the
# repository in SEISSOL_CI_ROOT; and ci_cpus, the number of CPUs.

export OMPI_MCA_rmaps_base_oversubscribe=1
export PRTE_MCA_rmaps_base_oversubscribe=1
export PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe
export OMPI_ALLOW_RUN_AS_ROOT=1
export OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

# Open MPI 4 keeps the session directories of all its jobs on a node in one directory,
# <tmpdir>/ompi.<host>.<uid>, which each job removes at its end once it is empty, while the next one
# may be about to create its own in it. That one then fails in MPI_Init ("A call to mkdir was unable
# to create the desired directory ... File exists", "orte_session_dir failed"), as a test did now and
# then where CTest starts many processes at a time. A directory of ours keeps it from becoming empty,
# so that no job removes it (a job removes the files in it, but no directories but its own). Open
# MPI 5 gives each run a top directory of its own.
ci_keep_mpi_session_dir() {
  local host top
  host="$(uname -n)"
  top="${OMPI_MCA_orte_tmpdir_base:-${TMPDIR:-${TEMP:-${TMP:-/tmp}}}}/ompi.${host%%.*}.$(id -u)"
  mkdir -p "${top}/keep" && chmod 700 "${top}" || true
}
ci_keep_mpi_session_dir

SEISSOL_CI_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export SEISSOL_CI_ROOT

ci_cpus() {
  if command -v nproc > /dev/null; then
    nproc
  else
    sysctl -n hw.ncpu
  fi
}

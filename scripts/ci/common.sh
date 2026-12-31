# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

# Sourced by the scripts of the CI jobs (scripts/ci/jobs): the environment MPI runs in on the
# runners and in the containers of the CI, with more ranks than cores and as root; the kernels of
# OpenBLAS for numpy; the root of the repository in SEISSOL_CI_ROOT; and ci_cpus, the number of
# CPUs.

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

# Open MPI 5 asks UCX whether it takes a shared window, for each of them, i.e. for each buffer of the
# output on other processes (SEISSOL_ASYNC_MODE=NODE). UCX sets itself up completely, finds no
# network card on the runner, and gives up again. Meanwhile, it follows the memory of the whole
# process, and can clear the errno of another thread that opens a file. If two ranks create the
# semaphore of that file at the same moment, sem_open of glibc then fails instead of trying again,
# and the ranks wait for each other for good. Open MPI 4 needs UCX, though: in the image of NVHPC, it
# has nothing else for MPI_Win_create.
if [[ "$(ompi_info --version 2>/dev/null || true)" == "Open MPI v5"* ]]; then
  export OMPI_MCA_osc="${OMPI_MCA_osc:-^ucx}"
fi

# The numpy of the image of the Intel compilers (seissol/gha-gpu-intel, Ubuntu 22.04: numpy 1.21.5
# on OpenBLAS 0.3.20) multiplies large matrices wrongly with the kernels that OpenBLAS takes for
# Cooper Lake, as it does on a runner whose CPU has AVX512-BF16: in fault1d.py self-test, a product
# of a 150001 x 3 and a 3 x 6 matrix came out with a relative error of 1.3 (SeisSol/SeisSol run
# 47000678947, icx-2024). The kernels of Haswell run on every runner of x86; the OpenBLAS of the
# other images computes the product right with either.
if [ "$(uname -m)" = x86_64 ]; then
  export OPENBLAS_CORETYPE="${OPENBLAS_CORETYPE:-Haswell}"
fi

SEISSOL_CI_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export SEISSOL_CI_ROOT

ci_cpus() {
  if command -v nproc > /dev/null; then
    nproc
  else
    sysctl -n hw.ncpu
  fi
}

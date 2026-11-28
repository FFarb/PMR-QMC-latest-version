#!/bin/bash
#SBATCH --account=hen_48
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH --output=logs/test-%j.out

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_PROJECT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
PROJECT_DIR="${SLURM_SUBMIT_DIR:-${SCRIPT_PROJECT_DIR}}"
if [[ ! -d "${PROJECT_DIR}" ]]; then
  PROJECT_DIR="${SCRIPT_PROJECT_DIR}"
fi
cd "${PROJECT_DIR}"

echo "[run] SCRIPT_DIR=${SCRIPT_DIR}"
echo "[run] PROJECT_DIR=${PROJECT_DIR}"
echo "[run] PWD=$(pwd)"

if [[ ! -w "${PROJECT_DIR}" ]]; then
  echo "[run] ERROR: project directory is not writable: ${PROJECT_DIR}"
  ls -ld "${PROJECT_DIR}" || true
  exit 10
fi

module purge
module load gcc/13.3.0
module load openmpi/5.0.5

PARAMS_FILE="${PARAMS_FILE:-scripts/submit_params.env}"
if [[ -f "${PARAMS_FILE}" ]]; then
  # shellcheck source=/dev/null
  source "${PARAMS_FILE}"
fi

for d in logs results build; do
  if [[ ! -d "${d}" ]]; then
    echo "[run] ERROR: required directory is missing: ${PROJECT_DIR}/${d}"
    exit 11
  fi
done

BIN="./build/pmr_mpi"
HAMILTONIAN_PATH="${HAMILTONIAN_PATH:-hamiltonians/H2.txt}"
RESULTS_ROOT="${RESULTS_ROOT:-results}"
RUN_TAG="${RUN_TAG:-h2_test_job${SLURM_JOB_ID}}"
RUN_ROOT="${RESULTS_ROOT}/${RUN_TAG}"
if [[ ! -d "${RESULTS_ROOT}" ]]; then
  echo "[run] ERROR: results root is missing: ${PROJECT_DIR}/${RESULTS_ROOT}"
  exit 12
fi
if [[ ! -d "${RUN_ROOT}" ]]; then
  mkdir "${RUN_ROOT}"
fi

if [[ ! -x "${BIN}" ]]; then
  echo "[run] Missing binary: ${BIN}"
  exit 1
fi

echo "[run] Launching PMR MPI run"
echo "[run] hamiltonian=${HAMILTONIAN_PATH}"
echo "[run] results_root=${RUN_ROOT}"
srun "${BIN}" "${HAMILTONIAN_PATH}" "${RUN_ROOT}"
rc=$?
if [[ ${rc} -ne 0 ]]; then
  echo "[run] srun failed with code ${rc}"
  exit ${rc}
fi

echo "[run] All tasks completed"

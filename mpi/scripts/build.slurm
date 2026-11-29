#!/bin/bash
#SBATCH --account=hen_48
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
#SBATCH --output=logs/build-%j.out

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_PROJECT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
PROJECT_DIR="${SLURM_SUBMIT_DIR:-${SCRIPT_PROJECT_DIR}}"
if [[ ! -d "${PROJECT_DIR}" ]]; then
  PROJECT_DIR="${SCRIPT_PROJECT_DIR}"
fi
cd "${PROJECT_DIR}"

echo "[build] SCRIPT_DIR=${SCRIPT_DIR}"
echo "[build] PROJECT_DIR=${PROJECT_DIR}"
echo "[build] PWD=$(pwd)"

if [[ ! -w "${PROJECT_DIR}" ]]; then
  echo "[build] ERROR: project directory is not writable: ${PROJECT_DIR}"
  ls -ld "${PROJECT_DIR}" || true
  exit 10
fi

for d in logs build; do
  if [[ ! -d "${d}" ]]; then
    echo "[build] ERROR: required directory is missing: ${PROJECT_DIR}/${d}"
    exit 11
  fi
done

module purge
module load gcc/13.3.0
module load openmpi/5.0.5

PARAMS_FILE="${PARAMS_FILE:-scripts/submit_params.env}"
if [[ -f "${PARAMS_FILE}" ]]; then
  # shellcheck source=/dev/null
  source "${PARAMS_FILE}"
fi

HAMILTONIAN_PATH="${HAMILTONIAN_PATH:-hamiltonians/H2.txt}"
BETA_VALUE="${BETA_VALUE:-14}"
STEPS_VALUE="${STEPS_VALUE:-20000000}"
TSTEPS_VALUE="${TSTEPS_VALUE:-20000}"
STEPS_PER_MEASUREMENT_VALUE="${STEPS_PER_MEASUREMENT_VALUE:-10}"
PARTICLE_NUMBER_TARGET_VALUE="${PARTICLE_NUMBER_TARGET_VALUE:--1}"
EVEN_SUBLATTICE_TARGET_VALUE="${EVEN_SUBLATTICE_TARGET_VALUE:--1}"
ODD_SUBLATTICE_TARGET_VALUE="${ODD_SUBLATTICE_TARGET_VALUE:--1}"
ENABLE_LOOP_REVERSAL_VALUE="${ENABLE_LOOP_REVERSAL_VALUE:-1}"
ENABLE_LOOP_EXCHANGE_VALUE="${ENABLE_LOOP_EXCHANGE_VALUE:-1}"
ENABLE_SEGMENT_EXCHANGE_VALUE="${ENABLE_SEGMENT_EXCHANGE_VALUE:-1}"
LOG_UPDATE_STATS_VALUE="${LOG_UPDATE_STATS_VALUE:-0}"
ENABLE_TARGETED_LOOPS_VALUE="${ENABLE_TARGETED_LOOPS_VALUE:-1}"
ENABLE_CYCLE_COMPLETION_VALUE="${ENABLE_CYCLE_COMPLETION_VALUE:-1}"
ENABLE_BLOCK_SWAP_VALUE="${ENABLE_BLOCK_SWAP_VALUE:-1}"
EXPORT_GREEDY_STATS_VALUE="${EXPORT_GREEDY_STATS_VALUE:-0}"
CHAIN_SUBMIT="${CHAIN_SUBMIT:-OFF}"

PARAM_BAK="build/parameters.hpp.build${SLURM_JOB_ID}.bak"
cp src/parameters.hpp "${PARAM_BAK}"
restore_parameters() {
  if [[ -f "${PARAM_BAK}" ]]; then
    mv -f "${PARAM_BAK}" src/parameters.hpp
  fi
}
trap restore_parameters EXIT

echo "[build] Configuring parameters: beta=${BETA_VALUE}, steps=${STEPS_VALUE}"
set_define() {
  local key="$1"
  local value="$2"
  sed -i -E "s|^#define[[:space:]]+${key}[[:space:]]+.*$|#define ${key} ${value}|" src/parameters.hpp
}

set_define beta_default "${BETA_VALUE}"
set_define steps "${STEPS_VALUE}"
set_define Tsteps "${TSTEPS_VALUE}"
set_define stepsPerMeasurement "${STEPS_PER_MEASUREMENT_VALUE}"
set_define PARTICLE_NUMBER_TARGET "${PARTICLE_NUMBER_TARGET_VALUE}"
set_define EVEN_SUBLATTICE_TARGET "${EVEN_SUBLATTICE_TARGET_VALUE}"
set_define ODD_SUBLATTICE_TARGET "${ODD_SUBLATTICE_TARGET_VALUE}"
set_define ENABLE_LOOP_REVERSAL "${ENABLE_LOOP_REVERSAL_VALUE}"
set_define ENABLE_LOOP_EXCHANGE "${ENABLE_LOOP_EXCHANGE_VALUE}"
set_define ENABLE_SEGMENT_EXCHANGE "${ENABLE_SEGMENT_EXCHANGE_VALUE}"
set_define LOG_UPDATE_STATS "${LOG_UPDATE_STATS_VALUE}"
set_define ENABLE_TARGETED_LOOPS "${ENABLE_TARGETED_LOOPS_VALUE}"
set_define ENABLE_CYCLE_COMPLETION "${ENABLE_CYCLE_COMPLETION_VALUE}"
set_define ENABLE_BLOCK_SWAP "${ENABLE_BLOCK_SWAP_VALUE}"
set_define EXPORT_GREEDY_STATS "${EXPORT_GREEDY_STATS_VALUE}"

echo "[build] Building prepare utility"
g++ -O3 -std=c++17 src/prepare.cpp -o build/prepare
if [[ $? -ne 0 ]]; then
  echo "[build] prepare compilation failed"
  exit 1
fi

if [[ "${HAMILTONIAN_PATH}" = /* ]]; then
  HAM_INPUT="${HAMILTONIAN_PATH}"
else
  HAM_INPUT="${PROJECT_DIR}/${HAMILTONIAN_PATH}"
fi
echo "[build] Generating src/hamiltonian.hpp from ${HAM_INPUT}"
pushd src >/dev/null
../build/prepare "${HAM_INPUT}"
popd >/dev/null
if [[ $? -ne 0 ]]; then
  echo "[build] hamiltonian generation failed"
  exit 2
fi

echo "[build] Compiling build/pmr_mpi"
mpicxx -O3 -std=c++17 src/main.cpp -o build/pmr_mpi

if [[ $? -ne 0 ]]; then
  echo "[build] Compilation failed"
  exit 3
fi

echo "[build] Success: ${PROJECT_DIR}/build/pmr_mpi"

CHAIN_MODE="$(echo "${CHAIN_SUBMIT}" | tr '[:lower:]' '[:upper:]')"
if [[ "${CHAIN_MODE}" == "ON" ]]; then
  echo "[build] CHAIN_SUBMIT=ON, submitting scripts/submit.slurm with dependency afterok:${SLURM_JOB_ID}"
  SUBMIT_OUT="$(sbatch --dependency=afterok:${SLURM_JOB_ID} --export=ALL,PARAMS_FILE="${PARAMS_FILE}" scripts/submit.slurm)"
  echo "[build] ${SUBMIT_OUT}"
fi

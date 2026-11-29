#!/bin/bash
#SBATCH --account=hen_48
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --time=00:59:00
#SBATCH --output=logs/submit-%j.out

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_PROJECT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
PROJECT_DIR="${SLURM_SUBMIT_DIR:-${SCRIPT_PROJECT_DIR}}"
if [[ ! -d "${PROJECT_DIR}" ]]; then
  PROJECT_DIR="${SCRIPT_PROJECT_DIR}"
fi
cd "${PROJECT_DIR}"

echo "[submit] SCRIPT_DIR=${SCRIPT_DIR}"
echo "[submit] PROJECT_DIR=${PROJECT_DIR}"
echo "[submit] PWD=$(pwd)"

if [[ ! -w "${PROJECT_DIR}" ]]; then
  echo "[submit] ERROR: project directory is not writable: ${PROJECT_DIR}"
  ls -ld "${PROJECT_DIR}" || true
  exit 10
fi

for d in logs results build; do
  if [[ ! -d "${d}" ]]; then
    echo "[submit] ERROR: required directory is missing: ${PROJECT_DIR}/${d}"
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
BETA_TRAJECTORY="${BETA_TRAJECTORY:-OFF}"
BETA_FINAL="${BETA_FINAL:-${BETA_VALUE}}"
BETA_STEP="${BETA_STEP:-1}"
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
RESULTS_ROOT="${RESULTS_ROOT:-results}"
RUN_TAG="${RUN_TAG:-h2_beta${BETA_VALUE}_steps${STEPS_VALUE}_job${SLURM_JOB_ID}}"
RUN_ROOT="${RESULTS_ROOT}/${RUN_TAG}"
if [[ ! -d "${RESULTS_ROOT}" ]]; then
  echo "[submit] ERROR: results root is missing: ${PROJECT_DIR}/${RESULTS_ROOT}"
  exit 12
fi
if [[ ! -d "${RUN_ROOT}" ]]; then
  mkdir "${RUN_ROOT}"
fi
FINAL_SUMMARY="${RUN_ROOT}/beta_trajectory_summary.txt"
FINAL_SUMMARY_TSV="${RUN_ROOT}/beta_trajectory_summary.tsv"
{
  echo "=== PMR MPI Beta Trajectory Summary Table ==="
  echo "run_tag=${RUN_TAG}"
  echo "hamiltonian=${HAMILTONIAN_PATH}"
  echo "beta_trajectory=${BETA_TRAJECTORY}"
  echo "beta_start=${BETA_VALUE}"
  echo "beta_final=${BETA_FINAL}"
  echo "beta_step=${BETA_STEP}"
  echo "steps=${STEPS_VALUE}"
  echo "Tsteps=${TSTEPS_VALUE}"
  echo "stepsPerMeasurement=${STEPS_PER_MEASUREMENT_VALUE}"
  echo "particle_target=${PARTICLE_NUMBER_TARGET_VALUE}"
  echo "even_target=${EVEN_SUBLATTICE_TARGET_VALUE}"
  echo "odd_target=${ODD_SUBLATTICE_TARGET_VALUE}"
  echo "ENABLE_LOOP_REVERSAL=${ENABLE_LOOP_REVERSAL_VALUE}"
  echo "ENABLE_LOOP_EXCHANGE=${ENABLE_LOOP_EXCHANGE_VALUE}"
  echo "ENABLE_SEGMENT_EXCHANGE=${ENABLE_SEGMENT_EXCHANGE_VALUE}"
  echo "LOG_UPDATE_STATS=${LOG_UPDATE_STATS_VALUE}"
  echo "ENABLE_TARGETED_LOOPS=${ENABLE_TARGETED_LOOPS_VALUE}"
  echo "ENABLE_CYCLE_COMPLETION=${ENABLE_CYCLE_COMPLETION_VALUE}"
  echo "ENABLE_BLOCK_SWAP=${ENABLE_BLOCK_SWAP_VALUE}"
  echo "EXPORT_GREEDY_STATS=${EXPORT_GREEDY_STATS_VALUE}"
  echo "slurm_job_id=${SLURM_JOB_ID}"
  echo
  printf "%-12s %-10s %-16s %-14s %-14s %-14s %-14s %-14s %-18s %-16s %s\n" \
    "beta" "mpi_ranks" "samples_per_cpu" "total_samples" "mean_sgnW" "stdev_sgnW" "mean_q" "max_q" "total_cpu_time_s" "wall_time_s" "observables"
} > "${FINAL_SUMMARY}"
echo -e "beta\tmpi_ranks\tsamples_per_cpu\ttotal_samples\tmean_sgnW\tstdev_sgnW\tmean_q\tmax_q\ttotal_cpu_time_s\twall_time_s\tobservables" > "${FINAL_SUMMARY_TSV}"

PARAM_BAK="build/parameters.hpp.job${SLURM_JOB_ID}.bak"
cp src/parameters.hpp "${PARAM_BAK}"
restore_parameters() {
  if [[ -f "${PARAM_BAK}" ]]; then
    mv -f "${PARAM_BAK}" src/parameters.hpp
  fi
}
trap restore_parameters EXIT
set_define() {
  local key="$1"
  local value="$2"
  sed -i -E "s|^#define[[:space:]]+${key}[[:space:]]+.*$|#define ${key} ${value}|" src/parameters.hpp
}

echo "[submit] Applying static parameters from env"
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

echo "[submit] Building prepare utility"
g++ -O3 -std=c++17 src/prepare.cpp -o build/prepare
if [[ $? -ne 0 ]]; then
  echo "[submit] Build failed: prepare"
  exit 1
fi

if [[ "${HAMILTONIAN_PATH}" = /* ]]; then
  HAM_INPUT="${HAMILTONIAN_PATH}"
else
  HAM_INPUT="${PROJECT_DIR}/${HAMILTONIAN_PATH}"
fi
echo "[submit] Generating src/hamiltonian.hpp from ${HAM_INPUT}"
pushd src >/dev/null
../build/prepare "${HAM_INPUT}"
popd >/dev/null
if [[ $? -ne 0 ]]; then
  echo "[submit] Hamiltonian generation failed"
  exit 2
fi

if ! awk -v step="${BETA_STEP}" 'BEGIN{exit !(step+0 > 0)}'; then
  echo "[submit] ERROR: BETA_STEP must be > 0. Got: ${BETA_STEP}"
  exit 13
fi

BETA_MODE="$(echo "${BETA_TRAJECTORY}" | tr '[:lower:]' '[:upper:]')"
if [[ "${BETA_MODE}" != "ON" && "${BETA_MODE}" != "OFF" ]]; then
  echo "[submit] ERROR: BETA_TRAJECTORY must be ON or OFF. Got: ${BETA_TRAJECTORY}"
  exit 14
fi

build_beta_list() {
  local start="$1"
  local final="$2"
  local step="$3"
  awk -v b0="${start}" -v bf="${final}" -v st="${step}" '
    BEGIN{
      eps = 1e-12;
      if(st <= 0) exit 2;
      dir = (bf >= b0) ? 1 : -1;
      step_signed = (dir > 0) ? st : -st;
      b = b0 + 0;
      n = 0;
      while((dir > 0 && b <= bf + eps) || (dir < 0 && b >= bf - eps)){
        printf "%.12g\n", b;
        b += step_signed;
        n++;
        if(n > 10000) exit 3;
      }
      last = b - step_signed;
      if((dir > 0 && last < bf - eps) || (dir < 0 && last > bf + eps)){
        printf "%.12g\n", bf;
      }
    }
  '
}

beta_to_label() {
  local beta_raw="$1"
  local label="${beta_raw//-/_m}"
  label="${label//./p}"
  echo "${label}"
}

mapfile -t BETA_LIST < <(
  if [[ "${BETA_MODE}" == "OFF" ]]; then
    printf "%s\n" "${BETA_VALUE}"
  else
    build_beta_list "${BETA_VALUE}" "${BETA_FINAL}" "${BETA_STEP}"
  fi
)

if [[ ${#BETA_LIST[@]} -eq 0 ]]; then
  echo "[submit] ERROR: no beta values were generated."
  exit 15
fi

echo "[submit] Beta schedule: ${BETA_LIST[*]}"

BIN="./build/pmr_mpi"

HAM_NAME="$(basename "${HAMILTONIAN_PATH}")"
HAM_NAME="${HAM_NAME%.*}"

for beta_current in "${BETA_LIST[@]}"; do
  beta_label="$(beta_to_label "${beta_current}")"
  BETA_RUN_ROOT="${RUN_ROOT}/beta_${beta_label}"
  MPI_STDOUT="${RUN_ROOT}/mpi_stdout_beta_${beta_label}.log"
  BETA_RUN_DIR="${BETA_RUN_ROOT}/${HAM_NAME}"
  RUN_LOG="${BETA_RUN_DIR}/run.log"
  SUMMARY_LOG="${BETA_RUN_DIR}/summary.txt"
  PROGRESS_LOG="${BETA_RUN_DIR}/progress.txt"
  SUMMARY_LATEST="${RUN_ROOT}/summary_beta_${beta_label}.txt"

  mkdir -p "${BETA_RUN_ROOT}"
  mkdir -p "${BETA_RUN_DIR}"
  rm -f "${RUN_LOG}" "${SUMMARY_LOG}" "${PROGRESS_LOG}" "${SUMMARY_LATEST}" "${MPI_STDOUT}"

  echo "[submit] Configuring beta=${beta_current}"
  set_define beta_default "${beta_current}"

  echo "[submit] Building build/pmr_mpi for beta=${beta_current}"
  mpicxx -O3 -std=c++17 src/main.cpp -o build/pmr_mpi
  if [[ $? -ne 0 ]]; then
    echo "[submit] Build failed: pmr_mpi at beta=${beta_current}"
    exit 3
  fi

  echo "[submit] Running PMR MPI run for beta=${beta_current}"
  echo "[submit] hamiltonian=${HAM_INPUT}"
  echo "[submit] results_root=${BETA_RUN_ROOT}"
  srun "${BIN}" "${HAM_INPUT}" "${BETA_RUN_ROOT}" | tee "${MPI_STDOUT}"
  rc=$?
  if [[ ${rc} -ne 0 ]]; then
    echo "[submit] Run failed with code ${rc} at beta=${beta_current}"
    exit ${rc}
  fi

  if [[ -f "${RUN_LOG}" ]]; then
    cp "${RUN_LOG}" "${RUN_ROOT}/run_beta_${beta_label}.log"
  fi
  if [[ -f "${SUMMARY_LOG}" ]]; then
    awk '
      BEGIN {in_block=0; block=""; last=""}
      /^=== PMR MPI Summary ===$/ {in_block=1; block=$0 ORS; next}
      in_block {block = block $0 ORS}
      /^=== End Summary ===$/ && in_block {last=block; in_block=0; block=""}
      END {
        if (last != "") {
          printf "%s", last;
          exit 0;
        }
        exit 1;
      }
    ' "${SUMMARY_LOG}" > "${SUMMARY_LATEST}" || cp "${SUMMARY_LOG}" "${SUMMARY_LATEST}"
  fi
  if [[ -f "${PROGRESS_LOG}" ]]; then
    cp "${PROGRESS_LOG}" "${RUN_ROOT}/progress_beta_${beta_label}.txt"
  fi

  if [[ -f "${SUMMARY_LATEST}" ]]; then
    mpi_size_val="$(grep -m1 '^mpi_size=' "${SUMMARY_LATEST}" | cut -d= -f2- || true)"
    measurements_val="$(grep -m1 '^measurements=' "${SUMMARY_LATEST}" | cut -d= -f2- || true)"
    mean_sgn_val="$(grep -m1 '^Total mean(sgn(W))' "${SUMMARY_LATEST}" | sed -E 's/.*= *//' || true)"
    stdev_sgn_val="$(grep -m1 '^Total std.dev.(sgn(W))' "${SUMMARY_LATEST}" | sed -E 's/.*= *//' || true)"
    mean_q_val="$(grep -m1 '^Total mean(q)' "${SUMMARY_LATEST}" | sed -E 's/.*= *//' || true)"
    max_q_val="$(grep -m1 '^Total max(q)' "${SUMMARY_LATEST}" | sed -E 's/.*= *//' || true)"
    cpu_time_val="$(grep -m1 '^Total elapsed cpu time' "${SUMMARY_LATEST}" | sed -E 's/.*= *([^ ]+).*/\1/' || true)"
    wall_time_val="$(grep -m1 '^Wall-clock time' "${SUMMARY_LATEST}" | sed -E 's/.*= *([^ ]+).*/\1/' || true)"
    h_offdiag_mean_val="$(awk '
      /^Total of observable #[0-9]+: H_\{offdiag\}$/ {mode=1; next}
      mode==1 && /^Total mean\(O\) = / {sub(/^.*= /,"",$0); print $0; exit}
    ' "${SUMMARY_LATEST}")"
    samples_per_cpu_val="${measurements_val}"
    total_samples_val="$(awk -v n="${measurements_val:-0}" -v m="${mpi_size_val:-0}" 'BEGIN{printf "%.12g", n*m}')" || total_samples_val=""
    observables_val="$(awk '
      /^Total of observable #[0-9]+:/       {name=$0; sub(/^.*: /,"",name); mode=1; next}
      /^Total of derived observable:/        {name=$0; sub(/^.*: /,"",name); mode=1; next}
      mode==1 && /^Total mean\(O\) = /      {mean=$0; sub(/^.*= /,"",mean); mode=2; next}
      mode==2 && /^Total std.dev.\(O\) = /  {std=$0; sub(/^.*= /,"",std); printf "%s: mean=%s std=%s; ", name, mean, std; mode=0}
    ' "${SUMMARY_LATEST}")"
    observables_tsv_val="${observables_val//$'\t'/ }"
    observables_tsv_val="${observables_tsv_val//$'\n'/ }"

    {
      printf "%-12s %-10s %-16s %-14s %-14s %-14s %-14s %-14s %-18s %-16s %s\n" \
        "${beta_current}" \
        "${mpi_size_val}" \
        "${samples_per_cpu_val}" \
        "${total_samples_val}" \
        "${mean_sgn_val}" \
        "${stdev_sgn_val}" \
        "${mean_q_val}" \
        "${max_q_val}" \
        "${cpu_time_val}" \
        "${wall_time_val}" \
        "${observables_val}"
    } >> "${FINAL_SUMMARY}"
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "${beta_current}" \
      "${mpi_size_val}" \
      "${samples_per_cpu_val}" \
      "${total_samples_val}" \
      "${mean_sgn_val}" \
      "${stdev_sgn_val}" \
      "${mean_q_val}" \
      "${max_q_val}" \
      "${cpu_time_val}" \
      "${wall_time_val}" \
      "${observables_tsv_val}" >> "${FINAL_SUMMARY_TSV}"

    if [[ "${mean_q_val}" == "0" && "${h_offdiag_mean_val}" == "0" ]]; then
      echo "[submit] WARNING: beta=${beta_current} produced mean_q=0 and H_offdiag=0."
      echo "[submit] WARNING: this usually indicates a purely diagonal Hamiltonian in the compiled src/hamiltonian.hpp."
    fi

    echo "[submit] beta=${beta_current} summary captured in ${FINAL_SUMMARY}"
  else
    echo "[submit] WARNING: expected summary not found at ${SUMMARY_LATEST}"
  fi
done

echo "[submit] Final summary: ${FINAL_SUMMARY}"
echo "[submit] Final summary (TSV): ${FINAL_SUMMARY_TSV}"
echo "[submit] Completed"

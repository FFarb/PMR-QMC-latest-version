#!/bin/bash
#SBATCH --account=hen_48
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --time=00:59:00
#SBATCH --mem=32G
#SBATCH --output=logs/merge-greedy-stats-%j.out

set -euo pipefail

if [[ -z "${RUN_DIR:-}" ]]; then
  echo "ERROR: RUN_DIR is required."
  echo "Example:"
  echo "  sbatch --export=ALL,RUN_DIR=results/8site_4p_beta6_greedy_stats_5000000/beta_6/tv_ring_8site_uniform scripts/merge_greedy_stats.slurm"
  exit 2
fi

module purge
module load gcc/13.3.0
module load python/3.11.9

python --version

PARTIAL_DIR="${RUN_DIR}/merge_partials_${SLURM_JOB_ID}"
mkdir -p "${PARTIAL_DIR}"
export RUN_DIR
export PARTIAL_DIR

echo "[merge] parallel partial merge with ${SLURM_NTASKS} tasks"
srun --ntasks="${SLURM_NTASKS}" bash -lc 'python scripts/merge_greedy_stats.py "${RUN_DIR}" --partial-dir "${PARTIAL_DIR}" --rank "${SLURM_PROCID}" --size "${SLURM_NTASKS}" --partial-only'

echo "[merge] final merge of partial outputs"
python scripts/merge_greedy_stats.py "${RUN_DIR}" --partial-dir "${PARTIAL_DIR}" --merge-partials

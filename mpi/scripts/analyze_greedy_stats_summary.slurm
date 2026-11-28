#!/bin/bash
#SBATCH --account=hen_48
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:59:00
#SBATCH --output=logs/analyze-greedy-stats-%j.out

set -euo pipefail

if [[ -z "${RUN_DIR:-}" ]]; then
  echo "ERROR: RUN_DIR is required."
  echo "Example:"
  echo "  sbatch --export=ALL,RUN_DIR=results/8site_30m/beta_6/tv_ring_8site_uniform scripts/analyze_greedy_stats_summary.slurm"
  exit 2
fi

module purge
module load gcc/13.3.0 || true

echo "[analyze] RUN_DIR=${RUN_DIR}"
python3 scripts/analyze_greedy_stats_summary.py --run-dir "${RUN_DIR}"

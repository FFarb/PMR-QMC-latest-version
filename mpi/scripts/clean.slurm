#!/bin/bash
#SBATCH --account=hen_48
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:05:00
#SBATCH --output=logs/clean-%j.out

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
mkdir -p logs

echo "[clean] Removing build/results/logs content"
rm -rf build results
mkdir -p build results logs

echo "[clean] Done"

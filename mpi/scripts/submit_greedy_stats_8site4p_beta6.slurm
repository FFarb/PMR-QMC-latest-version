#!/bin/bash
# Submit this file itself with sbatch. It immediately submits the real MPI run
# through scripts/submit.slurm using only Slurm/sbatch export variables.
# No nested bash execution is used.
#
# Example:
#   sbatch scripts/submit_greedy_stats_8site4p_beta6.slurm

#SBATCH --account=hen_48
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:05:00
#SBATCH --output=logs/greedy-stats-submit-8site4p-beta6-%j.out

set -euo pipefail

STEPS_VALUE="${STEPS_VALUE:-5000000}"
RUN_TAG="${RUN_TAG:-8site_4p_beta6_greedy_stats_${STEPS_VALUE}}"

echo "[greedy-stats-submit] submitting scripts/submit.slurm"
echo "[greedy-stats-submit] RUN_TAG=${RUN_TAG}"
echo "[greedy-stats-submit] STEPS_VALUE=${STEPS_VALUE}"

sbatch \
  --job-name=greedy-8s4p-b6 \
  --nodes="${GREEDY_NODES:-1}" \
  --ntasks="${GREEDY_NTASKS:-32}" \
  --time="${GREEDY_TIME:-24:00:00}" \
  --partition="${GREEDY_PARTITION:-main}" \
  --export=ALL,HAMILTONIAN_PATH=hamiltonians/tv_ring_8site_uniform.txt,BETA_VALUE=6,BETA_TRAJECTORY=OFF,STEPS_VALUE="${STEPS_VALUE}",TSTEPS_VALUE=1500,STEPS_PER_MEASUREMENT_VALUE=5,PARTICLE_NUMBER_TARGET_VALUE=4,EVEN_SUBLATTICE_TARGET_VALUE=-1,ODD_SUBLATTICE_TARGET_VALUE=-1,ENABLE_LOOP_REVERSAL_VALUE=0,ENABLE_LOOP_EXCHANGE_VALUE=0,ENABLE_SEGMENT_EXCHANGE_VALUE=0,ENABLE_TARGETED_LOOPS_VALUE=0,ENABLE_CYCLE_COMPLETION_VALUE=1,ENABLE_BLOCK_SWAP_VALUE=1,EXPORT_GREEDY_STATS_VALUE=1,RESULTS_ROOT=results,RUN_TAG="${RUN_TAG}" \
  scripts/submit.slurm

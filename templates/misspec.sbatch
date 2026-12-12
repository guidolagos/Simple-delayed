#!/bin/bash
# Cost of setting the repair policy with the wrong failure model
# (scripts/run_misspecification.jl): for the groups (system, delay) whose system has
# NMIN <= n <= NMAX, the best r-out-of-n and optimal count-based policies of every
# planner model evaluated under every true model, and the state-based ones if
# n <= 22. Output: output/misspec/opt_<group>.csv and cross_<group>.csv. Finished
# groups are skipped, so re-submitting the same command is safe.
#
# Give memory and time on the command line together with NMIN, NMAX and NCHUNKS
# (= size of --array, kept fixed between submissions for the same NMIN/NMAX), e.g.
#   sbatch --job-name=ms-small --array=1-20 --mem=2G --time=02:00:00 \
#          --export=ALL,NMIN=1,NMAX=14,NCHUNKS=20 templates/misspec.sbatch
# See README, "Misspecified failure models", for the pilots and the production run.
#SBATCH --job-name=misspec
#SBATCH --partition=compute-slim
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%A_%a.out

: "${NMIN:?set NMIN with --export}"
: "${NMAX:?set NMAX with --export}"
: "${NCHUNKS:?set NCHUNKS with --export (equal to the size of --array)}"

module purge
module load softwares
module load Julia/1.10.4-linux-x86_64

set -eo pipefail
cd "${SLURM_SUBMIT_DIR}"

echo "host: $(hostname)  job: ${SLURM_JOB_ID}  task: ${SLURM_ARRAY_TASK_ID}/${NCHUNKS}  n: ${NMIN}-${NMAX}  commit: $(git rev-parse --short HEAD)  start: $(date -Is)"
julia --project=. scripts/run_misspecification.jl "${SLURM_ARRAY_TASK_ID}" "${NCHUNKS}" \
    --min-n="${NMIN}" --max-n="${NMAX}" ${EXTRA:-}
echo "end: $(date -Is)"

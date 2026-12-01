#!/usr/bin/env bash
# One pipeline step for one array element. Submitted by submit_all.sh:
#   sbatch --array=1-N aws/parallelcluster/task.sbatch STEP
# Without --array the step runs once (steps that take no item).
#SBATCH --job-name=sdfmrd
#SBATCH --output=logs/slurm/%x_%A_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?run through sbatch}"
source aws/parallelcluster/pcluster_env.sh
STEP=${1:?step}
if [[ -n ${SLURM_ARRAY_TASK_ID:-} ]]; then
  bash bin/run_step.sh "$STEP" "@$(( SLURM_ARRAY_TASK_ID - 1 ))"
else
  bash bin/run_step.sh "$STEP"
fi
rm -rf "$TMP_DIR"

# Settings for AWS ParallelCluster. Sourced by submit_all.sh and every job.
# Edit the lines marked EDIT; everything else follows from them.

export PRESET=${PRESET:-lazare2026}                          # EDIT: lazare2026 | earland2024 | custom
export PROJECT_ROOT=${PROJECT_ROOT:-/fsx/sdfmrd}             # EDIT if FSx is mounted elsewhere
export CONDA_SH=${CONDA_SH:-$HOME/miniforge3/etc/profile.d/conda.sh}   # EDIT if conda lives elsewhere

export WORK=$PROJECT_ROOT/$PRESET/work
export REF_DIR=$PROJECT_ROOT/ref
export RESULTS=$PROJECT_ROOT/$PRESET/results
export TMP_DIR=${SLURM_TMPDIR:-/scratch}/sdfmrd_${SLURM_JOB_ID:-local}   # node-local NVMe
export KEEP_RAW=0                                            # delete .sra once the panel BAM exists
export THREADS=${SLURM_CPUS_PER_TASK:-4}
# Java heap = 75% of the job's memory (SLURM_MEM_PER_NODE is in MB)
if [[ -n ${SLURM_MEM_PER_NODE:-} ]]; then export JAVA_MEM=$(( SLURM_MEM_PER_NODE * 3 / 4 / 1024 ))g; fi

mkdir -p "$TMP_DIR"
# shellcheck source=/dev/null
source "$CONDA_SH" && conda activate sdfmrd

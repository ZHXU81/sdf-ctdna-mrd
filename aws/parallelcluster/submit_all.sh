#!/usr/bin/env bash
# =============================================================================
# Submit the full pipeline to Slurm on AWS ParallelCluster (run on the head node).
#   cd ~/sdf-ctdna-mrd && bash aws/parallelcluster/submit_all.sh
#   PATIENTS="P165 P114" REMOTE_BG=1 bash aws/parallelcluster/submit_all.sh   # 2-patient trial first
#
# Job chain (each group starts when the previous one has finished):
#   prepare[samples] -> pon_normal[normals] -> pon_merge -> somatic[patients]
#     -> sites -> [background, if REMOTE_BG=1] -> counts[lymph samples] -> calls (+ figures)
# Dependencies use afterany: one failed sample does not block the chain.
# Failed items show up in logs/slurm/ and in the warnings of the next steps;
# rerun them with, for example:
#   sbatch --array=17,52 aws/parallelcluster/task.sbatch prepare
# Index n is line n of: bash bin/run_step.sh items prepare
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/../.."
source aws/parallelcluster/pcluster_env.sh
source config/config.sh
mkdir -p logs/slurm

[[ -s $GNOMAD && -s ${REF%.fasta}.dict ]] || { echo "Reference missing. Run once on the head node: bash bin/00_get_reference.sh"; exit 1; }
[[ -s $INTERVALS ]] || bash bin/01_prepare_panel.sh

n () { bash bin/run_step.sh items "$1" | wc -l; }
nS=$(n prepare); nN=$(n pon_normal); nP=$(n somatic); nL=$(n counts)
echo "Preset $PRESET: $nP patients, $nS samples to prepare, $nN normals, $nL lymph samples"

jid () { echo "${1%%;*}"; }
sub () { jid "$(sbatch --parsable "$@")"; }
T=aws/parallelcluster/task.sbatch
J1=$(sub --partition=work --cpus-per-task=4 --mem=12G --time=12:00:00 --array=1-"$nS"%40 "$T" prepare)
J2=$(sub --partition=work --cpus-per-task=4 --mem=12G --time=8:00:00 --array=1-"$nN"%40 --dependency=afterany:"$J1" "$T" pon_normal)
J3=$(sub --partition=ondemand --cpus-per-task=4 --mem=30G --time=6:00:00 --dependency=afterany:"$J2" "$T" pon_merge)
J4=$(sub --partition=work --cpus-per-task=8 --mem=30G --time=24:00:00 --array=1-"$nP"%40 --dependency=afterany:"$J3" "$T" somatic)
J5=$(sub --partition=ondemand --cpus-per-task=2 --mem=8G --time=1:00:00 --dependency=afterany:"$J4" "$T" sites)
if [[ ${REMOTE_BG:-0} == 1 ]]; then   # stream other patients' lymph regions instead of preparing them
  J5=$(sub --partition=work --cpus-per-task=4 --mem=8G --time=6:00:00 --dependency=afterany:"$J5" "$T" background)
fi
J6=$(sub --partition=work --cpus-per-task=2 --mem=8G --time=6:00:00 --array=1-"$nL"%40 --dependency=afterany:"$J5" "$T" counts)
J7=$(sub --partition=ondemand --cpus-per-task=2 --mem=8G --time=4:00:00 --dependency=afterany:"$J6" "$T" calls)
echo "Submitted: prepare $J1 -> pon $J2 -> merge $J3 -> somatic $J4 -> sites $J5 -> counts $J6 -> calls $J7"
echo "Watch: squeue -u $USER    Logs: logs/slurm/    Results: $RESULTS"

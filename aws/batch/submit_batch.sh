#!/usr/bin/env bash
# =============================================================================
# Submit the pipeline to AWS Batch as a chain of (array) jobs.
#   export S3_ROOT=s3://my-bucket/sdfmrd JOB_QUEUE=sdfmrd-spot JOB_DEFINITION=sdfmrd
#   PRESET=lazare2026 PATIENTS="P165 P114" REMOTE_BG=1 bash aws/batch/submit_batch.sh   # trial run
#   PRESET=lazare2026 bash aws/batch/submit_batch.sh                         # full cohort
#
# Needs only bash, awk and the AWS CLI on the submitting machine.
# Chain: [reference] -> panel -> prepare[] -> pon_normal[] -> pon_merge -> somatic[]
#        -> sites -> counts[] -> calls
# A failed array element writes $S3_ROOT/$PRESET/failed/STEP.ITEM and exits 0
# (CONTINUE_ON_ERROR=1), so the chain keeps going. Resubmit failed items with:
#   bash aws/batch/submit_batch.sh one prepare DF165
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/../.."
: "${S3_ROOT:?export S3_ROOT=s3://bucket/prefix}"
: "${JOB_QUEUE:?export JOB_QUEUE}"; : "${JOB_DEFINITION:?export JOB_DEFINITION}"
export PRESET=${PRESET:-lazare2026}
export WORK=${TMPDIR:-/tmp}/sdfmrd_submit REF_DIR=${TMPDIR:-/tmp}/sdfmrd_submit/ref   # only for config.sh; nothing is written there
source config/config.sh
source bin/lib.sh

# The jobs read the same sample sheet as this script.
SAMPLES_S3=$S3_ROOT/$PRESET/samples.tsv
aws s3 cp --only-show-errors "$SAMPLES" "$SAMPLES_S3"

# submit STEP VCPU MEM_GB ARRAY_SIZE DEPENDS_ON [ITEM] -> job id
submit () {
  local step=$1 cpu=$2 mem=$3 n=$4 dep=$5 item=${6:-} args=() cmd
  cmd="\"$step\""; [[ -n $item ]] && cmd="$cmd,\"$item\""
  local ov
  ov=$(printf '{"command":[%s],"resourceRequirements":[{"type":"VCPU","value":"%s"},{"type":"MEMORY","value":"%s"}],"environment":[{"name":"PRESET","value":"%s"},{"name":"PATIENTS","value":"%s"},{"name":"REMOTE_BG","value":"%s"},{"name":"S3_ROOT","value":"%s"},{"name":"SAMPLES_S3","value":"%s"},{"name":"THREADS","value":"%s"},{"name":"JAVA_MEM","value":"%sg"}]}' \
       "$cmd" "$cpu" "$(( mem * 1024 ))" "$PRESET" "${PATIENTS:-}" "${REMOTE_BG:-0}" "$S3_ROOT" "$SAMPLES_S3" "$cpu" "$(( mem * 3 / 4 ))")
  (( n > 1 )) && args+=(--array-properties "size=$n")
  [[ -n $dep ]] && args+=(--depends-on "jobId=$dep")
  aws batch submit-job --job-name "sdfmrd-$PRESET-$step" --job-queue "$JOB_QUEUE" \
      --job-definition "$JOB_DEFINITION" --container-overrides "$ov" "${args[@]}" --query jobId --output text
}

if [[ ${1:-} == one ]]; then          # resubmit a single item: one STEP ITEM
  submit "$2" 8 30 1 "" "${3:-}"; exit 0
fi

n () { bash bin/run_step.sh items "$1" | wc -l; }
nS=$(n prepare); nN=$(n pon_normal); nP=$(n somatic); nL=$(n counts)
echo "Preset $PRESET: $nP patients, $nS samples, $nN normals, $nL lymph samples"

J0=""
if ! aws s3 ls "$S3_ROOT/ref/af-only-gnomad.hg38.vcf.gz.tbi" >/dev/null 2>&1; then
  J0=$(submit reference 2 8 1 ""); echo "reference  $J0"
fi
J1=$(submit panel      2  8 1     "$J0"); echo "panel      $J1"
J2=$(submit prepare    4 16 "$nS" "$J1"); echo "prepare    $J2 ($nS)"
J3=$(submit pon_normal 4 16 "$nN" "$J2"); echo "pon_normal $J3 ($nN)"
J4=$(submit pon_merge  4 30 1     "$J3"); echo "pon_merge  $J4"
J5=$(submit somatic    8 30 "$nP" "$J4"); echo "somatic    $J5 ($nP)"
J6=$(submit sites      2  8 1     "$J5"); echo "sites      $J6"
if [[ ${REMOTE_BG:-0} == 1 ]]; then
  J6=$(submit background 4 8 1    "$J6"); echo "background $J6"
fi
J7=$(submit counts     2  8 "$nL" "$J6"); echo "counts     $J7 ($nL)"
J8=$(submit calls      2  8 1     "$J7"); echo "calls      $J8"
echo "Results will appear in $S3_ROOT/$PRESET/results/ ; failures in $S3_ROOT/$PRESET/failed/"

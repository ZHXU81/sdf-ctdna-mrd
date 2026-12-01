#!/usr/bin/env bash
# =============================================================================
# Run one pipeline step for one item. Cluster and cloud wrappers call this,
# so every scheduler runs exactly the same commands.
#
#   bash bin/run_step.sh STEP [ITEM | @INDEX]
#   bash bin/run_step.sh items STEP          # print the work items of STEP, one per line
#
# STEP       items             what runs
#   reference  -                 bin/00_get_reference.sh
#   panel      -                 bin/01_prepare_panel.sh
#   prepare    every sample      bin/10_prepare_sample.sh
#   pon_normal normal samples    bin/20_pon_normal.sh
#   pon_merge  -                 bin/21_pon_merge.sh
#   somatic    patients          bin/30_call_somatic.sh
#   sites      -                 bin/40_select_sites.py (all patients with calls)
#   background -                 bin/51_fetch_remote_background.sh (only when REMOTE_BG=1)
#   counts     lymph samples     bin/50_count_lymph.py
#   calls      -                 bin/60_call_mrd.py + bin/70_plots.py
#
# @INDEX is a 0-based position in the item list (AWS Batch array index;
# Slurm wrappers pass SLURM_ARRAY_TASK_ID - 1).
# "prepare" and "counts" cover every lymph sample in the sheet, because each
# patient's background comes from the other patients' lymph. With REMOTE_BG=1,
# "prepare" covers only the selected patients and "background" streams the
# other lymph samples' site regions from S3 instead.
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../config/config.sh"
source "$HERE/lib.sh"

items () {
  case $1 in
    prepare)    { all_samples; [[ ${REMOTE_BG:-0} == 1 ]] || PATIENTS= samples_with_role lymph; } \
                  | tr ' ' '\n' | grep -v '^$' | awk '!s[$0]++' ;;
    pon_normal) samples_with_role normal | tr ' ' '\n' | grep -v '^$' ;;
    somatic)    patient_list | tr ' ' '\n' | grep -v '^$' ;;
    counts)     PATIENTS= samples_with_role lymph | tr ' ' '\n' | grep -v '^$' ;;
    *)          echo "-" ;;
  esac
}

STEP=${1:?usage: run_step.sh STEP [ITEM|@INDEX] | run_step.sh items STEP}
if [[ $STEP == items ]]; then items "${2:?step}"; exit 0; fi
ITEM=${2:-}
if [[ $ITEM == @* ]]; then
  ITEM=$(items "$STEP" | sed -n "$(( ${ITEM#@} + 1 ))p")
  [[ -n $ITEM ]] || die "index ${2#@} is outside the item list of $STEP"
fi

case $STEP in
  reference)  bash "$HERE/00_get_reference.sh" ;;
  panel)      bash "$HERE/01_prepare_panel.sh" ;;
  prepare)    bash "$HERE/10_prepare_sample.sh" "${ITEM:?sample}" ;;
  pon_normal) bash "$HERE/20_pon_normal.sh" "${ITEM:?normal sample}" ;;
  pon_merge)  bash "$HERE/21_pon_merge.sh" ;;
  somatic)    bash "$HERE/30_call_somatic.sh" "${ITEM:?patient}" ;;
  sites)
    PATIENTS= $PY "$HERE/40_select_sites.py" --work "$WORK" --samples "$SAMPLES" \
      --threshold-rule "$THRESHOLD_RULE" --min-dp "$MIN_TUMOR_DP" --min-vaf "$MIN_TUMOR_VAF" \
      --germline-vaf "$GERMLINE_VAF" --ch-min-alt "$CH_MIN_ALT" --ch-min-vaf "$CH_MIN_VAF" \
      --drop-sex-chrom "$DROP_SEX_CHROM" --consequence-set "$CONSEQUENCE_SET" ;;
  background) bash "$HERE/51_fetch_remote_background.sh" ;;
  counts)
    $PY "$HERE/50_count_lymph.py" --work "$WORK" --samples "$SAMPLES" --sample "${ITEM:?lymph sample}" --force \
      --min-bq "$MIN_BQ" --min-mq "$MIN_MQ" --reps "$DOWNSAMPLE_REPS" --ds-scale "$DS_SCALE" ;;
  calls)
    $PY "$HERE/60_call_mrd.py" --work "$WORK" --samples "$SAMPLES" --results "$RESULTS" --patients $(patient_list) \
      --model "$ERROR_MODEL" --k "$K_CONST" --indel-cutoff "$INDEL_CUTOFF" --min-background "$MIN_BACKGROUND" \
      --bg-germline-vaf "$BG_GERMLINE_VAF" --min-detected "$MIN_DETECTED" --clinical "${CLINICAL:-}"
    $PY "$HERE/70_plots.py" --work "$WORK" --results "$RESULTS" ;;
  *) die "unknown step $STEP" ;;
esac

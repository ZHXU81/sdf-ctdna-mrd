#!/usr/bin/env bash
# =============================================================================
# Run the whole pipeline on one Linux machine (workstation, EC2 instance).
#
#   conda activate sdfmrd
#   PRESET=lazare2026 PATIENTS="P165 P114" bash run_local.sh      # small test
#   PRESET=lazare2026 NPAR=8 THREADS=4 bash run_local.sh          # whole cohort
#   bash run_local.sh calls                                        # rerun from one stage
#
# Stages: reference panel prepare pon somatic sites background counts calls plots
# Each stage skips work that is already done, so an interrupted run can be
# restarted with the same command. For a cluster, see aws/.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
source config/config.sh
source bin/lib.sh

STAGES="reference panel prepare pon somatic sites background counts calls plots"
START=${1:-reference}
[[ " $STAGES " == *" $START "* ]] || die "unknown stage '$START'; choose from: $STAGES"
run_from=0
want () { [[ $1 == "$START" ]] && run_from=1; [[ $run_from == 1 ]]; }

PATS=$(patient_list)
log "Preset $PRESET | $(echo $PATS | wc -w) patients | WORK=$WORK"
export PRESET WORK REF_DIR RESULTS THREADS JAVA_MEM PATIENTS="${PATIENTS:-}"

if want reference && [[ ! -s $GNOMAD || ! -s ${REF%.fasta}.dict ]]; then bash bin/00_get_reference.sh; fi
if want panel; then bash bin/01_prepare_panel.sh; fi

if want prepare; then
  # Background needs every lymph sample. Process all lymph samples in the sheet
  # unless REMOTE_BG=1, in which case only the selected patients are prepared
  # and the rest of the cohort is streamed as region BAMs (stage "background").
  SAMPLES_TO_DO="$(all_samples)"
  if [[ ${REMOTE_BG:-0} != 1 ]]; then
    SAMPLES_TO_DO="$SAMPLES_TO_DO $(PATIENTS= samples_with_role lymph)"
  fi
  echo $SAMPLES_TO_DO | tr ' ' '\n' | sort -u | grep -v '^$' \
    | xargs -P "$NPAR" -I{} bash -c 'bash bin/10_prepare_sample.sh {} || echo "FAILED prepare {}"' \
    | tee -a "$WORK/logs/run_prepare.log"
fi

if want pon; then
  for N in $(samples_with_role normal); do echo "$N"; done \
    | xargs -P "$NPAR" -I{} bash -c 'bash bin/20_pon_normal.sh {} || echo "FAILED pon {}"'
  bash bin/21_pon_merge.sh
fi

if want somatic; then
  for P in $PATS; do echo "$P"; done \
    | xargs -P "$NPAR" -I{} bash -c 'bash bin/30_call_somatic.sh {} || echo "FAILED somatic {}"' \
    | tee -a "$WORK/logs/run_somatic.log"
fi

if want sites; then
  # Selection runs on every patient with calls, so carriers are known cohort-wide.
  $PY bin/40_select_sites.py --work "$WORK" --samples "$SAMPLES" \
    --threshold-rule "$THRESHOLD_RULE" --min-dp "$MIN_TUMOR_DP" --min-vaf "$MIN_TUMOR_VAF" \
    --germline-vaf "$GERMLINE_VAF" --ch-min-alt "$CH_MIN_ALT" --ch-min-vaf "$CH_MIN_VAF" \
    --drop-sex-chrom "$DROP_SEX_CHROM" --consequence-set "$CONSEQUENCE_SET"
fi

if want background && [[ ${REMOTE_BG:-0} == 1 ]]; then bash bin/51_fetch_remote_background.sh; fi

if want counts; then
  # union_sites may have changed since the last run: recount
  rm -f "$WORK"/counts/*.counts.tsv
  PATIENTS= samples_with_role lymph | tr ' ' '\n' | grep -v '^$' \
    | xargs -P "$NPAR" -I{} $PY bin/50_count_lymph.py --work "$WORK" --samples "$SAMPLES" --sample {} \
        --min-bq "$MIN_BQ" --min-mq "$MIN_MQ" --reps "$DOWNSAMPLE_REPS" --ds-scale "$DS_SCALE"
fi

if want calls; then
  $PY bin/60_call_mrd.py --work "$WORK" --samples "$SAMPLES" --results "$RESULTS" --patients $PATS \
    --model "$ERROR_MODEL" --k "$K_CONST" --indel-cutoff "$INDEL_CUTOFF" --min-background "$MIN_BACKGROUND" \
    --bg-germline-vaf "$BG_GERMLINE_VAF" --min-detected "$MIN_DETECTED" --clinical "${CLINICAL:-}"
fi

if want plots; then $PY bin/70_plots.py --work "$WORK" --results "$RESULTS"; fi
log "Done. Tables: $RESULTS/mrd  Figures: $RESULTS/figures"

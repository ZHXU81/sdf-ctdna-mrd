#!/usr/bin/env bash
# =============================================================================
# AWS Batch entry point: stage inputs from S3 -> run one step -> push outputs.
#   container command: STEP [ITEM]      (array jobs pick ITEM from AWS_BATCH_JOB_ARRAY_INDEX)
#
# Required environment: S3_ROOT (e.g. s3://my-bucket/sdfmrd), PRESET
# Optional: PATIENTS, REMOTE_BG, SAMPLES_S3 (custom sample sheet), CONTINUE_ON_ERROR (default 1)
#
# S3 layout
#   $S3_ROOT/ref/                       hg38 + GATK resources (shared by presets)
#   $S3_ROOT/$PRESET/work/{ref,bam,qc,calls,sites,counts,bg,logs}
#   $S3_ROOT/$PRESET/results/           final tables and figures
#   $S3_ROOT/$PRESET/failed/STEP.ITEM   marker written when an item fails
# Each job copies only the files its step reads, so a container never holds
# more than one sample's BAMs.
# =============================================================================
set -euo pipefail
cd /opt/sdf-ctdna-mrd
: "${S3_ROOT:?set S3_ROOT}"; : "${PRESET:?set PRESET}"
STEP=${1:?step}; ITEM=${2:-}
[[ -z $ITEM && -n ${AWS_BATCH_JOB_ARRAY_INDEX:-} ]] && ITEM="@$AWS_BATCH_JOB_ARRAY_INDEX"
[[ -z $ITEM && $STEP =~ ^(prepare|pon_normal|somatic|counts)$ ]] && ITEM="@0"

LOCAL=${LOCAL_ROOT:-/scratch}/job_${AWS_BATCH_JOB_ID:-local}
export WORK=$LOCAL/work REF_DIR=$LOCAL/ref RESULTS=$LOCAL/results TMP_DIR=$LOCAL/tmp KEEP_RAW=0
S3_WORK=$S3_ROOT/$PRESET/work; S3_REF=$S3_ROOT/ref; S3_RES=$S3_ROOT/$PRESET/results
mkdir -p "$LOCAL"
if [[ -n ${SAMPLES_S3:-} ]]; then aws s3 cp --only-show-errors "$SAMPLES_S3" "$LOCAL/samples.tsv"; export SAMPLES=$LOCAL/samples.tsv; fi
source config/config.sh
source bin/lib.sh
[[ $ITEM == @* ]] && ITEM=$(bash bin/run_step.sh items "$STEP" | sed -n "$(( ${ITEM#@} + 1 ))p")

q="--only-show-errors"
get ()    { aws s3 cp $q "$S3_WORK/$1" "$WORK/$1" 2>/dev/null || true; }                  # one work file, may be absent
getdir () { aws s3 sync $q "$S3_WORK/$1" "$WORK/$1" --exclude "*" --include "${2:-*}"; }    # work folder, filtered
put ()    { aws s3 sync $q "$WORK/$1" "$S3_WORK/$1" --exclude "*" --include "${2:-*}"; }
ref ()    { for f in "$@"; do aws s3 sync $q "$S3_REF" "$REF_DIR" --exclude "*" --include "$f"; done; }
FASTA=(Homo_sapiens_assembly38.fasta Homo_sapiens_assembly38.fasta.fai Homo_sapiens_assembly38.dict)

trap 'put logs; rm -rf "$LOCAL"' EXIT
log "Batch job: step=$STEP item=${ITEM:--} preset=$PRESET"

# ---- stage inputs ---------------------------------------------------------------
[[ $STEP != reference ]] && getdir ref
case $STEP in
  panel)      ref Homo_sapiens_assembly38.dict ;;
  prepare)    ref "${FASTA[@]}"
              [[ $(source_of "$ITEM") == *\;* ]] && ref "Homo_sapiens_assembly38.fasta.64.*" ;;
  pon_normal) ref "${FASTA[@]}"; getdir bam "$ITEM.bam*" ;;
  pon_merge)  ref "${FASTA[@]}" "af-only-gnomad.hg38.vcf.gz*"; getdir calls/pon "*.pon.vcf.gz*" ;;
  somatic)    ref "${FASTA[@]}" "af-only-gnomad.hg38.vcf.gz*" "1000g_pon.hg38.vcf.gz*" ens.chr.gff3.gz \
                  Homo_sapiens_assembly38.haplotype_database.txt
              for s in $(sample_of "$ITEM" tumor) $(sample_of "$ITEM" normal); do getdir bam "$s.bam*"; done
              get calls/pon.vcf.gz; get calls/pon.vcf.gz.tbi ;;
  sites)      getdir calls "*.all_calls.tsv" ;;
  background) get sites/union_sites.tsv ;;
  counts)     get sites/union_sites.tsv; getdir bam "$ITEM.bam*"; getdir bg "$ITEM.bam*"; getdir qc "*.hs.txt" ;;
  calls)      getdir counts; getdir sites; getdir qc "*.hs.txt" ;;
esac

# ---- run ---------------------------------------------------------------------------
if ! bash bin/run_step.sh "$STEP" ${ITEM:+"$ITEM"}; then
  echo "$(date -u +%FT%TZ) $STEP ${ITEM:-} failed" | aws s3 cp $q - "$S3_ROOT/$PRESET/failed/$STEP.${ITEM:-all}"
  [[ ${CONTINUE_ON_ERROR:-1} == 1 ]] && exit 0 || exit 1
fi

# ---- push outputs ---------------------------------------------------------------------
case $STEP in
  reference)  aws s3 sync $q "$REF_DIR" "$S3_REF" ;;
  panel)      put ref ;;
  prepare)    put bam "$ITEM.bam*"; put qc "$ITEM.*" ;;
  pon_normal) put calls/pon "$ITEM.pon.vcf.gz*" ;;
  pon_merge)  put calls "pon.vcf.gz*" ;;
  somatic)    put calls "$ITEM.*"; put qc "$ITEM.*" ;;
  sites)      put sites ;;
  background) put bg ;;
  counts)     put counts "$ITEM.counts.tsv" ;;
  calls)      aws s3 sync $q "$RESULTS" "$S3_RES" ;;
esac
log "Done: $STEP ${ITEM:-}"

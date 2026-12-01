#!/usr/bin/env bash
# =============================================================================
# Optional: build background lymph BAMs without downloading whole runs.
#   bash bin/51_fetch_remote_background.sh
#
# Use this when you process only a few patients but want the full cohort as
# background. For every lymph sample in the sheet that has no local BAM, it
# streams just the reads around the tracking sites straight from the SRA copy
# on S3 (sam-dump --aligned-region), 20-60 s per sample instead of a 10-20 GB
# download.
#
# Two details learned the hard way:
#   - sam-dump needs the full https URL of the run; the bare accession returns
#     no reads for region queries.
#   - --aligned-region returns reads that START inside the region. Regions
#     therefore begin 150 bp (one read length) before each site; with a 1 bp
#     region the depth drops to ~1% of the true value.
# Output: $WORK/bg/<sample>.bam(.bai)
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../config/config.sh"
source "$HERE/lib.sh"
BG=$WORK/bg; mkdir -p "$BG"
SITES=$WORK/sites/union_sites.tsv
[[ -s $SITES ]] || die "Run bin/40_select_sites.py first"
REG=$(awk -F'\t' 'NR>1{s=$2-150; if(s<1)s=1; printf "--aligned-region %s:%d-%d ", $1, s, $2+length($3)}' "$SITES")

fetch_one () {
  local S=$1 SRR=$2 out=$BG/$1.bam
  [[ -s $out.bai || -s $WORK/bam/$S.bam.bai ]] && return 0
  [[ $SRR == SRR* || $SRR == ERR* || $SRR == DRR* ]] || { echo "  $S: source is not an SRA run, skipped"; return 0; }
  for try in 1 2 3; do
    if sam-dump $REG "$SRA_HTTPS/$SRR/$SRR" 2> "$BG/$S.err" | samtools view -b -F 0x900 - \
         | samtools sort -o "$out.tmp" - 2>/dev/null && [[ -s $out.tmp ]]; then
      mv "$out.tmp" "$out"; samtools index "$out"
      echo "  $S ($SRR): $(samtools view -c "$out") reads"; return 0
    fi
    sleep 10
  done
  echo "  WARNING: $S ($SRR) failed, see $BG/$S.err"
}
export -f fetch_one; export BG REG WORK SRA_HTTPS

log "Fetching background regions ($(($(wc -l < "$SITES")-1)) sites), ${NPAR} samples at a time"
awk -F'\t' 'NR>1 && $3=="lymph" {print $2"\t"$4}' "$SAMPLES" \
  | xargs -P "$NPAR" -n 2 bash -c 'fetch_one "$0" "$1"'
log "Background BAMs: $(ls "$BG"/*.bam.bai 2>/dev/null | wc -l) in $BG"

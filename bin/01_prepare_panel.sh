#!/usr/bin/env bash
# =============================================================================
# Turn PANEL_BED into the two interval files the pipeline uses.
#   bash bin/01_prepare_panel.sh
# Outputs (under $WORK/ref):
#   panel.interval_list  Picard/GATK targets (HsMetrics, Mutect2 -L)
#   panel.pad100.bed     targets +/-100 bp, merged; used to subset BAMs
# Zero-length intervals (start == end) are widened to 1 bp; GATK rejects them.
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../config/config.sh"
source "$HERE/lib.sh"
[[ -s $PANEL_BED ]] || die "PANEL_BED not found: $PANEL_BED"
[[ -s ${REF%.fasta}.dict ]] || die "Run bin/00_get_reference.sh first"

awk -F'\t' -v OFS='\t' '!/^(#|track|browser)/ { if ($3 <= $2) $2 = $3 - 1; print $1, $2, $3 }' "$PANEL_BED" \
  > "$WORK/ref/panel.clean.bed"
gatk BedToIntervalList -I "$WORK/ref/panel.clean.bed" -O "$INTERVALS" -SD "${REF%.fasta}.dict" \
  > "$WORK/logs/panel.log" 2>&1
awk -v OFS='\t' '{s=$2-100; if (s<0) s=0; print $1, s, $3+100}' "$WORK/ref/panel.clean.bed" \
  | sort -k1,1V -k2,2n | bedtools merge -i - > "$PANEL_PAD"
log "Panel: $(wc -l < "$WORK/ref/panel.clean.bed") intervals, \
$(awk '{s+=$3-$2} END{printf "%.2f", s/1e6}' "$WORK/ref/panel.clean.bed") Mb -> $INTERVALS"

#!/usr/bin/env bash
# =============================================================================
# Panel of normals, step 1 of 2: Mutect2 tumor-only mode on one normal sample.
#   bash bin/20_pon_normal.sh WB165
#
# A PoN lists sites where the same assay produces false calls in normal
# samples (hard-to-sequence regions, capture artifacts). Lazare et al. built
# it from 50 matched bloods. The public 1000 Genomes PoN is WES data from
# other platforms and misses panel-specific artifacts, so build your own when
# you have >= 10 normals. bin/30_call_somatic.sh uses it automatically.
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../config/config.sh"
source "$HERE/lib.sh"
N=${1:?usage: 20_pon_normal.sh NORMAL_SAMPLE}
D=$WORK/calls/pon; mkdir -p "$D"
o=$D/$N.pon.vcf.gz
[[ -s $o.tbi ]] && { log "$N: PoN input exists"; exit 0; }
[[ -s $WORK/bam/$N.bam.bai ]] || bash "$HERE/10_prepare_sample.sh" "$N"
log "$N: Mutect2 tumor-only for PoN"
# --max-mnp-distance 0: GenomicsDBImport cannot store MNPs
gatk Mutect2 -R "$REF" -I "$WORK/bam/$N.bam" -L "$INTERVALS" --max-mnp-distance 0 \
     --native-pair-hmm-threads "$THREADS" -O "$o" > "$WORK/logs/$N.pon.log" 2>&1

#!/usr/bin/env bash
# =============================================================================
# One patient: paired tumor/normal Mutect2 -> filtered, annotated candidates.
#   bash bin/30_call_somatic.sh P165
#
# Steps
#   1. identity check (CrosscheckFingerprints), report only
#   2. Mutect2 tumor vs matched normal (blood) with gnomAD and a PoN
#   3. optional read-orientation model, then FilterMutectCalls
#   4. split multi-allelic records, left-align, bcftools csq annotation
#   5. export ALL candidates (passing or not) with tumor/normal read counts
# Variant selection (germline, CH, depth, VAF, consequence) happens in
# bin/40_select_sites.py so that every rejected candidate keeps its reason.
#
# Output: $WORK/calls/<patient>.all_calls.tsv
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../config/config.sh"
source "$HERE/lib.sh"
P=${1:?usage: 30_call_somatic.sh PATIENT}
T=$(sample_of "$P" tumor); N=$(sample_of "$P" normal)
[[ -n $T && -n $N ]] || die "$P needs one tumor and one normal sample in $SAMPLES"
o=$WORK/calls/$P
[[ -s $o.all_calls.tsv ]] && { log "$P: calls exist"; exit 0; }
for s in "$T" "$N"; do [[ -s $WORK/bam/$s.bam.bai ]] || bash "$HERE/10_prepare_sample.sh" "$s"; done
TB=$WORK/bam/$T.bam; NB=$WORK/bam/$N.bam

# ---- 1. identity check ---------------------------------------------------------
# Picard's haplotype map is designed for WGS/WES. A small panel covers few of
# its SNPs, so even a self-comparison can score LOD ~1. Only a clearly
# negative tumor-vs-normal LOD (< -5) is treated as a sample swap.
if [[ -s $HAPMAP ]]; then
  gatk CrosscheckFingerprints -I "$TB" -I "$NB" -H "$HAPMAP" --CROSSCHECK_BY FILE \
       --LOD_THRESHOLD 5 --EXIT_CODE_WHEN_MISMATCH 0 -O "$WORK/qc/$P.fingerprint.txt" \
       > "$WORK/logs/$P.fp.log" 2>&1 || true
  lod=$(awk -F'\t' -v t="$T" -v n="$N" '$12==t && $18==n {print $5; exit}' "$WORK/qc/$P.fingerprint.txt" 2>/dev/null || true)
  if awk -v x="${lod:-0}" 'BEGIN{exit !(x < -5)}'; then
    log "WARNING: $P tumor vs normal LOD = $lod. Possible sample swap; see $WORK/qc/$P.fingerprint.txt"
  else
    log "$P: fingerprint LOD tumor vs normal = ${lod:-NA} (no evidence of a swap)"
  fi
fi

# ---- 2-3. Mutect2 + filtering --------------------------------------------------
PON=$PON_PUBLIC; [[ -s $WORK/calls/pon.vcf.gz ]] && PON=$WORK/calls/pon.vcf.gz
log "$P: Mutect2 $T vs $N (PoN: $(basename "$PON"))"
F1R2=(); [[ $USE_ORIENTATION_MODEL == 1 ]] && F1R2=(--f1r2-tar-gz "$o.f1r2.tar.gz")
gatk Mutect2 -R "$REF" -I "$TB" -I "$NB" -normal "$N" -L "$INTERVALS" \
     --germline-resource "$GNOMAD" --panel-of-normals "$PON" "${F1R2[@]}" \
     --native-pair-hmm-threads "$THREADS" -O "$o.raw.vcf.gz" > "$WORK/logs/$P.m2.log" 2>&1
OB=()
if [[ $USE_ORIENTATION_MODEL == 1 ]]; then
  gatk LearnReadOrientationModel -I "$o.f1r2.tar.gz" -O "$o.rom.tar.gz" >> "$WORK/logs/$P.m2.log" 2>&1
  OB=(--ob-priors "$o.rom.tar.gz")
fi
gatk FilterMutectCalls -R "$REF" -V "$o.raw.vcf.gz" "${OB[@]}" -O "$o.filt.vcf.gz" >> "$WORK/logs/$P.m2.log" 2>&1

# ---- 4. normalize + annotate -------------------------------------------------------
bcftools norm -m -any -f "$REF" "$o.filt.vcf.gz" \
  | bcftools csq -f "$REF" -g "$GFF" -p a -l -Oz -o "$o.csq.vcf.gz" 2> "$WORK/logs/$P.csq.log"
tabix -f "$o.csq.vcf.gz"

# ---- 5. export every candidate ---------------------------------------------------------
{ echo -e "chrom\tpos\tref\talt\tfilter\ttumor_ref\ttumor_alt\ttumor_dp\tnormal_ref\tnormal_alt\tnormal_dp\tcsq"
  bcftools query -s "$T,$N" -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%AD{0}\t%AD{1}\t%DP]\t%INFO/BCSQ\n' "$o.csq.vcf.gz" \
    | awk -F'\t' -v OFS='\t' '{if($12=="") $12="."; print}'; } > "$o.all_calls.tsv.tmp"
mv "$o.all_calls.tsv.tmp" "$o.all_calls.tsv"
log "$P: $(($(wc -l < "$o.all_calls.tsv")-1)) candidates -> $o.all_calls.tsv"

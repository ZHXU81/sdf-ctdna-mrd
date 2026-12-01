#!/usr/bin/env bash
# =============================================================================
# Panel of normals, step 2 of 2: merge all finished normals into one PoN.
#   bash bin/21_pon_merge.sh
# Output: $WORK/calls/pon.vcf.gz (sites seen in >= 2 normals)
# With fewer than PON_MIN normals (default 10) nothing is built and
# bin/30_call_somatic.sh falls back to the public 1000 Genomes PoN.
# PON_N=50 limits the PoN to the first 50 normals (Lazare et al. used 50).
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../config/config.sh"
source "$HERE/lib.sh"
D=$WORK/calls/pon
PON_MIN=${PON_MIN:-10}

NORMALS=$(samples_with_role normal)
[[ -n ${PON_N:-} ]] && NORMALS=$(echo $NORMALS | tr ' ' '\n' | head -n "$PON_N" | tr '\n' ' ')
V=(); for N in $NORMALS; do [[ -s $D/$N.pon.vcf.gz.tbi ]] && V+=(-V "$D/$N.pon.vcf.gz"); done
n=$(( ${#V[@]} / 2 ))
if (( n < PON_MIN )); then
  log "Only $n normals finished (< $PON_MIN). No PoN built; the public PoN will be used."
  exit 0
fi
log "PoN: merging $n normals"
rm -rf "$D/pon_db"
gatk GenomicsDBImport -R "$REF" -L "$INTERVALS" --merge-input-intervals true \
     --genomicsdb-workspace-path "$D/pon_db" "${V[@]}" --tmp-dir "$TMP_DIR" > "$WORK/logs/pon_db.log" 2>&1
gatk CreateSomaticPanelOfNormals -R "$REF" --germline-resource "$GNOMAD" \
     -V "gendb://$D/pon_db" -O "$WORK/calls/pon.vcf.gz" > "$WORK/logs/pon_create.log" 2>&1
log "PoN: $(bcftools view -H "$WORK/calls/pon.vcf.gz" | wc -l) sites from $n normals -> $WORK/calls/pon.vcf.gz"

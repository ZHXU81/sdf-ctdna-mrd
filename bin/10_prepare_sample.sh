#!/usr/bin/env bash
# =============================================================================
# One sample: fetch raw data -> panel BAM -> coverage QC.
#   bash bin/10_prepare_sample.sh DF165
#
# The "source" column of the sample sheet decides the route:
#   SRR...                 SRA run. Both public studies deposited aligned
#                          UMI-consensus reads, not raw FASTQ, so the reads are
#                          streamed out with sam-dump and kept as aligned.
#                          No re-alignment, no duplicate marking.
#   *.bam | s3://...bam    Your own aligned BAM (consensus or deduplicated).
#   R1.fq.gz;R2.fq.gz      Raw UMI FASTQ: full consensus workflow
#                          (bin/11_fastq_to_consensus.sh).
#
# Output: $WORK/bam/<sample>.bam(.bai), $WORK/qc/<sample>.hs.txt
# The BAM keeps reads overlapping the panel +/-100 bp and has one read group
# with ID = SM = <sample>, which Mutect2 needs for -normal.
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../config/config.sh"
source "$HERE/lib.sh"
S=${1:?usage: 10_prepare_sample.sh SAMPLE}
OUT=$WORK/bam/$S.bam
SRC=$(source_of "$S"); [[ -n $SRC ]] || die "$S is not in $SAMPLES"
[[ -s $PANEL_PAD ]] || die "Run bin/01_prepare_panel.sh first"

if [[ ! -s $OUT.bai ]]; then
  HDR=$TMP_DIR/$S.header.sam
  make_header () {   # $1 = text for the @PG line
    { echo -e "@HD\tVN:1.6\tSO:unsorted"
      grep '^@SQ' "${REF%.fasta}.dict"
      echo -e "@RG\tID:$S\tSM:$S\tLB:$S\tPL:ILLUMINA"
      echo -e "@PG\tID:prepare\tPN:sdf-ctdna-mrd\tCL:$1"; } > "$HDR"
  }
  # Drop secondary/supplementary, keep panel reads, rewrite RG tags to the new header.
  to_panel_bam () {
    samtools view -h -F 0x900 -L "$PANEL_PAD" - \
      | awk -v OFS='\t' -v s="$S" -v hdr="$HDR" 'BEGIN{while((getline l < hdr)>0) print l}
            /^@/{next}
            {rg=0; for(i=12;i<=NF;i++) if($i ~ /^RG:Z:/){$i="RG:Z:" s; rg=1}
             if(!rg) $(NF+1)="RG:Z:" s; print}' \
      | samtools sort -@ "$THREADS" -m 2G -T "$TMP_DIR/$S" -o "$OUT" -
    samtools index "$OUT"
  }

  case $SRC in
    SRR*|ERR*|DRR*)
      SRA=$RAW/$S.sra
      if [[ ! -s $SRA ]]; then
        log "$S: downloading $SRC"
        if command -v aws >/dev/null; then
          aws s3 cp --only-show-errors --no-sign-request "$SRA_S3/$SRC/$SRC" "$SRA"
        else
          curl -sS -L --fail --retry 20 --retry-delay 30 -C - -o "$SRA" "$SRA_HTTPS/$SRC/$SRC"
        fi
      fi
      if [[ $VALIDATE_SRA == 1 ]]; then
        vdb-validate "$SRA" > "$WORK/logs/$S.vdb.log" 2>&1 || die "$S.sra failed vdb-validate; delete it and rerun"
      fi
      log "$S: sam-dump -> panel BAM (1-3 h for a deep lymph sample)"
      make_header "sam-dump -r $SRC (author-deposited alignments)"
      sam-dump -r "$SRA" 2> "$WORK/logs/$S.samdump.log" | to_panel_bam
      [[ $KEEP_RAW == 1 ]] || rm -f "$SRA"
      ;;
    *.bam|*.cram)
      IN=$SRC
      if [[ $SRC == s3://* ]]; then
        IN=$RAW/$S.${SRC##*.}
        [[ -s $IN ]] || aws s3 cp --only-show-errors "$SRC" "$IN"
      fi
      log "$S: subsetting $IN to the panel"
      make_header "samtools view $SRC"
      samtools view -h -T "$REF" "$IN" | to_panel_bam
      [[ $SRC == s3://* && $KEEP_RAW != 1 ]] && rm -f "$IN"
      ;;
    *\;*)
      R1=${SRC%%;*}; R2=${SRC#*;}
      for r in R1 R2; do
        v=${!r}
        if [[ $v == s3://* ]]; then
          dest=$RAW/${S}_$r.fastq.gz
          [[ -s $dest ]] || aws s3 cp --only-show-errors "$v" "$dest"
          printf -v "$r" '%s' "$dest"
        fi
      done
      bash "$HERE/11_fastq_to_consensus.sh" "$S" "$R1" "$R2"
      ;;
    *) die "$S: cannot interpret source '$SRC'";;
  esac
  rm -f "$HDR"
fi

# ---- coverage QC (Picard HsMetrics, same metric as both papers) -------------
if [[ ! -s $WORK/qc/$S.hs.txt ]]; then
  gatk CollectHsMetrics -I "$OUT" -O "$WORK/qc/$S.hs.txt" -R "$REF" -BI "$INTERVALS" -TI "$INTERVALS" \
       --COVERAGE_CAP 100000 --VALIDATION_STRINGENCY LENIENT > "$WORK/logs/$S.hs.log" 2>&1
fi
med=$(hs_median "$WORK/qc/$S.hs.txt")
min=$MIN_COV_TUMOR; [[ $(role_of "$S") == lymph ]] && min=$MIN_COV_LYMPH
log "$S: median target coverage ${med}x -> $OUT"
if awk -v m="$med" -v t="$min" 'BEGIN{exit !(m<t)}'; then
  log "WARNING: $S is below the ${min}x QC threshold of preset $PRESET"
fi

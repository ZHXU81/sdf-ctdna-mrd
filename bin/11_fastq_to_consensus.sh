#!/usr/bin/env bash
# =============================================================================
# Raw paired FASTQ with UMIs -> UMI-consensus BAM restricted to the panel.
#   bash bin/11_fastq_to_consensus.sh SAMPLE R1.fastq.gz R2.fastq.gz
# Called by 10_prepare_sample.sh; HsMetrics is run there.
#
# Why consensus: lymph ctDNA sits at 1e-4 to 1e-3 VAF, below the ~1e-3
# error rate of a single Illumina read. Reads sharing a UMI and position come
# from one molecule. A per-family majority vote removes most PCR and
# sequencing errors; true variants are present in every family member.
# Families with fewer than 2 reads are dropped (both papers: family size >= 2).
#
# UMI location (UMI_MODE in config.sh):
#   header  UMI is the 8th colon field of the read name (BCL Convert default)
#   inline  UMI is at the start of the read; set READ_STRUCTURE, e.g. "8M2S+T 8M2S+T"
#   none    no UMI; position-based duplicate removal only (much weaker)
#   auto    detect header vs none from the first read name
# Optional: DS_PAIRS=N randomly keeps N read pairs first (seqtk, seed 11).
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../config/config.sh"
source "$HERE/lib.sh"
S=$1; R1=$2; R2=$3
OUT=$WORK/bam/$S.bam
B=$WORK/bam/$S
[[ -s $BWA_IDX.sa ]] || die "bwa index $BWA_IDX.* missing; run bin/00_get_reference.sh"

# ---- optional downsampling -----------------------------------------------------
if [[ ${DS_PAIRS:-0} -gt 0 ]]; then
  log "$S: keeping $DS_PAIRS random read pairs"
  seqtk sample -2 -s 11 "$R1" "$DS_PAIRS" | gzip -1 > "$B.ds_R1.fq.gz"
  seqtk sample -2 -s 11 "$R2" "$DS_PAIRS" | gzip -1 > "$B.ds_R2.fq.gz"
  R1=$B.ds_R1.fq.gz; R2=$B.ds_R2.fq.gz
fi

# ---- where is the UMI? -----------------------------------------------------------
MODE=$UMI_MODE
if [[ $MODE == auto ]]; then
  name=$(zcat -f "$R1" | head -1 | cut -d' ' -f1)
  nf=$(echo "$name" | awk -F: '{print NF}')
  last=$(echo "$name" | awk -F: '{print $NF}')
  if [[ $nf -ge 8 && $last =~ ^[ACGTN+-]{6,}$ ]]; then MODE=header; else MODE=none; fi
  log "$S: first read name $name -> UMI_MODE=$MODE"
  [[ $MODE == none ]] && log "WARNING: no UMI in read names. For inline UMIs set UMI_MODE=inline and READ_STRUCTURE."
fi

# ---- FASTQ -> unmapped BAM with UMIs in the RX tag ----------------------------------
case $MODE in
  header) fgbio FastqToBam --input "$R1" "$R2" --extract-umis-from-read-names true --sample "$S" --library "$S" --output "$B.u.bam" ;;
  inline) fgbio FastqToBam --input "$R1" "$R2" --read-structures $READ_STRUCTURE --sample "$S" --library "$S" --output "$B.u.bam" ;;
  none)   fgbio FastqToBam --input "$R1" "$R2" --sample "$S" --library "$S" --output "$B.u.bam" ;;
  *) die "UMI_MODE must be auto|header|inline|none" ;;
esac

# ---- align and merge tags back --------------------------------------------------------
samtools fastq "$B.u.bam" \
  | bwa mem -t "$THREADS" -p -Y -K 150000000 "$BWA_IDX" - 2> "$WORK/logs/$S.bwa1.log" \
  | fgbio ZipperBams --unmapped "$B.u.bam" --ref "$REF" --output "$B.raw.bam"

if [[ $MODE == none ]]; then
  samtools sort -@ "$THREADS" -T "$TMP_DIR/$S" -o "$B.sorted.bam" "$B.raw.bam"
  gatk MarkDuplicates -I "$B.sorted.bam" -O "$B.dedup.bam" -M "$WORK/qc/$S.dup_metrics.txt" \
       --REMOVE_DUPLICATES true > "$WORK/logs/$S.markdup.log" 2>&1
  samtools view -b -L "$PANEL_PAD" -o "$OUT" "$B.dedup.bam"
  rm -f "$B.sorted.bam" "$B.dedup.bam"
else
  # group reads by UMI (1 mismatch allowed), then one consensus read per family (>= 2 reads)
  samtools sort --template-coordinate -@ "$THREADS" -T "$TMP_DIR/$S" -o "$B.tc.bam" "$B.raw.bam"
  fgbio GroupReadsByUmi --input "$B.tc.bam" --output "$B.grouped.bam" --strategy adjacency --edits 1 \
        --min-map-q 20 --family-size-histogram "$WORK/qc/$S.family_sizes.txt"
  fgbio CallMolecularConsensusReads --input "$B.grouped.bam" --output "$B.cons.u.bam" \
        --min-reads 2 --read-group-id "$S"
  # re-align consensus reads, filter low-quality consensus, keep panel reads
  samtools fastq "$B.cons.u.bam" \
    | bwa mem -t "$THREADS" -p -Y -K 150000000 "$BWA_IDX" - 2> "$WORK/logs/$S.bwa2.log" \
    | fgbio ZipperBams --unmapped "$B.cons.u.bam" --ref "$REF" \
          --tags-to-reverse Consensus --tags-to-revcomp Consensus --output "$B.cons.mapped.bam"
  samtools sort -n -@ "$THREADS" -T "$TMP_DIR/$S.n" -o "$B.cons.qn.bam" "$B.cons.mapped.bam"
  fgbio FilterConsensusReads --input "$B.cons.qn.bam" --output "$B.cons.filt.bam" --ref "$REF" \
        --min-reads 2 --min-base-quality 20 --max-base-error-rate 0.2 --max-read-error-rate 0.05
  samtools sort -@ "$THREADS" -T "$TMP_DIR/$S.c" "$B.cons.filt.bam" \
    | samtools view -b -L "$PANEL_PAD" -o "$OUT" -
  rm -f "$B".{tc,grouped,cons.u,cons.mapped,cons.qn,cons.filt}.bam
fi
samtools index "$OUT"
rm -f "$B.u.bam" "$B.raw.bam" "$B".ds_R?.fq.gz
log "$S: consensus BAM -> $OUT"

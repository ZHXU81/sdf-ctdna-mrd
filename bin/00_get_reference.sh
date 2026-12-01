#!/usr/bin/env bash
# =============================================================================
# Download hg38 and the GATK somatic resources once (~12 GB) into $REF_DIR.
#   bash bin/00_get_reference.sh
#
# Broad's hg38 bundle is used because both studies' authors aligned to it
# (Homo_sapiens_assembly38.fasta), it ships a bwa index, and gnomAD and the
# public PoN use the same contig names.
# =============================================================================
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../config/config.sh"
source "$HERE/lib.sh"
cd "$REF_DIR"

GS=https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0
GATK_BP=https://storage.googleapis.com/gatk-best-practices/somatic-hg38

# 1) reference, fai, bwa index (needed only for FASTQ input), sequence dictionary
for e in "" .fai .64.amb .64.ann .64.bwt .64.pac .64.sa .64.alt; do
  wget -q --show-progress -c "$GS/Homo_sapiens_assembly38.fasta$e"
done
wget -q -c "$GS/Homo_sapiens_assembly38.dict"

# 2) haplotype map for tumor/normal identity checks (optional)
wget -q -c "$GS/Homo_sapiens_assembly38.haplotype_database.txt" \
  || log "haplotype map not downloaded; identity check will be skipped"

# 3) Mutect2 resources: gnomAD allele frequencies and the 1000 Genomes PoN
for f in af-only-gnomad.hg38.vcf.gz af-only-gnomad.hg38.vcf.gz.tbi 1000g_pon.hg38.vcf.gz 1000g_pon.hg38.vcf.gz.tbi; do
  wget -q --show-progress -c "$GATK_BP/$f"
done

# 4) Ensembl GFF3 for bcftools csq. Ensembl contigs lack the "chr" prefix.
if [[ ! -s ens.chr.gff3.gz ]]; then
  wget -q -c -O ens.gff3.gz https://ftp.ensembl.org/pub/release-113/gff3/homo_sapiens/Homo_sapiens.GRCh38.113.gff3.gz
  zcat ens.gff3.gz | sed -E 's/^([0-9]+|X|Y)\t/chr\1\t/; s/^MT\t/chrM\t/' | gzip > ens.chr.gff3.gz
  rm -f ens.gff3.gz
fi
log "Reference resources ready in $REF_DIR"

# =============================================================================
# Global settings. Every bash step sources this file.
#
# Any variable can be overridden from the environment, e.g.
#   PRESET=earland2024 WORK=/fsx/work bash run_local.sh
# The preset fills in study-specific defaults (sample sheet, panel, filters,
# error model). Values you export yourself always win over the preset.
# =============================================================================

REPO=${REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}

# ---- study preset: lazare2026 (HPV-negative) | earland2024 (HPV-positive) | custom
PRESET=${PRESET:-lazare2026}
PRESET_FILE=$REPO/config/presets/$PRESET.sh
[[ -f $PRESET_FILE ]] || { echo "Unknown PRESET=$PRESET (no $PRESET_FILE)" >&2; return 1 2>/dev/null || exit 1; }
# shellcheck source=/dev/null
source "$PRESET_FILE"

# ---- locations ---------------------------------------------------------------
# Keep WORK on fast local or parallel storage (instance NVMe, FSx for Lustre),
# not on a synced folder such as OneDrive.
WORK=${WORK:-$HOME/sdfmrd/$PRESET/work}       # BAMs, calls, counts, logs
REF_DIR=${REF_DIR:-$HOME/sdfmrd/ref}           # hg38 + GATK resources (~12 GB, shared by all runs)
RAW=${RAW:-$WORK/raw}                          # downloaded .sra / BAM / FASTQ
RESULTS=${RESULTS:-$HOME/sdfmrd/$PRESET/results}   # final tables and figures
TMP_DIR=${TMP_DIR:-$WORK/tmp}                  # sort spill; on AWS use instance NVMe

# ---- compute -----------------------------------------------------------------
THREADS=${THREADS:-4}
JAVA_MEM=${JAVA_MEM:-16g}                      # keep <= 75% of the memory given to the job
NPAR=${NPAR:-2}                                # samples processed in parallel by run_local.sh

# ---- raw data handling -------------------------------------------------------
# NCBI SRA public runs are mirrored in the AWS Open Data bucket below (us-east-1).
SRA_S3=${SRA_S3:-s3://sra-pub-run-odp/sra}
SRA_HTTPS=${SRA_HTTPS:-https://sra-pub-run-odp.s3.amazonaws.com/sra}
KEEP_RAW=${KEEP_RAW:-0}                        # 1 = keep .sra/FASTQ after the panel BAM is built
VALIDATE_SRA=${VALIDATE_SRA:-1}                # 0 = skip vdb-validate (slow on network drives)

# ---- UMI handling (FASTQ input only) ------------------------------------------
UMI_MODE=${UMI_MODE:-auto}                     # auto | header | inline | none
READ_STRUCTURE=${READ_STRUCTURE:-"+T +T"}      # used when UMI_MODE=inline, e.g. "8M2S+T 8M2S+T"

# ---- reference files (written by bin/00_get_reference.sh) --------------------
REF=$REF_DIR/Homo_sapiens_assembly38.fasta
BWA_IDX=$REF.64
GNOMAD=$REF_DIR/af-only-gnomad.hg38.vcf.gz
PON_PUBLIC=$REF_DIR/1000g_pon.hg38.vcf.gz
GFF=$REF_DIR/ens.chr.gff3.gz
HAPMAP=$REF_DIR/Homo_sapiens_assembly38.haplotype_database.txt
INTERVALS=$WORK/ref/panel.interval_list        # built from PANEL_BED by bin/01_prepare_panel.sh
PANEL_PAD=$WORK/ref/panel.pad100.bed

export _JAVA_OPTIONS="-Xmx$JAVA_MEM"
mkdir -p "$WORK"/{raw,bam,qc,calls,sites,counts,bg,logs,ref,tmp} "$REF_DIR" "$RESULTS" "$TMP_DIR"

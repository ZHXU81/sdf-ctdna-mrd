# =============================================================================
# Preset: custom (your own cohort)
# Copy this file, point SAMPLES and PANEL_BED at your data, and adjust the
# thresholds. The defaults follow the stricter Lazare 2026 rules, which suit
# deep UMI-consensus panels. See docs/METHODS.md before changing them.
# =============================================================================
: "${SAMPLES:=$REPO/samples/example_custom.tsv}"
: "${CLINICAL:=}"
: "${PANEL_BED:=$REPO/panels/your_panel.hg38.bed}"
: "${TEST_PATIENTS:=}"

: "${THRESHOLD_RULE:=ge}"
: "${MIN_TUMOR_DP:=50}"
: "${MIN_TUMOR_VAF:=0.05}"
: "${GERMLINE_VAF:=0.20}"
: "${CH_MIN_ALT:=2}"
: "${CH_MIN_VAF:=0.005}"
: "${DROP_SEX_CHROM:=1}"
: "${CONSEQUENCE_SET:=coding}"
: "${USE_ORIENTATION_MODEL:=1}"
: "${MIN_COV_TUMOR:=250}"
: "${MIN_COV_LYMPH:=2500}"

: "${ERROR_MODEL:=bem}"
: "${MIN_BQ:=30}"
: "${MIN_MQ:=30}"
: "${DOWNSAMPLE_REPS:=0}"
: "${DS_SCALE:=1.0}"
: "${K_CONST:=2.5}"                       # recalibrate on your own data (docs/METHODS.md, section 5)
: "${INDEL_CUTOFF:=0.001}"
: "${MIN_BACKGROUND:=10}"
: "${BG_GERMLINE_VAF:=0.20}"
: "${MIN_DETECTED:=1}"

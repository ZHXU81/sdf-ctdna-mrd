# =============================================================================
# Preset: Lazare et al., Clin Cancer Res 2026 (HPV-independent HNSCC)
#   Data: SRA PRJNA1290281, 73 patients x (lymph DF, tumor TM, whole blood WB)
#   Assay: 699-gene hybrid-capture panel, UMI consensus (fgbio)
# Values below are from the paper's Methods unless marked "inferred".
# =============================================================================
: "${SAMPLES:=$REPO/samples/lazare2026_PRJNA1290281.tsv}"
: "${CLINICAL:=$REPO/samples/lazare2026_clinical.tsv}"
: "${PANEL_BED:=$REPO/panels/lazare2026_699genes.hg38.bed}"
: "${TEST_PATIENTS:=P165 P114}"           # small test set: one recurrence (MRD+), one non-recurrence (MRD-)

# ---- tumor variant selection (bin/40_select_sites.py) -------------------------
: "${THRESHOLD_RULE:=ge}"                 # ge: DP >= x, VAF >= y
: "${MIN_TUMOR_DP:=50}"
: "${MIN_TUMOR_VAF:=0.05}"
: "${GERMLINE_VAF:=0.20}"                 # matched blood VAF at or above this = germline
: "${CH_MIN_ALT:=2}"                      # matched blood alt reads at or above this = CH
: "${CH_MIN_VAF:=0.005}"                  # or matched blood VAF at or above this = CH
: "${DROP_SEX_CHROM:=1}"                  # remove chrX/chrY/chrM
: "${CONSEQUENCE_SET:=coding}"            # coding (synonymous kept) | nonsynonymous
: "${USE_ORIENTATION_MODEL:=1}"           # LearnReadOrientationModel before FilterMutectCalls
: "${MIN_COV_TUMOR:=250}"                 # QC warning only: median target coverage
: "${MIN_COV_LYMPH:=2500}"

# ---- lymph genotyping and MRD call -------------------------------------------
: "${ERROR_MODEL:=bem}"                   # Weibull/normal per-site background model
: "${MIN_BQ:=30}"
: "${MIN_MQ:=30}"
: "${DOWNSAMPLE_REPS:=0}"                 # no downsampling; full consensus depth
: "${DS_SCALE:=1.0}"
: "${K_CONST:=2.5}"                       # C = k / (Nt x Dm); inferred from the supplementary tables
: "${INDEL_CUTOFF:=0.001}"                # fixed 0.1% cutoff for indels
: "${MIN_BACKGROUND:=10}"                 # fewer background samples -> site not callable
: "${BG_GERMLINE_VAF:=0.20}"              # drop background samples that look germline at the site
: "${MIN_DETECTED:=1}"                    # used only for the count-based call column

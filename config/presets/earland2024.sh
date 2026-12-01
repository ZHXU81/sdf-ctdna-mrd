# =============================================================================
# Preset: Earland et al., Clin Cancer Res 2024;30:1409-1421 (HPV-associated OPSCC)
#   Data: SRA PRJNA1032008, 28 patients x (lymph DF, tumor TM WES, PDWB germline WB WES)
#   Assay: TSO500 panel on lymph; WES on tumor and plasma-depleted whole blood
# Values below are from the paper's Methods unless marked "choice".
# =============================================================================
: "${SAMPLES:=$REPO/samples/earland2024_PRJNA1032008.tsv}"
: "${CLINICAL:=}"                          # Table S1 is not redistributed; see docs/STUDIES.md
: "${PANEL_BED:=$REPO/panels/earland2024_tso500_cds.hg38.bed}"
: "${TEST_PATIENTS:=P025 P044 P073 P119 P195 P022 P039 P059}"   # 5 lymph-positive + 3 lymph-negative in Table S5

# ---- tumor variant selection --------------------------------------------------
: "${THRESHOLD_RULE:=gt}"                 # paper: depth > 10 and AF > 5%
: "${MIN_TUMOR_DP:=10}"
: "${MIN_TUMOR_VAF:=0.05}"
: "${GERMLINE_VAF:=0.20}"
: "${CH_MIN_ALT:=1}"                      # any alt read in PDWB removes the variant
: "${CH_MIN_VAF:=1.01}"                   # VAF rule off; the read rule above already covers it
: "${DROP_SEX_CHROM:=0}"
: "${CONSEQUENCE_SET:=nonsynonymous}"     # VEP non-synonymous in the paper; bcftools csq here
: "${USE_ORIENTATION_MODEL:=0}"           # the original run used plain FilterMutectCalls
: "${MIN_COV_TUMOR:=0}"
: "${MIN_COV_LYMPH:=0}"

# ---- lymph genotyping and MRD call -------------------------------------------
: "${ERROR_MODEL:=loo_mean}"              # base-specific error = mean VAF in other patients' lymph
: "${MIN_BQ:=20}"
: "${MIN_MQ:=20}"
: "${DOWNSAMPLE_REPS:=3}"                 # paper: downsampled in triplicate to uniform coverage
: "${DS_SCALE:=0.9}"                      # choice: target = 0.9 x shallowest sample (paper gives no number)
: "${K_CONST:=2.5}"                       # reported for comparison only; the call uses MIN_DETECTED
: "${INDEL_CUTOFF:=0}"                    # indels use the same leave-one-out mean
: "${MIN_BACKGROUND:=1}"
: "${BG_GERMLINE_VAF:=1.01}"              # off: the original code did not drop germline-like background
: "${MIN_DETECTED:=1}"                    # lymph ctDNA positive if >= 1 tracked variant is detected

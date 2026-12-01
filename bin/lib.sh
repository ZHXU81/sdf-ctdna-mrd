# Shared bash helpers. Source after config/config.sh.
# The sample sheet is tab-separated with a header:
#   patient  sample  role  source
# role is lymph | tumor | normal. source is an SRA run (SRR...), a BAM path
# or s3:// URI, or "R1.fastq.gz;R2.fastq.gz" for raw UMI FASTQ.

log () { echo "[$(date '+%F %T')] $*"; }
die () { echo "ERROR: $*" >&2; exit 1; }

# Patients to process: $PATIENTS if set, otherwise every patient in the sheet.
patient_list () {
  if [[ -n ${PATIENTS:-} ]]; then echo "$PATIENTS"
  else awk -F'\t' 'NR>1 && !seen[$1]++ {printf "%s ", $1}' "$SAMPLES"; fi
}

# sample_of PATIENT ROLE -> sample name (first match)
sample_of () { awk -F'\t' -v p="$1" -v r="$2" 'NR>1 && $1==p && $3==r {print $2; exit}' "$SAMPLES"; }

# source_of SAMPLE -> source column
source_of () { awk -F'\t' -v s="$1" 'NR>1 && $2==s {print $4; exit}' "$SAMPLES"; }

# role_of SAMPLE -> lymph | tumor | normal
role_of () { awk -F'\t' -v s="$1" 'NR>1 && $2==s {print $3; exit}' "$SAMPLES"; }

# samples_with_role ROLE -> samples of that role for the current patient list
samples_with_role () {
  local pats=" $(patient_list) "
  awk -F'\t' -v r="$1" -v pats="$pats" 'NR>1 && $3==r && index(pats, " "$1" ") {printf "%s ", $2}' "$SAMPLES"
}

# all_samples -> every sample of the current patient list
all_samples () {
  local pats=" $(patient_list) "
  awk -F'\t' -v pats="$pats" 'NR>1 && index(pats, " "$1" ") {printf "%s ", $2}' "$SAMPLES"
}

# Median target coverage from a Picard HsMetrics file.
hs_median () {
  awk -F'\t' '/^BAIT_SET/{for(i=1;i<=NF;i++) h[$i]=i; getline; print $h["MEDIAN_TARGET_COVERAGE"]; exit}' "$1"
}

PY=${PY:-python3}

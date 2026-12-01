#!/usr/bin/env bash
# =============================================================================
# End-to-end check of the Python steps (40 -> 50 -> 60 -> 70) on synthetic data.
# Needs only the conda environment; no reference genome, no downloads.
#   bash tests/run_toy.sh            # ~1 min
# Expected: T01 POS under both models, T03-T12 NEG, all decoys rejected.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
T=${TOY_DIR:-${TMPDIR:-/tmp}/sdfmrd_toy}
rm -rf "$T"
python3 tests/make_toy_data.py "$T"
W=$T; S=$T/samples.tsv

echo "== 40 select sites (Lazare rules)"
python3 bin/40_select_sites.py --work "$W" --samples "$S" --min-dp 50 --min-vaf 0.05 \
  --germline-vaf 0.2 --ch-min-alt 2 --ch-min-vaf 0.005 --drop-sex-chrom 1 --consequence-set coding

echo "== 50 count lymph (full depth)"
python3 bin/50_count_lymph.py --work "$W" --samples "$S" --min-bq 30 --min-mq 30

echo "== 60 call MRD: bem"
python3 bin/60_call_mrd.py --work "$W" --samples "$S" --results "$T/results_bem" --model bem \
  --k 2.5 --indel-cutoff 0.001 --min-background 10 --bg-germline-vaf 0.2 --clinical "$T/clinical.tsv"

echo "== 50 + 60 again with Earland settings (3 downsampled replicates, loo_mean)"
python3 bin/50_count_lymph.py --work "$W" --samples "$S" --min-bq 20 --min-mq 20 --reps 3 --ds-scale 0.9 --force
python3 bin/60_call_mrd.py --work "$W" --samples "$S" --results "$T/results_loo" --model loo_mean \
  --indel-cutoff 0 --min-background 1 --bg-germline-vaf 1.01 --min-detected 1 --clinical "$T/clinical.tsv"

echo "== 70 plots"
python3 bin/70_plots.py --work "$W" --results "$T/results_bem" --show T01 T02 T05

echo "== checks"
python3 - "$T" <<'EOF'
import csv, sys, pathlib
t = pathlib.Path(sys.argv[1])
def rows(p): return list(csv.DictReader(open(p), delimiter="\t"))
funnel = rows(t / "sites" / "funnel.tsv")
assert all(r["after_consequence"] in ("3", "4") for r in funnel), funnel
for model in ("bem", "loo"):
    calls = {r["patient"]: r for r in rows(t / f"results_{model}" / "mrd" / "patient_calls.tsv")}
    assert calls["T01"]["call"] == "POS", (model, calls["T01"])
    neg = [p for p in calls if p not in ("T01", "T02") and calls[p]["call"] == "NEG"]
    print(f"{model}: T01 POS; {len(neg)}/10 noise-only patients NEG; T02 {calls['T02']['call']}")
    if model == "bem":
        assert len(neg) == 10, calls
var = rows(t / "results_bem" / "mrd" / "variant_calls.tsv")
t05 = [r for r in var if r["patient"] == "T05"][0]
assert int(t05["bg_excluded_germline"]) == 1, t05
dele = [r for r in var if r["patient"] == "T01" and len(r["ref"]) > 1][0]
assert dele["detected"] == "1" and dele["model"].startswith("indel_fixed"), dele
assert (t / "results_bem" / "figures" / "fig4_patient_calls.pdf").exists()
print("All toy checks passed.")
EOF

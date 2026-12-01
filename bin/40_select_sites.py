#!/usr/bin/env python3
"""Select the tumor-informed tracking sites for each patient.

Every Mutect2 candidate passes through the gates below in order. A candidate
is labelled with the first gate it fails, so the funnel shows exactly what
each rule removed.

  mutect2_filter  FILTER is not PASS (weak evidence, strand bias, germline,
                  panel_of_normals, normal_artifact, ...)
  sex_chrom       chrX/chrY/chrM (only if --drop-sex-chrom)
  low_depth       tumor depth below --min-dp
  low_vaf         tumor VAF below --min-vaf
  germline        matched normal VAF >= --germline-vaf
  CH_blood        matched normal alt reads >= --ch-min-alt or VAF >= --ch-min-vaf
  consequence     not in the requested consequence set
  somatic         passed every gate -> tracking site

Why the normal matters: clonal hematopoiesis (CH) mutations live in blood
cells. Tumor tissue contains infiltrating leukocytes and post-operative lymph
is full of them, so a CH variant shows up in both. If it enters the tracking
list it will be "detected" in lymph and create a false MRD-positive call.
Filtering by gene name does not work because TP53, ATM, KRAS and others are
both CH genes and head and neck cancer drivers. Only read evidence in the
matched blood separates the two.

Inputs : <work>/calls/<patient>.all_calls.tsv (bin/30_call_somatic.sh)
Outputs: <work>/sites/<patient>.classified.tsv  every candidate + decision
         <work>/sites/<patient>.sites.tsv       tracking sites
         <work>/sites/union_sites.tsv           all patients' sites, deduplicated
         <work>/sites/funnel.tsv                candidates left after each gate
"""
import argparse
import pathlib
import re
import sys
from collections import Counter

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from mrdlib import SampleSheet, read_tsv, write_tsv  # noqa: E402

GATES = ["mutect2_filter", "sex_chrom", "low_depth", "low_vaf", "germline", "CH_blood", "consequence"]
# bcftools csq consequence terms
NONSYN = {"missense", "stop_gained", "stop_lost", "start_lost", "frameshift",
          "inframe_insertion", "inframe_deletion", "inframe_altering", "splice_donor", "splice_acceptor"}
CODING_KEYS = ("missense", "synonymous", "stop_gained", "stop_lost", "start_lost", "frameshift", "inframe", "splice")
CH_GENES = {"DNMT3A", "TET2", "ASXL1", "PPM1D", "JAK2", "TP53", "SF3B1", "SRSF2", "U2AF1", "ZRSR2", "CBL",
            "GNB1", "GNAS", "BRCC3", "IDH1", "IDH2", "KRAS", "NRAS", "STAG2", "CHEK2", "ATM", "RAD21",
            "BCOR", "BCORL1", "CUX1", "KMT2D", "PHF6", "RUNX1", "SH2B3", "MYD88", "CALR", "MPL"}
COLS = ["patient", "chrom", "pos", "ref", "alt", "gene", "consequence", "aa_change", "tumor_alt", "tumor_dp",
        "tumor_vaf", "normal_alt", "normal_dp", "normal_vaf", "filter", "decision", "note", "aa_all"]


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return 0.0


def annotate(r):
    """Pick one display annotation from BCSQ; keep all transcripts in aa_all.

    BCSQ has one entry per transcript: consequence|gene|transcript|biotype|strand|aa|dna.
    The same variant can have different amino-acid numbers on different
    transcripts (bcftools and VEP often choose different ones), so aa_all keeps
    gene:position for every transcript for matching against published lists.
    """
    ents = [e.split("|") for e in r["csq"].split(",") if e not in (".", "") and "|" in e]
    named = [e for e in ents if len(e) > 1 and not e[1].startswith("ENSG")] or ents
    coding = [e for e in named if any(k in e[0] for k in CODING_KEYS)]
    csq = (coding or named or [["."]])[0]
    r["gene"] = csq[1] if len(csq) > 1 else ""
    r["consequence"] = csq[0].lstrip("@*") if csq[0] not in (".", "") else "non_coding"
    aa = csq[5] if len(csq) > 5 else ""
    if len(aa) > 30:  # frameshifts print the whole new peptide; keep the start
        aa = ">".join(p[:8] + "..." if len(p) > 8 else p for p in aa.split(">"))
    r["aa_change"] = aa
    r["aa_all"] = ";".join(f"{e[1]}:{m.group(1)}" for e in ents if len(e) > 5
                           for m in [re.match(r"(\d+)", e[5])] if m)


def in_set(consequence, mode):
    terms = consequence.split("&")
    if mode == "nonsynonymous":
        return any(t in NONSYN for t in terms)
    return any(k in consequence for k in CODING_KEYS)


def judge(r, a):
    t_alt, t_dp, n_alt, n_dp = (num(r[k]) for k in ("tumor_alt", "tumor_dp", "normal_alt", "normal_dp"))
    t_vaf = t_alt / t_dp if t_dp else 0.0
    n_vaf = n_alt / n_dp if n_dp else 0.0
    r.update(tumor_vaf=round(t_vaf, 5), normal_vaf=round(n_vaf, 5))
    annotate(r)
    below = (lambda x, t: x <= t) if a.threshold_rule == "gt" else (lambda x, t: x < t)
    if r["filter"] != "PASS":
        return "mutect2_filter", r["filter"]
    if a.drop_sex_chrom and r["chrom"] in ("chrX", "chrY", "chrM"):
        return "sex_chrom", ""
    if below(t_dp, a.min_dp):
        return "low_depth", f"DP={t_dp:.0f}"
    if below(t_vaf, a.min_vaf):
        return "low_vaf", f"VAF={t_vaf:.3f}"
    if n_vaf >= a.germline_vaf:
        return "germline", f"normal VAF={n_vaf:.2f}"
    if n_alt >= a.ch_min_alt or n_vaf >= a.ch_min_vaf:
        tag = "CH gene" if r["gene"] in CH_GENES else "not a typical CH gene"
        return "CH_blood", f"{tag}; normal alt={n_alt:.0f}"
    if not in_set(r["consequence"], a.consequence_set):
        return "consequence", r["consequence"]
    return "somatic", "CH gene, normal clean: kept" if r["gene"] in CH_GENES else ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--patients", nargs="*")
    ap.add_argument("--threshold-rule", choices=["ge", "gt"], default="ge")
    ap.add_argument("--min-dp", type=float, default=50)
    ap.add_argument("--min-vaf", type=float, default=0.05)
    ap.add_argument("--germline-vaf", type=float, default=0.20)
    ap.add_argument("--ch-min-alt", type=float, default=2)
    ap.add_argument("--ch-min-vaf", type=float, default=0.005)
    ap.add_argument("--drop-sex-chrom", type=int, default=1)
    ap.add_argument("--consequence-set", choices=["coding", "nonsynonymous"], default="coding")
    a = ap.parse_args()

    work = pathlib.Path(a.work)
    sheet = SampleSheet(a.samples, a.patients)
    out = work / "sites"
    funnel, union = [], {}
    for P in sheet.patients:
        f = work / "calls" / f"{P}.all_calls.tsv"
        if not f.exists():
            print(f"{P}: no {f.name}, skipped")
            continue
        rows = read_tsv(f)
        cnt = Counter()
        for r in rows:
            r["patient"] = P
            r["decision"], r["note"] = judge(r, a)
            cnt[r["decision"]] += 1
        som = [r for r in rows if r["decision"] == "somatic"]
        write_tsv(out / f"{P}.classified.tsv", rows, COLS)
        write_tsv(out / f"{P}.sites.tsv", som, COLS)
        for r in som:
            union.setdefault((r["chrom"], int(r["pos"]), r["ref"], r["alt"]), r["gene"])
        left = [len(rows)]
        for g in GATES:
            left.append(left[-1] - cnt[g])
        funnel.append(dict(patient=P, candidates=len(rows), **{f"after_{g}": n for g, n in zip(GATES, left[1:])}))
        print(f"{P}: {len(rows)} candidates -> {cnt['somatic']} tracking sites; removed "
              + ", ".join(f"{g}={cnt[g]}" for g in GATES))
    if not funnel:
        sys.exit("No patient had calls. Run bin/30_call_somatic.sh first.")
    write_tsv(out / "funnel.tsv", funnel)
    order = {f"chr{c}": i for i, c in enumerate(list(range(1, 23)) + ["X", "Y", "M"])}
    rows = [dict(chrom=c, pos=p, ref=r, alt=al, gene=g)
            for (c, p, r, al), g in sorted(union.items(), key=lambda kv: (order.get(kv[0][0], 99), kv[0][1]))]
    write_tsv(out / "union_sites.tsv", rows, ["chrom", "pos", "ref", "alt", "gene"])
    print(f"{len(rows)} unique sites across {len(funnel)} patients -> {out}")


if __name__ == "__main__":
    main()

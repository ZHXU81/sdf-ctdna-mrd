#!/usr/bin/env python3
"""Per-site background correction and the patient-level MRD call.

For patient P and each of P's tracking sites s:
  1. P's lymph VAF at s (replicates pooled as mean alt / mean depth).
  2. Background = the same site and allele in every OTHER patient's lymph.
     A background sample is dropped if that patient's tumor also carries s
     (it is in their tracking list), or if its VAF >= --bg-germline-vaf
     (a germline variant in that person, not noise).
  3. Cutoff from the background, by --model:
       bem       Lazare et al. 2026. Weibull fit to non-zero background with
                 zero-corrected 75th percentile, normal fit when there are
                 fewer than 6 non-zero values, fixed --indel-cutoff for indels.
       loo_mean  Earland et al. 2024. Mean background VAF ("base-specific
                 error rate" from leave-one-patient-out lymph).
  4. Site detected if alt reads > 0 and VAF > cutoff. Detected sites keep
     their VAF; the rest count as 0.

Patient level (both metrics are always reported):
  Nt       number of tracking sites
  Dm       median target coverage of the lymph sample (HsMetrics)
  mVAF     mean background-corrected VAF over the Nt sites
  C        k / (Nt x Dm); roughly "more than k mutant molecules in total"
  call_mvaf   POS if mVAF > C              (Lazare rule)
  call_count  POS if n_detected >= --min-detected   (Earland rule)
  call        the rule that belongs to --model

Outputs (<results>/mrd/): variant_calls.tsv, patient_calls.tsv, background_vaf.tsv
"""
import argparse
import pathlib
import statistics
import sys
from collections import defaultdict

import numpy as np
from scipy.stats import binomtest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from mrdlib import (SampleSheet, bem_cutoff, loo_mean_cutoff, read_tsv, site_key,  # noqa: E402
                    target_coverage, write_tsv)


def pooled_counts(work):
    """{sample: {site: (mean_alt, mean_depth)}} over replicates."""
    acc = defaultdict(lambda: defaultdict(lambda: [0.0, 0.0, 0]))
    files = sorted((work / "counts").glob("*.counts.tsv"))
    if not files:
        sys.exit("No count files. Run bin/50_count_lymph.py first.")
    for f in files:
        for r in read_tsv(f):
            x = acc[r["sample"]][site_key(r)]
            x[0] += float(r["alt_reads"]); x[1] += float(r["depth"]); x[2] += 1
    return {s: {k: (v[0] / v[2], v[1] / v[2]) for k, v in d.items()} for s, d in acc.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--results", required=True)
    ap.add_argument("--patients", nargs="*")
    ap.add_argument("--model", choices=["bem", "loo_mean"], default="bem")
    ap.add_argument("--k", type=float, default=2.5)
    ap.add_argument("--indel-cutoff", type=float, default=0.001, help="0 = use the model for indels too")
    ap.add_argument("--min-background", type=int, default=10)
    ap.add_argument("--bg-germline-vaf", type=float, default=0.20)
    ap.add_argument("--min-detected", type=int, default=1)
    ap.add_argument("--clinical", default="", help="optional TSV with columns patient, recurred")
    a = ap.parse_args()

    work, out = pathlib.Path(a.work), pathlib.Path(a.results) / "mrd"
    sheet = SampleSheet(a.samples, a.patients)
    counts = pooled_counts(work)
    clinical = {r["patient"]: r for r in read_tsv(a.clinical)} if a.clinical and pathlib.Path(a.clinical).exists() else {}

    sites, carriers = {}, defaultdict(set)
    for P in sheet.all_patients:
        f = work / "sites" / f"{P}.sites.tsv"
        if f.exists():
            sites[P] = read_tsv(f)
            for r in sites[P]:
                carriers[site_key(r)].add(P)

    var_rows, pat_rows, bg_rows = [], [], []
    for P in sheet.patients:
        L = sheet.sample(P, "lymph")
        if P not in sites or L not in counts:
            print(f"{P}: missing {'sites' if P not in sites else 'lymph counts'}, skipped")
            continue
        Dm = target_coverage(work, L)
        dm_source = "HsMetrics"
        if not Dm:
            deps = [counts[L].get(site_key(r), (0, 0))[1] for r in sites[P]]
            Dm, dm_source = (statistics.median(deps) if deps else 0.0), "site_depth"
        kept_vafs = []
        for r in sites[P]:
            k = site_key(r)
            alt, dep = counts[L].get(k, (0.0, 0.0))
            vaf = alt / dep if dep else 0.0
            bg, bg_alt, bg_dep, n_carrier, n_germ = [], 0.0, 0.0, 0, 0
            for q, qc in counts.items():
                qp = sheet.patient_of(q)
                if q == L or qp == P or k not in qc:
                    continue
                if qp in carriers[k]:
                    n_carrier += 1
                    continue
                b_alt, b_dep = qc[k]
                if b_dep == 0:
                    continue
                bv = b_alt / b_dep
                if bv >= a.bg_germline_vaf:
                    n_germ += 1
                    continue
                bg.append(bv); bg_alt += b_alt; bg_dep += b_dep
                bg_rows.append(dict(patient=P, chrom=k[0], pos=k[1], ref=k[2], alt=k[3], bg_sample=q,
                                    alt_reads=round(b_alt, 2), depth=round(b_dep, 1), vaf=f"{bv:.3e}"))
            snv = len(k[2]) == len(k[3]) == 1
            if not snv and a.indel_cutoff > 0:
                cut, model = a.indel_cutoff, f"indel_fixed({a.indel_cutoff:g})"
            elif len(bg) < a.min_background:
                cut, model = float("inf"), f"too_few_background({len(bg)})"
            elif a.model == "bem":
                cut, model = bem_cutoff(bg, a.min_background)
            else:
                cut, model = loo_mean_cutoff(bg)
            detected = alt > 0 and vaf > cut
            kept = vaf if detected else 0.0
            kept_vafs.append(kept)
            p_err = (bg_alt + 1) / (bg_dep + 2)  # pseudocount: an all-zero background is not a zero error rate
            pval = binomtest(round(alt), round(dep), p_err, alternative="greater").pvalue if round(dep) else 1.0
            var_rows.append(dict(patient=P, lymph_sample=L, chrom=k[0], pos=k[1], ref=k[2], alt=k[3],
                                 gene=r.get("gene", ""), aa_change=r.get("aa_change", ""),
                                 tumor_vaf=r.get("tumor_vaf", ""), lymph_alt=round(alt, 2), lymph_depth=round(dep, 1),
                                 lymph_vaf=f"{vaf:.3e}", n_background=len(bg),
                                 bg_nonzero=int(np.sum(np.asarray(bg) > 0)),
                                 bg_mean_vaf=f"{np.mean(bg):.3e}" if bg else "NA",
                                 bg_excluded_carrier=n_carrier, bg_excluded_germline=n_germ,
                                 model=model, cutoff=f"{cut:.3e}", vaf_corrected=f"{kept:.3e}",
                                 binom_p=f"{pval:.3g}", detected=int(detected)))
        Nt = len(kept_vafs)
        n_det = sum(v > 0 for v in kept_vafs)
        mvaf = float(np.mean(kept_vafs)) if kept_vafs else 0.0
        C = a.k / (Nt * Dm) if Nt and Dm else float("inf")
        call_mvaf = "POS" if mvaf > C else "NEG"
        call_count = "POS" if n_det >= a.min_detected and Nt else "NEG"
        det = [v for v in kept_vafs if v > 0]
        pat_rows.append(dict(patient=P, lymph_sample=L, Nt=Nt, Dm=round(Dm), Dm_source=dm_source,
                             n_detected=n_det, median_detected_vaf=f"{statistics.median(det):.3e}" if det else "0",
                             mVAF=f"{mvaf:.3e}", C=f"{C:.3e}", call_mvaf=call_mvaf, call_count=call_count,
                             call=call_mvaf if a.model == "bem" else call_count, model=a.model,
                             recurred=clinical.get(P, {}).get("recurred", "NA")))
        print(f"{P}: Nt={Nt} Dm={Dm:.0f} detected={n_det} mVAF={mvaf:.2e} C={C:.2e} "
              f"-> {pat_rows[-1]['call']} ({a.model})")

    if not pat_rows:
        sys.exit("No patient could be called.")
    write_tsv(out / "variant_calls.tsv", var_rows)
    write_tsv(out / "patient_calls.tsv", pat_rows)
    write_tsv(out / "background_vaf.tsv", bg_rows,
              ["patient", "chrom", "pos", "ref", "alt", "bg_sample", "alt_reads", "depth", "vaf"])
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Count ref/alt reads at every tracking site in one or more lymph samples.

Each lymph sample is counted at the union of all patients' sites, not only
its own. The counts at other patients' sites are the background that
bin/60_call_mrd.py uses to estimate the per-site error rate.

BAM lookup order: <work>/bam/<sample>.bam, then <work>/bg/<sample>.bam
(region-only BAMs from bin/51_fetch_remote_background.sh).

Downsampling (Earland et al. 2024): with --reps N > 0, every sample is
thinned to a common depth N times with seeds 1..N. Target depth =
min(mean target coverage over all lymph samples with HsMetrics) x --ds-scale.
Reads are kept by a hash of (seed, read name), so mates stay together and
reruns give identical counts. With --reps 0 the full depth is used
(Lazare et al. 2026).

Output: <work>/counts/<sample>.counts.tsv
"""
import argparse
import pathlib
import sys

import pysam

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from mrdlib import SampleSheet, count_allele, read_tsv, target_coverage, write_tsv  # noqa: E402


def find_bam(work, s):
    for d in ("bam", "bg"):
        p = work / d / f"{s}.bam"
        if p.exists() and (pathlib.Path(str(p) + ".bai").exists() or p.with_suffix(".bai").exists()):
            return p
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--sample", nargs="*", help="lymph samples to count (default: every lymph sample in the sheet)")
    ap.add_argument("--min-bq", type=int, default=30)
    ap.add_argument("--min-mq", type=int, default=30)
    ap.add_argument("--reps", type=int, default=0)
    ap.add_argument("--ds-scale", type=float, default=1.0)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()

    work = pathlib.Path(a.work)
    sheet = SampleSheet(a.samples)
    sites = read_tsv(work / "sites" / "union_sites.tsv")
    if not sites:
        sys.exit("union_sites.tsv is empty. Run bin/40_select_sites.py first.")
    lymph_all = sheet.samples("lymph", all_patients=True)
    todo = a.sample or lymph_all

    target = None
    if a.reps > 0:
        covs = {s: target_coverage(work, s, "MEAN_TARGET_COVERAGE") for s in lymph_all}
        covs = {s: c for s, c in covs.items() if c}
        if not covs:
            sys.exit("Downsampling needs HsMetrics for the lymph samples (run bin/10_prepare_sample.sh).")
        target = min(covs.values()) * a.ds_scale
        print(f"Downsampling target {target:.0f}x = {min(covs.values()):.0f}x (shallowest of {len(covs)}) x {a.ds_scale}")

    for s in todo:
        out = work / "counts" / f"{s}.counts.tsv"
        if out.exists() and not a.force:
            print(f"{s}: counts exist")
            continue
        bam_path = find_bam(work, s)
        if bam_path is None:
            print(f"{s}: no indexed BAM in bam/ or bg/, skipped")
            continue
        reps, frac = [(0, 1.0)], 1.0
        if a.reps > 0:
            cov = target_coverage(work, s, "MEAN_TARGET_COVERAGE")
            frac = min(1.0, target / cov) if cov else 1.0
            if not cov:
                print(f"{s}: no HsMetrics, counted at full depth")
            reps = [(seed, frac) for seed in range(1, a.reps + 1)]
        bam = pysam.AlignmentFile(str(bam_path))
        contigs = set(bam.references)
        rows = []
        for seed, fr in reps:
            for r in sites:
                c, p = r["chrom"], int(r["pos"])
                alt_n, dep = count_allele(bam, c, p, r["ref"], r["alt"], a.min_bq, a.min_mq, fr, seed) \
                    if c in contigs else (0, 0)
                rows.append(dict(sample=s, patient=sheet.patient_of(s), rep=seed, fraction=round(fr, 5),
                                 chrom=c, pos=p, ref=r["ref"], alt=r["alt"], alt_reads=alt_n, depth=dep))
        write_tsv(out, rows)
        print(f"{s}: {len(sites)} sites x {len(reps)} rep(s), fraction kept {frac:.3f} -> {out.name}")


if __name__ == "__main__":
    main()

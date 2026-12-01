"""Shared helpers for the SDF ctDNA MRD pipeline.

Everything that more than one step needs lives here: TSV I/O, the sample
sheet, Picard HsMetrics parsing, allele counting with optional
downsampling, and the two per-site background error models.
"""
import csv
import pathlib
import zlib

import numpy as np
from scipy import stats

ROLES = ("lymph", "tumor", "normal")


# --------------------------------------------------------------------------- I/O
def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, rows, fields=None):
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows and not fields:
        path.write_text("", encoding="utf-8")
        return
    fields = fields or list(rows[0])
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def site_key(r):
    """(chrom, pos, ref, alt) from any row that has those columns."""
    return (r["chrom"], int(r["pos"]), r["ref"], r["alt"])


# --------------------------------------------------------------------------- sample sheet
class SampleSheet:
    """Long-format sheet: patient, sample, role (lymph|tumor|normal), source."""

    def __init__(self, path, patients=None):
        rows = read_tsv(path)
        missing = {"patient", "sample", "role", "source"} - set(rows[0] if rows else {})
        if missing:
            raise SystemExit(f"{path}: missing columns {sorted(missing)}")
        bad = [r["role"] for r in rows if r["role"] not in ROLES]
        if bad:
            raise SystemExit(f"{path}: unknown role(s) {sorted(set(bad))}; use {ROLES}")
        self.rows = rows
        self.all_patients = list(dict.fromkeys(r["patient"] for r in rows))
        self.patients = [p for p in self.all_patients if not patients or p in patients]

    def sample(self, patient, role):
        for r in self.rows:
            if r["patient"] == patient and r["role"] == role:
                return r["sample"]
        return None

    def samples(self, role, all_patients=False):
        keep = set(self.all_patients if all_patients else self.patients)
        return [r["sample"] for r in self.rows if r["role"] == role and r["patient"] in keep]

    def patient_of(self, sample):
        for r in self.rows:
            if r["sample"] == sample:
                return r["patient"]
        return None


# --------------------------------------------------------------------------- QC
def hs_metrics(path):
    """Return the first metrics row of a Picard CollectHsMetrics file as a dict."""
    lines = [l.rstrip("\n") for l in open(path, encoding="utf-8") if l.strip()]
    i = next(k for k, l in enumerate(lines) if l.startswith("## METRICS CLASS"))
    return dict(zip(lines[i + 1].split("\t"), lines[i + 2].split("\t")))


def target_coverage(work, sample, stat="MEDIAN_TARGET_COVERAGE"):
    f = pathlib.Path(work) / "qc" / f"{sample}.hs.txt"
    if not f.exists():
        return None
    return float(hs_metrics(f)[stat])


# --------------------------------------------------------------------------- counting
def keep_read(qname, seed, frac):
    """Deterministic read-pair subsampling: both mates share the decision."""
    if frac >= 1:
        return True
    return zlib.crc32(f"{seed}:{qname}".encode()) / 0xFFFFFFFF < frac


# unmapped | secondary | QC fail | duplicate | supplementary
SKIP_FLAGS = 0x4 | 0x100 | 0x200 | 0x400 | 0x800


def count_allele(bam, chrom, pos, ref, alt, min_bq=30, min_mq=30, frac=1.0, seed=0):
    """Count (alt_reads, depth) at a VCF-style site (1-based pos).

    SNVs: base counts at the position with base quality >= min_bq.
    Indels: reads whose pileup indel length at the anchor base equals
    len(alt) - len(ref). Base quality is not applied to indels.
    """
    def ok(r):
        return (r.mapping_quality >= min_mq and not (r.flag & SKIP_FLAGS)
                and keep_read(r.query_name, seed, frac))

    if len(ref) == len(alt) == 1:
        acgt = bam.count_coverage(chrom, pos - 1, pos, quality_threshold=min_bq, read_callback=ok)
        depth = int(sum(x[0] for x in acgt))
        if alt not in "ACGT":
            return 0, depth
        return int(acgt["ACGT".index(alt)][0]), depth
    want = len(alt) - len(ref)
    alt_n = depth = 0
    for col in bam.pileup(chrom, pos - 1, pos, truncate=True, min_mapping_quality=min_mq,
                          min_base_quality=0, stepper="nofilter", max_depth=10_000_000):
        for pr in col.pileups:
            if not ok(pr.alignment):
                continue
            depth += 1
            if pr.indel == want:
                alt_n += 1
    return alt_n, depth


# --------------------------------------------------------------------------- error models
def bem_cutoff(bg, min_bg=10, quantile=0.75, min_nonzero=6):
    """Per-site background error model used by Lazare et al. 2026.

    bg: background VAFs from other patients' lymph at the same site and allele.
    If there are at least `min_nonzero` non-zero values, fit a Weibull
    (location fixed at 0) to the non-zero values and take the zero-corrected
    quantile q = (quantile - p0) / (1 - p0), where p0 is the fraction of
    zeros. If p0 >= quantile the cutoff is 0. With fewer non-zero values,
    fit a normal distribution to all values and take its `quantile`.
    Fewer than `min_bg` background samples gives an infinite cutoff (site
    cannot be called).
    """
    bg = np.asarray(bg, float)
    if len(bg) < min_bg:
        return float("inf"), "too_few_background"
    nz = bg[bg > 0]
    p0 = 1 - len(nz) / len(bg)
    if len(nz) >= min_nonzero:
        q = (quantile - p0) / (1 - p0)
        if q <= 0:
            return 0.0, f"weibull(p0={p0:.2f}>={quantile})"
        c, _, scale = stats.weibull_min.fit(nz, floc=0)
        return float(stats.weibull_min.ppf(q, c, loc=0, scale=scale)), f"weibull(p0={p0:.2f},q={q:.2f})"
    mu, sd = stats.norm.fit(bg)
    return float(max(0.0, stats.norm.ppf(quantile, mu, max(sd, 1e-12)))), f"normal(nonzero={len(nz)})"


def loo_mean_cutoff(bg):
    """Per-site background used by Earland et al. 2024: the mean background VAF."""
    if not len(bg):
        return 0.0, "loo_mean(n=0)"
    return float(np.mean(bg)), f"loo_mean(n={len(bg)})"

#!/usr/bin/env python3
"""Standard figures from the pipeline tables. Each figure is written as PNG
(300 dpi) and PDF (vector, TrueType fonts). A figure whose input table is
missing is skipped with a message.

  fig1_filter_funnel        candidates left after each selection gate
  fig2_tumor_vs_normal_vaf  germline vs CH vs somatic in one scatter
  fig3_site_signal          per site: patient lymph VAF, background, cutoff
  fig4_patient_calls        mVAF against the depth-adjusted cutoff C
"""
import argparse
import math
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from mrdlib import read_tsv  # noqa: E402

plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.spines.top": False,
                     "axes.spines.right": False})
FLOOR = 1e-5  # where zero VAFs are drawn on log axes


def save(fig, out, name):
    out.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out / f"{name}.png", dpi=300)
    fig.savefig(out / f"{name}.pdf")
    plt.close(fig)
    print(f"  {name}")


def fig_funnel(work, out):
    f = work / "sites" / "funnel.tsv"
    if not f.exists():
        return print("  skip fig1: no sites/funnel.tsv")
    rows = read_tsv(f)
    cols = [c for c in rows[0] if c == "candidates" or c.startswith("after_")]
    M = np.array([[float(r[c]) for c in cols] for r in rows])
    labels = ["Mutect2\ncandidates", "PASS", "Chromosome", "Tumor\ndepth", "Tumor\nVAF", "Not\ngermline",
              "Not CH", "Consequence\n= tracked"]
    fig, ax = plt.subplots(figsize=(6.5, 2.8))
    ax.boxplot([np.maximum(M[:, j], 0.8) for j in range(M.shape[1])], positions=range(M.shape[1]),
               widths=0.55, showfliers=False, medianprops=dict(color="#B71C1C"))
    rng = np.random.default_rng(0)
    for j in range(M.shape[1]):
        ax.scatter(j + rng.uniform(-0.18, 0.18, len(M)), np.maximum(M[:, j], 0.8), s=5, c="#546E7A", lw=0, alpha=0.7)
        ax.text(j, np.median(M[:, j]) * 1.3, f"{np.median(M[:, j]):.0f}", ha="center", color="#B71C1C")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(labels[:len(cols)])
    ax.set_yscale("log")
    ax.set_ylabel("Variants remaining per patient")
    ax.set_title(f"Tumor variant selection (n = {len(rows)} patients; red = median)")
    save(fig, out, "fig1_filter_funnel")


def fig_tumor_normal(work, out):
    files = sorted((work / "sites").glob("*.classified.tsv"))
    if not files:
        return print("  skip fig2: no classified tables")
    pts = [(float(r["tumor_vaf"]), float(r["normal_vaf"]), r["decision"]) for f in files for r in read_tsv(f)]
    col = {"somatic": "#C62828", "germline": "#1565C0", "CH_blood": "#EF6C00"}
    fig, ax = plt.subplots(figsize=(3.6, 3.3))
    for d, c in list(col.items()) + [("other", "#BDBDBD")]:
        sel = [(t, n) for t, n, dd in pts if (dd == d if d != "other" else dd not in col)]
        if sel:
            ax.scatter([max(t, 1e-3) for t, _ in sel], [max(n, 1e-4) for _, n in sel], s=6, c=c, lw=0,
                       alpha=0.7, label=f"{d} ({len(sel)})", zorder=1 if d == "other" else 3)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Tumor VAF"); ax.set_ylabel("Matched normal VAF (0 drawn at 1e-4)")
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    ax.set_title("Germline, CH and somatic candidates")
    save(fig, out, "fig2_tumor_vs_normal_vaf")


def fig_sites(res, out, show):
    fv, fb = res / "mrd" / "variant_calls.tsv", res / "mrd" / "background_vaf.tsv"
    if not fv.exists():
        return print("  skip fig3: no mrd/variant_calls.tsv")
    var = read_tsv(fv)
    bg = read_tsv(fb) if fb.exists() else []
    pats = show or list(dict.fromkeys(r["patient"] for r in var))[:6]
    var = [r for r in var if r["patient"] in pats]
    if not var:
        return print("  skip fig3: none of the requested patients has calls")
    fig, ax = plt.subplots(figsize=(max(3.5, 0.22 * len(var) + 1.5), 3.0))
    colors = plt.cm.tab10.colors
    for i, r in enumerate(var):
        key = (r["patient"], r["chrom"], r["pos"], r["alt"])
        b = [max(float(x["vaf"]), FLOOR) for x in bg if (x["patient"], x["chrom"], x["pos"], x["alt"]) == key]
        ax.scatter(np.full(len(b), i) + np.random.default_rng(i).uniform(-0.25, 0.25, len(b)), b, s=3, c="#9E9E9E", lw=0)
        cut = float(r["cutoff"])
        if math.isfinite(cut):
            ax.plot([i - 0.35, i + 0.35], [max(cut, FLOOR)] * 2, c="k", lw=0.8)
        c = colors[pats.index(r["patient"]) % 10]
        det = r["detected"] == "1"
        ax.scatter(i, max(float(r["lymph_vaf"]), FLOOR), s=22, facecolor=c if det else "white", edgecolor=c, lw=1, zorder=3)
    ax.set_xticks(range(len(var)))
    ax.set_xticklabels([f"{r['patient']} {r['gene']}" for r in var], rotation=90, fontsize=5)
    ax.set_yscale("log"); ax.set_ylim(FLOOR / 2, None)
    ax.set_ylabel(f"Lymph VAF (0 and cutoffs < {FLOOR:g} drawn at {FLOOR:g})")
    ax.set_title("Filled = detected, open = not detected\ngrey = other patients' lymph, line = cutoff")
    save(fig, out, "fig3_site_signal")


def fig_patients(res, out):
    f = res / "mrd" / "patient_calls.tsv"
    if not f.exists():
        return print("  skip fig4: no mrd/patient_calls.tsv")
    rows = [r for r in read_tsv(f) if math.isfinite(float(r["C"]))]
    if not rows:
        return print("  skip fig4: no finite cutoffs")
    fig, ax = plt.subplots(figsize=(3.4, 3.2))
    groups = {"1": ("recurred", "#C62828"), "0": ("no recurrence", "#757575")}
    for key, (label, c) in list(groups.items()) + [(None, ("unknown", "#1565C0"))]:
        sel = [r for r in rows if (r.get("recurred") == key if key else r.get("recurred") not in groups)]
        if sel:
            ax.scatter([float(r["C"]) for r in sel], [max(float(r["mVAF"]), FLOOR) for r in sel],
                       s=14, c=c, lw=0, alpha=0.75, label=f"{label} ({len(sel)})")
    lo = min(float(r["C"]) for r in rows) / 3
    hi = max(max(float(r["mVAF"]) for r in rows), max(float(r["C"]) for r in rows)) * 3
    ax.plot([lo, hi], [lo, hi], ls="--", c="k", lw=0.7)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Cutoff C = k / (Nt x Dm)"); ax.set_ylabel(f"mVAF (0 drawn at {FLOOR:g})")
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    ax.set_title("Above the dashed line: mVAF > C (MRD positive)")
    save(fig, out, "fig4_patient_calls")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True)
    ap.add_argument("--results", required=True)
    ap.add_argument("--show", nargs="*", help="patients for fig3 (default: first 6)")
    a = ap.parse_args()
    work, res = pathlib.Path(a.work), pathlib.Path(a.results)
    out = res / "figures"
    print(f"Figures -> {out}")
    fig_funnel(work, out)
    fig_tumor_normal(work, out)
    fig_sites(res, out, a.show)
    fig_patients(res, out)


if __name__ == "__main__":
    main()

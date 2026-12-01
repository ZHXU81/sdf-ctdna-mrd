#!/usr/bin/env python3
"""Build a small synthetic cohort to exercise steps 40-70 without real data.

12 patients, one lymph BAM each (chr1 only, ~1000x at every site).
Each patient has 3 tracking SNVs; patient T01 also has a 2 bp deletion.
  T01: true lymph signal (8 alt reads per 1000 at each SNV, 6 at the deletion)
  T02: signal at one site only, close to the noise
  T03-T12: background noise (0-1 alt reads, mostly 0)
One site of T05 carries a germline-like variant in T06's lymph (VAF ~0.5),
which the background filter must drop.

Each patient also gets a fake Mutect2 table (calls/<patient>.all_calls.tsv)
with decoy rows that the selection step must reject: non-PASS, germline,
CH in blood, low VAF, and an intronic variant.

usage: python3 tests/make_toy_data.py OUTDIR
"""
import pathlib
import random
import sys

import pysam

out = pathlib.Path(sys.argv[1])
for d in ("bam", "qc", "calls", "sites", "counts"):
    (out / d).mkdir(parents=True, exist_ok=True)
rng = random.Random(7)
L, DEPTH = 60, 1000
PATIENTS = [f"T{i:02d}" for i in range(1, 13)]
BASES = "ACGT"

# ---- sites: 3 SNVs per patient, well apart --------------------------------------------
sites = {}
pos = 10_000
for p in PATIENTS:
    sites[p] = []
    for _ in range(3):
        ref = rng.choice(BASES)
        alt = rng.choice([b for b in BASES if b != ref])
        sites[p].append((pos, ref, alt))
        pos += 500
DEL = (pos, "ACG", "A")  # deletion of 2 bp after pos (VCF anchor = pos)
sites["T01"].append(DEL)
SEQ_LEN = pos + 1000

# reference sequence consistent with the chosen REF alleles
seq = [rng.choice(BASES) for _ in range(SEQ_LEN)]
for p in PATIENTS:
    for ps, ref, _ in sites[p]:
        for i, b in enumerate(ref):
            seq[ps - 1 + i] = b


def alt_reads_for(sample_patient, site_owner, site):
    if site == DEL:
        return 6 if sample_patient == "T01" else 0
    if sample_patient == site_owner == "T01":
        return 8
    if sample_patient == site_owner == "T02" and site == sites["T02"][0]:
        return 2
    if sample_patient == "T06" and site == sites["T05"][0]:
        return 500  # germline-like in T06
    return 1 if rng.random() < 0.15 else 0


header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": SEQ_LEN}]}
all_sites = [(o, s) for o in PATIENTS for s in sites[o]]
for p in PATIENTS:
    sample = f"DF{p[1:]}"
    header["RG"] = [{"ID": sample, "SM": sample}]
    reads = []
    n = 0
    for owner, (ps, ref, alt) in all_sites:
        k = alt_reads_for(p, owner, (ps, ref, alt))
        for j in range(DEPTH):
            start = ps - 1 - rng.randint(5, L - 6)
            s = seq[start:start + L]
            a = pysam.AlignedSegment()
            a.query_name = f"r{n}"; n += 1
            a.reference_id, a.reference_start, a.mapping_quality = 0, start, 60
            a.flag = 0
            if j < k and len(ref) == 1:
                s = s.copy(); s[ps - 1 - start] = alt
                a.cigartuples = [(0, L)]
            elif j < k:  # deletion: drop ref[1:] after the anchor base
                d = len(ref) - len(alt)
                left = ps - start  # bases up to and including the anchor
                s = seq[start:start + left] + seq[start + left + d:start + L + d]
                a.cigartuples = [(0, left), (2, d), (0, L - left)]
            else:
                a.cigartuples = [(0, L)]
            a.query_sequence = "".join(s)
            a.query_qualities = pysam.qualitystring_to_array("I" * L)
            a.set_tag("RG", sample)
            reads.append(a)
    reads.sort(key=lambda r: r.reference_start)
    bam = out / "bam" / f"{sample}.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as fh:
        for r in reads:
            fh.write(r)
    pysam.index(str(bam))
    (out / "qc" / f"{sample}.hs.txt").write_text(
        "## htsjdk.samtools.metrics.StringHeader\n\n## METRICS CLASS\tpicard.analysis.directed.HsMetrics\n"
        "BAIT_SET\tMEAN_TARGET_COVERAGE\tMEDIAN_TARGET_COVERAGE\n"
        f"panel\t{DEPTH * rng.uniform(0.9, 1.3):.1f}\t{DEPTH}\n")

# ---- fake Mutect2 exports with decoys -----------------------------------------------------
HDR = "chrom\tpos\tref\talt\tfilter\ttumor_ref\ttumor_alt\ttumor_dp\tnormal_ref\tnormal_alt\tnormal_dp\tcsq\n"
for p in PATIENTS:
    rows = []
    for i, (ps, ref, alt) in enumerate(sites[p]):
        cons = "frameshift" if len(ref) != len(alt) else "missense"
        rows.append(f"chr1\t{ps}\t{ref}\t{alt}\tPASS\t180\t60\t240\t300\t0\t300\t{cons}|GENE{p[1:]}{i}|ENST1|protein_coding|+|{100 + i}A>{100 + i}V|{ps}{ref}>{alt}")
    d = 90_000
    rows += [f"chr1\t{d}\tA\tG\tweak_evidence\t300\t3\t303\t300\t0\t300\tmissense|DECOY|ENST2|protein_coding|+|5A>5V|x",
             f"chr1\t{d + 10}\tA\tG\tPASS\t150\t150\t300\t150\t150\t300\tmissense|GERM|ENST3|protein_coding|+|6A>6V|x",
             f"chr1\t{d + 20}\tA\tG\tPASS\t270\t30\t300\t497\t3\t500\tmissense|DNMT3A|ENST4|protein_coding|+|882R>882H|x",
             f"chr1\t{d + 30}\tA\tG\tPASS\t295\t5\t300\t300\t0\t300\tmissense|LOWVAF|ENST5|protein_coding|+|7A>7V|x",
             f"chr1\t{d + 40}\tA\tG\tPASS\t200\t100\t300\t300\t0\t300\tintron|INTRON|ENST6|protein_coding|+||x"]
    (out / "calls" / f"{p}.all_calls.tsv").write_text(HDR + "\n".join(rows) + "\n")

with open(out / "samples.tsv", "w") as fh:
    fh.write("patient\tsample\trole\tsource\n")
    for p in PATIENTS:
        for role, pre in (("lymph", "DF"), ("tumor", "TM"), ("normal", "WB")):
            fh.write(f"{p}\t{pre}{p[1:]}\t{role}\ttoy\n")
with open(out / "clinical.tsv", "w") as fh:
    fh.write("patient\trecurred\n" + "".join(f"{p}\t{int(p in ('T01', 'T02'))}\n" for p in PATIENTS))
print(f"Toy cohort written to {out}")

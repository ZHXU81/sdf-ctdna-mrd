---
name: sdf-ctdna-mrd
description: Run or adapt the tumor-informed ctDNA MRD pipeline for post-operative surgical drain fluid (lymph) - Mutect2 tumor/normal calling, blood-based CH filtering, per-site background error models (Weibull BEM or leave-one-out mean), patient-level MRD calls - locally or on AWS (ParallelCluster or Batch). Use when someone asks to reproduce Earland 2024 (HPV+ OPSCC, PRJNA1032008) or Lazare 2026 (HPV- HNSCC, PRJNA1290281), or to run drain-fluid or other tumor-informed panel MRD analysis on their own cohort.
---

# SDF ctDNA MRD pipeline

Read `README.md` first, then `docs/METHODS.md` for the algorithms and `docs/STUDIES.md` for how the two presets differ.

## Decide before running

1. **Preset** (`PRESET=`): `lazare2026`, `earland2024`, or `custom` (copy `config/presets/custom.sh`). A preset sets sample sheet, panel, filters, error model and positivity rule.
2. **Input type** per sample (`source` column, see `samples/README.md`): SRA run with aligned reads, BAM, or UMI FASTQ pair. Never run UMI grouping or MarkDuplicates on the SRA data of either study; it already holds consensus reads.
3. **Where to run**: `run_local.sh` on one Linux machine; `aws/parallelcluster/submit_all.sh` (Slurm + FSx); `aws/batch/submit_batch.sh` (container + S3). All call `bin/run_step.sh`.
4. **Background size**: per-site cutoffs need lymph from at least 10 other patients on the same assay. For a few patients, set `REMOTE_BG=1` to stream the rest of a public cohort.

## Commands

```bash
conda activate sdfmrd                       # env/environment.yml
bash tests/run_toy.sh                       # synthetic end-to-end check, no downloads
bash bin/00_get_reference.sh                # once
PRESET=lazare2026 PATIENTS="P165 P114" REMOTE_BG=1 bash run_local.sh
bash run_local.sh calls                     # rerun from a stage: reference panel prepare pon somatic sites background counts calls plots
```

Expected on the two-patient test: P165 POS (mVAF about 4.6e-4), P114 NEG (mVAF 0) in `$WORK/results/mrd/patient_calls.tsv`.

## Rules to keep

- Remove CH using read evidence in the matched blood, never by gene list (TP53, ATM, KRAS are both CH genes and drivers).
- Count every lymph sample at the union of all patients' sites; a patient never serves as their own background.
- Drop background samples that carry the site (their own tracking list) or look germline (VAF ≥ 20%).
- Pool downsampled replicates as mean alt / mean depth, not sums.
- Report both `call_mvaf` and `call_count`; the constant k = 2.5 was inferred for one cohort and must be recalibrated for a new assay.
- Do not commit sequencing data, BAMs or publisher supplementary tables (`.gitignore` covers them).

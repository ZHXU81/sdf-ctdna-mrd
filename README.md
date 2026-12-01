# sdf-ctdna-mrd

Tumor-informed detection of molecular residual disease (MRD) from circulating tumor DNA in post-operative surgical drain fluid (SDF, also called lymph or lymphatic fluid).

The pipeline finds somatic mutations in the resected tumor, removes germline and clonal hematopoiesis (CH) variants using matched blood, counts those mutations in the patient's drain fluid, corrects each site for background noise measured in other patients' drain fluid, and makes a patient-level MRD call.

It merges two independent re-implementations of published head and neck cancer studies into one code base:

| preset | study | cohort | public data |
|---|---|---|---|
| `earland2024` | Earland N, *et al.* Sensitive MRD detection from lymphatic fluid after surgery in HPV-associated oropharyngeal cancer. *Clin Cancer Res* 2024;30:1409-1421. doi:10.1158/1078-0432.CCR-23-1789 | HPV-positive OPSCC, 28 patients with lymph, tumor WES, blood WES | SRA [PRJNA1032008](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1032008) |
| `lazare2026` | Lazare S, *et al.* Postoperative lymph is a proximal source of ctDNA for detection of recurrence in HPV-independent head and neck cancer. *Clin Cancer Res* 2026;32:135-147. | HPV-negative HNSCC, 73 patients with lymph, tumor, blood on a 699-gene panel | SRA [PRJNA1290281](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1290281) |
| `custom` | your own cohort | any hybrid-capture panel with matched tumor, normal and drain fluid | FASTQ, BAM or SRA |

The two studies use the same overall design but different variant filters, error models and positivity rules. A preset switches all of them at once. [docs/STUDIES.md](docs/STUDIES.md) lists every difference.

This code was written independently from the papers' Methods and public data. It is not affiliated with the original authors.

```
tumor  ─┐                                   per-patient
        ├─ Mutect2 paired ─ germline/CH ─── tracking sites ──┐
normal ─┘   + gnomAD + PoN   filter (blood)                  │
                                                             ▼
lymph (all patients) ─ panel BAM ─ count every site ─ per-site background ─ mVAF / detected sites ─ MRD call
                                   in every sample     from other patients
```

## Quick start

### 1. Install (Linux x86_64 or WSL2)

```bash
git clone https://github.com/ZHXU81/sdf-ctdna-mrd.git
cd sdf-ctdna-mrd
mamba env create -f env/environment.yml
conda activate sdfmrd
bash tests/run_toy.sh          # 1-2 min, synthetic data, no downloads
```

`tests/run_toy.sh` builds a 12-patient synthetic cohort and runs site selection, counting, both error models and the figures. It should end with `All toy checks passed.`

### 2. Two-patient test on real data (about 1 day on 8 cores, ~60 GB disk)

```bash
bash bin/00_get_reference.sh                                     # once, ~12 GB
PRESET=lazare2026 PATIENTS="P165 P114" REMOTE_BG=1 bash run_local.sh
```

`REMOTE_BG=1` downloads only the two patients' samples and streams the background regions of the other 71 lymph samples directly from the SRA copy on S3. Expected result in `~/sdfmrd/lazare2026/results/mrd/patient_calls.tsv`: P165 positive (mVAF about 4.6e-4), P114 negative (mVAF 0).

By default intermediate files go to `~/sdfmrd/<preset>/work` and final tables to `~/sdfmrd/<preset>/results`. Set `WORK`, `RESULTS` and `REF_DIR` to move them; all settings are in `config/config.sh`.

### 3. Whole cohort on AWS

| option | when to use | guide |
|---|---|---|
| AWS ParallelCluster (Slurm + FSx for Lustre) | you know HPC clusters; interactive debugging | [docs/AWS.md](docs/AWS.md#option-a-aws-parallelcluster) |
| AWS Batch (container + S3) | unattended or repeated runs, no shared file system | [docs/AWS.md](docs/AWS.md#option-b-aws-batch) |

Both run the same step script (`bin/run_step.sh`), so results do not depend on the platform.

## Run your own data

1. Write a sample sheet (`samples/README.md`): one row per sample with `patient`, `sample`, `role` (lymph, tumor or normal) and `source` (FASTQ pair, BAM or SRA run).
2. Put your capture targets in a BED file.
3. Copy `config/presets/custom.sh`, set `SAMPLES` and `PANEL_BED`, and review the thresholds.
4. `PRESET=custom bash run_local.sh`

Background correction needs drain fluid from at least 10 other patients sequenced with the same assay. With fewer, every site gets an infinite cutoff and no patient can be called positive (see [docs/METHODS.md](docs/METHODS.md#5-background-error-models)).

## Outputs

| file | content |
|---|---|
| `results/mrd/patient_calls.tsv` | per patient: Nt, Dm, detected sites, mVAF, cutoff C, calls under both rules |
| `results/mrd/variant_calls.tsv` | per tracking site: lymph reads, background summary, cutoff, detected or not |
| `results/mrd/background_vaf.tsv` | every background value used |
| `$WORK/sites/<patient>.classified.tsv` | every Mutect2 candidate and the first filter it failed |
| `results/figures/` | funnel, tumor vs normal VAF, per-site signal, patient calls (PNG + PDF) |

Column definitions: [docs/OUTPUTS.md](docs/OUTPUTS.md).

## Documentation

1. [Methods](docs/METHODS.md): variant selection, CH filtering, counting, both error models, the MRD call.
2. [The two studies](docs/STUDIES.md): differences between presets and what was reproduced.
3. [Running on AWS](docs/AWS.md): ParallelCluster and Batch, storage, cost.
4. [Output files](docs/OUTPUTS.md)
5. [Troubleshooting](docs/TROUBLESHOOTING.md): known data quirks and failure modes.

## Repository layout

```
bin/            pipeline steps (00-70), run_step.sh dispatcher, shared code (lib.sh, mrdlib.py)
config/         config.sh (paths, compute) and presets/ (study-specific settings)
samples/        sample sheets for both studies and a template
panels/         target BED files for both studies
env/            conda environment
aws/            parallelcluster/ (Slurm) and batch/ (container, job definition, submit script)
docs/           documentation
tests/          unit tests and the synthetic end-to-end test
run_local.sh    whole pipeline on one machine
SKILL.md        entry point for AI coding agents
```

## Requirements

- Linux x86_64 (or WSL2 on Windows). macOS is not tested.
- GATK 4.5, samtools/bcftools 1.20, sra-tools 3.1, Python 3.11 with pysam and SciPy (all in `env/environment.yml`).
- Disk: ~12 GB for references; ~12 GB per patient for panel BAMs; 10-20 GB transient per lymph .sra while it is converted.

## Related tools

Other open ctDNA MRD pipelines, for comparison or for plasma rather than drain fluid:

- [INVAR2](https://github.com/nrlab-CRUK/INVAR2) (Nextflow) integrates variant reads across many patient-specific loci and calls MRD against a healthy-cohort threshold (Wan *et al.*, *Sci Transl Med* 2020;12:eaaz8084).
- [PROPHET](https://github.com/bnr-cdx/prophet) runs personalized tumor-informed panels with UMI deep sequencing for post-operative NSCLC monitoring.
- [AccuScan](https://github.com/AccuraGen/AccuScan-publication) calls MRD from whole-genome sequencing with single-read error correction and per-sample error rates.

## Citation

If you use this pipeline, cite the study whose preset you ran (above) and this repository (`CITATION.cff`).

## License

MIT (see `LICENSE`). Sequencing data, supplementary tables and paper content belong to their authors and publishers and are not covered by this license.

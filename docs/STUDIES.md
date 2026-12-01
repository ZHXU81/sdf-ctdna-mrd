# The two studies and their presets

Both studies collected post-operative drain fluid from head and neck cancer patients and tracked tumor mutations in it. They differ in tumor type, sequencing design and, above all, in how a site and a patient are called positive.

## Study design

| | Earland 2024 (`earland2024`) | Lazare 2026 (`lazare2026`) |
|---|---|---|
| Disease | HPV-associated oropharyngeal SCC | HPV-independent head and neck SCC |
| Patients with public lymph data | 28 | 73 |
| Tumor and normal assay | whole-exome sequencing | 699-gene hybrid-capture panel (4.75 Mb) |
| Normal sample | plasma-depleted whole blood (PDWB) | whole blood |
| Lymph assay | TSO500 panel | same 699-gene panel |
| Panel BED in this repo | `earland2024_tso500_cds.hg38.bed`: Table S3 genes, GENCODE v44 canonical CDS ±25 bp, 1.68 Mb (official TSO500 manifest is 1.94 Mb and needs an Illumina login) | `lazare2026_699genes.hg38.bed`: from the paper's Supplementary Table 1 |
| SRA content | aligned reads (bwa 0.7.17, MarkDuplicates, BQSR); lymph single-strand consensus | aligned fgbio UMI-consensus reads |
| Second biomarker | cell-free HPV DNA copies (PCR) | none |

## Analysis differences

| step | Earland 2024 | Lazare 2026 | why it matters |
|---|---|---|---|
| Tumor depth / VAF | > 10 reads, > 5% | ≥ 50 reads, ≥ 5% | WES depth is lower than panel depth |
| Blood rule | any alt read in PDWB removes the variant | ≥ 2 alt reads or VAF ≥ 0.5% removes it; VAF ≥ 20% is germline | one stray read in deep blood data would otherwise remove true tumor variants |
| Sex chromosomes | kept | removed | |
| Consequences tracked | non-synonymous (VEP) | all coding incl. synonymous (bcftools csq here) | synonymous variants add sites, and sites lower C |
| PoN | public 1000 Genomes | 50 study bloods | panel-specific artifacts |
| Read orientation model | not used | used | |
| Lymph depth | downsampled in triplicate to a common depth | full consensus depth | downsampling equalizes detection probability between patients |
| Counting | Mutect2 force-call (`--alleles`) | pileup (BQ ≥ 30, MQ ≥ 30) | this repo uses pileup for both |
| Background | leave-one-patient-out lymph (+ 11 plasma not public) | other patients' lymph, carriers and germline-like values removed | |
| Site cutoff | mean background VAF | Weibull / normal 75th percentile, zero-corrected; indels 0.1% | see METHODS section 5 |
| Patient call | ≥ 1 detected non-synonymous site | mVAF > 2.5 / (Nt × Dm) | the count rule is more sensitive and less specific |

Every row is a preset variable, so you can mix them. For example, `PRESET=earland2024 ERROR_MODEL=bem` keeps Earland's variant selection but uses the Lazare background model.

## What was reproduced

The numbers below come from the two original study-specific implementations that this repository merges (Earland: GATK 4.1.7.0 with Mutect2 force-calling; Lazare: GATK 4.5 with pileup counting). The merged code keeps the same logic. It has passed the synthetic tests in `tests/` but has **not yet been re-run end to end on the real data**; treat the tables as the targets a re-run should match.

### Earland 2024 (28 tumor/blood pairs, 8 lymph samples)

| result | this analysis | paper |
|---|---|---|
| Non-synonymous somatic variants | 131; 26/28 patients ≥ 1 (median 4) | |
| Table S4 genes recovered | 37/37 (32 tracked; 5 had tumor AF ≤ 5%) | |
| Lymph-positive patients (Table S5) detected | 5/5 | 5/5 |
| Lymph-negative patients DF022, DF039 | 0 variants | 0 |
| Detected variants per patient vs Table S5 | Spearman ρ = 0.90 (P = 0.0025) | |

Not reproducible from public data: per-patient cf-HPV copy numbers, the 11 plasma background samples and raw UMI FASTQ. The paper's MRD model (cross-validated AUC 0.96) depends on cf-HPV copies; without them the re-fit reached AUC 0.30. Table S4's Position column is shifted relative to its other columns, so comparisons were made on patient and gene.

### Lazare 2026 (2 patients from raw reads, 73 from supplementary values)

| result | this analysis | paper |
|---|---|---|
| P165 + P114 paper mutations recovered | 14/14 | |
| Extra calls (public PoN) | 5, tumor VAF 5-19%, 0-1 blood reads | |
| P165 lymph mVAF / call | 4.61e-4, positive (Nt 9, Dm 2497) | 4.586e-4, positive (Dm 2544) |
| P114 lymph mVAF / call | 0, negative (Nt 5, Dm 3502) | 0, negative (Dm 3556) |
| 73-patient 2x2 with k = 2.5 | 37 positive; sensitivity 24/34; specificity 26/39; Fisher P = 0.002 | identical |

Dm ran 1.5-2% below the paper's values, probably a difference in HsMetrics version or target BED. Public data contain 73 lymph samples; the paper's background used 91. Plasma comparisons and survival curves need data that are not public.

## Data you must obtain yourself

Supplementary tables are copyrighted by the publisher and are not in this repository. You need them only to compare results with the papers, not to run the pipeline.

- Earland 2024: `ccr-23-1789_supplementary_table_s1` to `s5` (clinical data, TSO500 gene list, lymph variants, per-patient counts).
- Lazare 2026: `ccr-25-1221_stables_1-9` (panel, per-patient Nt, Dm, mVAF, recurrence; tumor mutation lists).

`samples/lazare2026_clinical.tsv` holds only the recurrence flag per patient, used to colour figure 4.

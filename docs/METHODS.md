# Methods

This page describes what each step computes and why. Parameter names in `code` are the preset variables in `config/presets/*.sh`.

## 1. Input reads

Both public studies deposited **aligned UMI-consensus reads**, not raw FASTQ. In PRJNA1290281 the reads have numeric names, a uniform length of 143 bp (151 bp minus an 8 bp UMI) and base qualities up to Q48, which only consensus callers produce. Re-running UMI grouping or duplicate marking on such data would discard real molecules. For SRA input the pipeline therefore streams the stored alignments with `sam-dump`, keeps reads overlapping the panel ±100 bp, removes secondary and supplementary alignments, and replaces the header with the Broad hg38 dictionary plus one read group (`ID = SM = sample`).

For raw FASTQ (your own data), `bin/11_fastq_to_consensus.sh` runs the standard fgbio workflow: FASTQ to unmapped BAM with UMIs in `RX`, bwa-mem alignment, `GroupReadsByUmi` (adjacency, one mismatch), `CallMolecularConsensusReads` with at least 2 reads per family, re-alignment and `FilterConsensusReads`.

Coverage is measured with Picard `CollectHsMetrics` on the panel targets. The median target coverage of the lymph sample is `Dm` in the MRD call.

## 2. Somatic calling

`bin/30_call_somatic.sh` runs GATK Mutect2 on the tumor with the matched normal (`-normal`), the gnomAD allele-frequency resource and a panel of normals (PoN), restricted to the panel. With `USE_ORIENTATION_MODEL=1` the F1R2 counts feed `LearnReadOrientationModel` before `FilterMutectCalls`. Multi-allelic records are split and left-aligned, and `bcftools csq` annotates consequences against Ensembl 113.

**PoN.** With 10 or more normals the pipeline builds its own PoN (`bin/20_pon_normal.sh`, `bin/21_pon_merge.sh`): Mutect2 tumor-only on each normal, `GenomicsDBImport`, then `CreateSomaticPanelOfNormals` (sites in at least two normals). Otherwise it uses the public 1000 Genomes PoN. The public PoN comes from exome data on other platforms and misses panel-specific artifacts; in the Lazare two-patient test it let through 5 extra low-VAF calls.

**Identity check.** `CrosscheckFingerprints` compares tumor and normal. On a small panel the Picard haplotype map has few informative SNPs, so even a sample compared with itself can score LOD around 1. The script only warns when the tumor-vs-normal LOD is below -5.

## 3. Choosing the tracking sites

`bin/40_select_sites.py` applies these gates in order and records the first one each candidate fails:

| gate | rule | `lazare2026` | `earland2024` |
|---|---|---|---|
| `mutect2_filter` | FILTER = PASS | yes | yes |
| `sex_chrom` | drop chrX, chrY, chrM | yes | no |
| `low_depth` | tumor depth | ≥ 50 | > 10 |
| `low_vaf` | tumor VAF | ≥ 5% | > 5% |
| `germline` | normal VAF ≥ `GERMLINE_VAF` | 20% | 20% |
| `CH_blood` | normal alt reads ≥ `CH_MIN_ALT` or normal VAF ≥ `CH_MIN_VAF` | 2 reads or 0.5% | 1 read |
| `consequence` | `CONSEQUENCE_SET` | coding (synonymous kept) | non-synonymous |

Candidates that pass every gate are the patient's tracking sites.

**Why the normal sample decides CH, not a gene list.** CH mutations arise in blood stem cells and are carried by leukocytes. Tumors contain infiltrating leukocytes and post-operative drain fluid is rich in them, so a CH variant can appear in both the tumor and the fluid. If it entered the tracking list it would be "detected" in the fluid of a patient with no residual cancer. Filtering by gene name fails because TP53, ATM, KRAS and KMT2D are both common CH genes and head and neck cancer drivers (TP53 is mutated in 75% of the Lazare cohort). The only reliable evidence is read support in the matched blood. In the Lazare two-patient test, the blood rule removed three variants in NOTCH2, ZEB1 and POLGARF, none of them classic CH genes, while TP53 R213* (tumor VAF 31%, 0 of 836 blood reads) was kept.

**Transcript numbering.** `bcftools csq` and VEP often choose different transcripts, so the same variant can have different amino-acid positions (for example FAT4 2617 vs 4376). The column `aa_all` keeps `gene:position` for every transcript; match against published lists on any of them.

## 4. Counting in drain fluid

`bin/50_count_lymph.py` counts reads at the **union** of all patients' tracking sites in **every** lymph sample. A patient's own sites give the signal; the same sites in other patients' fluid give the background.

- SNVs: `pysam.count_coverage` with base quality ≥ `MIN_BQ`, mapping quality ≥ `MIN_MQ`; unmapped, secondary, supplementary, QC-fail and duplicate reads are skipped.
- Indels: pileup reads whose indel length at the VCF anchor base equals `len(ALT) - len(REF)`.
- Downsampling (`DOWNSAMPLE_REPS` > 0, Earland only): each sample is thinned to `min(mean target coverage over all lymph samples) × DS_SCALE`, three times with seeds 1-3. A read is kept when `crc32(seed:read_name) / 2^32 < fraction`, so mates stay together and reruns are identical. Replicates are combined as mean alt reads over mean depth; summing them would count the same molecule up to three times.

Earland *et al.* counted with Mutect2 force-calling (`--alleles`) on the downsampled BAMs. This pipeline uses direct pileup counting for both presets. Expect small count differences at sites where Mutect2's local re-assembly treats reads differently.

### Remote background

For a small test you do not need every lymph sample on disk. `REMOTE_BG=1` (`bin/51_fetch_remote_background.sh`) streams only reads near the tracking sites from the SRA copy on S3 with `sam-dump --aligned-region`, about 20-60 s per sample. Regions start 150 bp before each site because `sam-dump` only returns reads that start inside the region.

## 5. Background error models

For patient P and tracking site s, the background is the VAF at s (same position and alternate allele) in every other patient's lymph. A background sample is dropped when:

- that patient's own tracking list contains s (they carry the mutation), or
- its VAF ≥ `BG_GERMLINE_VAF` (a germline variant in that person, not noise).

### `bem` (Lazare 2026)

1. Fewer than `MIN_BACKGROUND` (10) background values: cutoff = infinity; the site cannot be called.
2. At least 6 non-zero values: fit a Weibull distribution (location 0) to the non-zero values. Let p0 be the fraction of zeros. The cutoff is the Weibull quantile q = (0.75 − p0) / (1 − p0). This equals the 75th percentile of the full background (zeros included). If p0 ≥ 0.75 the cutoff is 0.
3. Otherwise: fit a normal distribution to all values (zeros included) and take its 75th percentile.
4. Indels: fixed cutoff `INDEL_CUTOFF` = 0.1%.

The model drops noisy sites on purpose. At ALK chr2:29251160 C>T in the Lazare data, 52 of 71 background samples were non-zero, the cutoff was 3.6e-4, and P165's 1.8e-4 was not counted. A real but low signal is lost; in exchange, a site with a known noise floor cannot create a false positive.

### `loo_mean` (Earland 2024)

The cutoff is the mean background VAF (the paper's "base-specific error rate" from other patients' lymph). Indels use the same rule. The original study also used 11 plasma samples as background; those are not public.

### Site call

A site is detected when it has at least one alt read and its VAF is above the cutoff. Detected sites keep their VAF; the others count as 0. `variant_calls.tsv` also reports a one-sided binomial P value of the observed alt reads under the pooled background error rate, with a pseudocount of (alt + 1) / (depth + 2) so that an all-zero background does not imply a zero error rate. The P value is descriptive and is not used for the call.

## 6. Patient-level call

| quantity | definition |
|---|---|
| `Nt` | number of tracking sites |
| `Dm` | median target coverage of the lymph sample |
| `mVAF` | mean background-corrected VAF over all `Nt` sites |
| `C` | `K_CONST / (Nt × Dm)` |
| `call_mvaf` | POS if mVAF > C (Lazare rule) |
| `call_count` | POS if detected sites ≥ `MIN_DETECTED` (Earland rule) |

`C` scales with the number of molecules examined: with k = 2.5, the sites together must hold more than about 2.5 mutant molecules beyond background. More sites or deeper sequencing lowers the detectable mVAF.

**The constant k.** Lazare *et al.* do not state k. Scanning k against the supplementary per-patient values, only k = 2.5 gives the paper's 37 positives, sensitivity 24/34 and specificity 26/39 (k = 2.25 gives 38 positives; k = 2.75 gives 35). The association with recurrence is significant (Fisher P < 0.05) only for k between about 1.5 and 3.75. k trades sensitivity for specificity and should be recalibrated on an independent cohort before clinical use.

**Which rule to use.** The count rule calls a patient positive when one site has a single read above a mean background. That is sensitive but fragile when the background is sparse. On the synthetic data in `tests/`, the count rule called 4 of 10 noise-only patients positive; the mVAF rule called none. For a new assay, report both columns and choose the rule on samples with known outcome.

## 7. Figures

`bin/70_plots.py` writes four figures as PNG (300 dpi) and PDF (vector, TrueType fonts embedded, editable in Illustrator):

1. `fig1_filter_funnel`: candidates left after each gate, per patient.
2. `fig2_tumor_vs_normal_vaf`: germline variants sit on the diagonal, CH variants have low but non-zero blood VAF, somatic variants have blood VAF 0.
3. `fig3_site_signal`: for each tracked site, the patient's lymph VAF, the background values and the cutoff.
4. `fig4_patient_calls`: mVAF against C; points above the diagonal are positive by the mVAF rule.

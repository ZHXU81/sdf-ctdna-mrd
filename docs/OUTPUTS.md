# Output files

All paths are relative to `WORK` (intermediate) or `RESULTS` (final). VAFs are fractions, not percentages.

## `results/mrd/patient_calls.tsv`

One row per patient.

| column | meaning |
|---|---|
| `patient`, `lymph_sample` | IDs from the sample sheet |
| `Nt` | number of tracking sites |
| `Dm` | median target coverage of the lymph sample |
| `Dm_source` | `HsMetrics`, or `site_depth` (median depth over the patient's sites) when no HsMetrics file was found |
| `n_detected` | sites above their background cutoff |
| `median_detected_vaf` | median VAF of the detected sites |
| `mVAF` | mean background-corrected VAF over all Nt sites (undetected sites count as 0) |
| `C` | `k / (Nt × Dm)` |
| `call_mvaf` | POS if mVAF > C |
| `call_count` | POS if n_detected ≥ `MIN_DETECTED` |
| `call` | the call of the chosen model: `call_mvaf` for `bem`, `call_count` for `loo_mean` |
| `model` | `bem` or `loo_mean` |
| `recurred` | from the optional clinical file, else `NA` |

## `results/mrd/variant_calls.tsv`

One row per patient and tracking site.

| column | meaning |
|---|---|
| `chrom`, `pos`, `ref`, `alt` | VCF-style site (1-based) |
| `gene`, `aa_change`, `tumor_vaf` | from site selection |
| `lymph_alt`, `lymph_depth`, `lymph_vaf` | patient's lymph counts (mean over replicates when downsampled) |
| `n_background` | background samples used |
| `bg_nonzero` | background samples with VAF > 0 |
| `bg_mean_vaf` | mean background VAF |
| `bg_excluded_carrier` | background samples dropped because that patient's tumor carries the site |
| `bg_excluded_germline` | background samples dropped for VAF ≥ `BG_GERMLINE_VAF` |
| `model` | how the cutoff was set, e.g. `weibull(p0=0.27,q=0.66)`, `normal(nonzero=3)`, `indel_fixed(0.001)`, `loo_mean(n=27)`, `too_few_background(4)` |
| `cutoff` | VAF cutoff (`inf` = site cannot be called) |
| `vaf_corrected` | lymph VAF if detected, else 0 |
| `binom_p` | one-sided binomial P of the alt reads under the pooled background rate (descriptive only) |
| `detected` | 1 or 0 |

## `results/mrd/background_vaf.tsv`

Every background value behind every cutoff: patient, site, `bg_sample`, alt reads, depth, VAF. Use it to re-fit or plot a site's background.

## `work/sites/`

| file | content |
|---|---|
| `<patient>.classified.tsv` | every Mutect2 candidate with `decision` (first gate failed, or `somatic`) and `note` |
| `<patient>.sites.tsv` | tracking sites (decision = somatic) |
| `union_sites.tsv` | all patients' sites, deduplicated; the sites counted in every lymph sample |
| `funnel.tsv` | candidates remaining after each gate, per patient |

`classified.tsv` columns: `tumor_alt`, `tumor_dp`, `tumor_vaf`, `normal_alt`, `normal_dp`, `normal_vaf`, `filter` (Mutect2 FILTER), `consequence` (bcftools csq term), `aa_change` (display transcript), `aa_all` (`gene:aa_position` on every transcript, `;`-separated).

## `work/counts/<lymph_sample>.counts.tsv`

Raw counts at every union site: `rep` (0 = full depth, 1-N = downsampling seed), `fraction` (reads kept), `alt_reads`, `depth`.

## Other intermediate files

| path | content |
|---|---|
| `work/bam/<sample>.bam` | panel BAM, one read group, ID = SM = sample |
| `work/qc/<sample>.hs.txt` | Picard HsMetrics |
| `work/qc/<patient>.fingerprint.txt` | tumor/normal identity check |
| `work/calls/<patient>.all_calls.tsv` | Mutect2 candidates with tumor and normal AD/DP and BCSQ |
| `work/calls/<patient>.csq.vcf.gz` | filtered, normalized, annotated VCF |
| `work/calls/pon.vcf.gz` | cohort PoN (when ≥ 10 normals) |
| `work/bg/<sample>.bam` | remote background region BAMs (`REMOTE_BG=1`) |
| `work/logs/` | one log per tool call |

## `results/figures/`

`fig1_filter_funnel`, `fig2_tumor_vs_normal_vaf`, `fig3_site_signal`, `fig4_patient_calls`, each as `.png` (300 dpi) and `.pdf` (vector). See [METHODS.md](METHODS.md#7-figures).

# Troubleshooting

## Data quirks found in the public studies

| symptom | cause | handling |
|---|---|---|
| UMI grouping or MarkDuplicates removes most reads | The SRA runs hold aligned consensus reads, not raw reads | SRA input skips both; see METHODS section 1 |
| `stop position is less than start` from GATK | The Lazare Supplementary Table 1 BED has 6 zero-length intervals | `bin/01_prepare_panel.sh` widens them to 1 bp |
| Mutect2 fails with a missing `SM` tag | The deposited BAMs have up to 24 read groups without sample names | `bin/10_prepare_sample.sh` writes one read group, ID = SM = sample |
| GATK complains about contigs | The deposited header lacks chrM | the header is replaced with the Broad hg38 dictionary |
| Fingerprint LOD around 1 for every pair | Panel covers few haplotype-map SNPs | only LOD < -5 is flagged |
| Remote background depth is ~1% of expected | `sam-dump --aligned-region` returns reads that start in the region | regions start 150 bp upstream |
| `sam-dump` region query returns nothing | the bare accession was used | the full `https://sra-pub-run-odp.s3.amazonaws.com/sra/<SRR>/<SRR>` URL is used |
| Amino-acid positions disagree with the paper | bcftools and VEP chose different transcripts | match on `aa_all` |
| Earland Table S4 positions do not match | the Position column is shifted against the other columns | compare on patient + gene |

## Runtime problems

| symptom | fix |
|---|---|
| `$'\r': command not found` | Files were saved with Windows line endings. `sed -i 's/\r$//' bin/*.sh config/*.sh config/presets/*.sh aws/*/*.sh`. The repository's `.gitattributes` prevents this on checkout. |
| `vdb-validate` takes hours | The `.sra` is on a network or Windows drive (`/mnt/c`). Move it to local disk or set `VALIDATE_SRA=0`; a corrupt file still fails in `sam-dump`. |
| `java.lang.OutOfMemoryError` | Raise the job memory and keep `JAVA_MEM` at about 75% of it. |
| Every site has `too_few_background` | Fewer than `MIN_BACKGROUND` other lymph samples were counted. Prepare more lymph samples or use `REMOTE_BG=1`. |
| A patient is skipped in `60_call_mrd.py` | Missing `sites/<patient>.sites.tsv` (no calls or no passing variant) or missing lymph counts. Check `logs/`. |
| Counts look stale after changing filters | `run_local.sh counts` deletes old count files; when running steps by hand, pass `--force` to `50_count_lymph.py`. |
| Downsampled replicates of one sample are identical | That sample is the shallowest and `DS_SCALE=1.0` keeps every read. Use `DS_SCALE=0.9`. |
| `sam-dump` slows down or stalls on Windows | Use Linux or WSL2. The Windows `sam-dump.exe` wrapper buffers all output in memory when redirected. |

## Background in small or remote runs

With `REMOTE_BG=1` only the selected patients have tumor calls, so background carriers are known only for those patients. A background patient who carries the same mutation is then dropped only through the germline rule (VAF ≥ 20%), not through the carrier rule. For two patients and 71 background samples the effect is negligible, but for formal results run the full cohort.

## Checking a run

1. `sites/funnel.tsv`: most candidates should fall at `mutect2_filter`; a handful at each later gate. If `CH_blood` removes many variants, check the normal sample for contamination with tumor DNA.
2. `qc/*.hs.txt`: lymph median target coverage well below the study's typical depth (2,500x for Lazare) lowers sensitivity; the step log prints a warning.
3. `variant_calls.tsv`: sites with many `too_few_background` or very high cutoffs are noisy positions; they cannot produce a positive call under `bem`.
4. Compare `call_mvaf` and `call_count`. Large disagreement means the background is sparse or noisy; trust `call_mvaf` until the assay is validated.

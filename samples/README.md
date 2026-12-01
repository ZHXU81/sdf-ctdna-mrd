# Sample sheets

One row per sample, tab-separated, with this header:

| column | meaning |
|---|---|
| `patient` | Patient ID. Used to group the three samples and to exclude a patient from their own background. |
| `sample` | Unique sample name. Becomes the BAM file name and the read-group `SM` tag. |
| `role` | `lymph` (post-operative drain fluid), `tumor`, or `normal` (matched blood or PBMC). |
| `source` | Where the reads come from (see below). |

Extra columns are ignored.

## `source` values

| form | example | what happens |
|---|---|---|
| SRA run | `SRR34494678` | Downloaded from the SRA mirror on S3, reads streamed out with `sam-dump`. Use this only when the run holds **aligned** reads, as in both public studies. |
| BAM or CRAM | `/data/PT01.bam`, `s3://bucket/PT01.bam` | Copied if on S3, subset to the panel, read group rewritten. The BAM should already be UMI-consensus or deduplicated. |
| FASTQ pair | `R1.fastq.gz;R2.fastq.gz` (local or `s3://`) | Full UMI-consensus workflow (`bin/11_fastq_to_consensus.sh`). Set `UMI_MODE` and, for inline UMIs, `READ_STRUCTURE`. |

Each patient needs one `lymph`, one `tumor` and one `normal` sample for the full workflow. Lymph samples from patients without tumor/normal data can still be listed; they are used as background only.

## Files here

| file | study | rows |
|---|---|---|
| `lazare2026_PRJNA1290281.tsv` | Lazare et al. 2026, HPV-independent HNSCC | 73 patients x 3 samples |
| `lazare2026_clinical.tsv` | recurrence status from the paper's supplementary data (used for figures only) | 73 |
| `earland2024_PRJNA1032008.tsv` | Earland et al. 2024, HPV-associated OPSCC | 28 patients x 3 samples |
| `example_custom.tsv` | template for your own cohort (placeholder paths and accessions) | 2 patients |

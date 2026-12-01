# Target panels (hg38, BED)

| file | study | how it was made | size |
|---|---|---|---|
| `lazare2026_699genes.hg38.bed` | Lazare 2026 | capture regions of the 699-gene panel from the paper's Supplementary Table 1; 4th column = gene and feature | 4.75 Mb |
| `earland2024_tso500_cds.hg38.bed` | Earland 2024 | the TSO500 genes listed in Supplementary Table S3, mapped to GENCODE v44 Ensembl-canonical CDS, ±25 bp, merged; 4th column = genes | 1.68 Mb |

The Earland panel approximates TSO500. The official manifest (1.94 Mb, with introns and fusion regions) requires an Illumina login and cannot be redistributed. Coding SNVs and indels, the only sites this pipeline tracks, are covered.

For your own assay, use the vendor's target (not bait) BED on hg38 and set `PANEL_BED` in your preset. The pipeline reads the first three columns; zero-length intervals are widened to 1 bp.

# Navel orange chromosome 7 and KING kinship analyses

Code and data accompanying the navel orange manuscript. The archive includes the KING kinship figure scripts, chromosome 7 SNP-frequency analyses and plots, and the supplied summary tables for 53 accessions.

## Requirements

Use R 4.4.3 (the version specified in the Figure 4e analysis script) or a compatible R version. The scripts use base R and its standard graphics devices. A build with Cairo and PNG/TIFF support is recommended for headless execution.

## Reproduce the KING figures

From the repository root, run:

```sh
Rscript --vanilla run.R king
```

Outputs are written to `results/king/`. The A–E figure uses 5,151 pairwise KING estimates and the precomputed tests embedded in `scripts/KING7947_AE.R`. It recomputes the panel E permutation analysis and saves its summary. The launcher exports the embedded data to TSV and uses those files to reproduce the A–D boxplots. The source archive starts with already calculated KING coefficients and tests, so SNP calling, KING coefficient estimation and reconstruction of the embedded A–D tests are outside the reproducible scope of the package.

## Reproduce the chromosome 7 analyses

Both chromosome 7 workflows require the **53 accession-level SNP tables** listed in `data/chr7_required_files.tsv`. They were not included in the supplied archives. Place them in `inputs/chr7/` with exactly the listed filenames. The tables must contain the original SNP coordinates, `info`, and frequency columns `a` and `f` in percent. The sample-level and group-level summaries in `data/provided/` are available for inspection and lack the per-site values needed by these scripts.

```sh
Rscript --vanilla run.R chr7
```

The launcher checks the input files, runs the Figure 4e analysis followed by its plot script, and draws the 53-accession grouped plot. Results go to `results/chr7/`. Use `Rscript --vanilla run.R all` to run both workflows when the chromosome 7 inputs are available.

## Supplied data

| File | Content |
|---|---|
| `Sample_map.tsv` | Accession IDs, group assignments, and input filenames |
| `groups.tsv` | Accession ordering, labels, and figure grouping |
| `53.infor.txt` | Accession summaries for the core and flanking windows |
| `chr7.heatmap.txt` | Accession-level metrics for all, selected, and shared SNP subsets |
| `Group_metrics.tsv` | Group summaries by SNP subset |
| `Chr7_53_grouped_order_counts.tsv` | Panel order, accession identifiers, and SNP record counts |

The five original R scripts and six supplied tables are preserved. `run.R` and `scripts/export_king_inputs.R` provide the reproducibility entry points.

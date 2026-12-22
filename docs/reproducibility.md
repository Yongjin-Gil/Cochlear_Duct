# Reproducibility

## Summary

| Question | Answer |
|---|---|
| Were the published figures regenerated? | No |
| Why not? | The Cao et al. input comes in a 13.2 GB archive that was not downloaded. The authors' processed objects, which would allow an exact comparison, are not public. Some original steps had no random seed. |
| What was confirmed against the paper? | Input cell numbers and QC extremes; all gene-disease pairs of Table S1 |
| What was confirmed about the code? | Steps 1-6 give the same results as the original lines on test data |

## Environments

| | Paper | Test environment, December 2026 |
|---|---|---|
| R | 4.4.1 | 4.4.1, Windows 11 |
| CRAN packages | Not recorded, except those in the README table | Posit snapshot of 2024-11-15 |
| Bioconductor | Not recorded | 3.19 |
| hdWGCNA | 0.3.03 | 0.3.03, commit `4f2da14` |

`renv.lock` was written from the test environment after the tests had run there.
It is not a record of the environment used for the paper.

`renv::restore()` was run once into an empty library on Windows. It completed,
and the main packages loaded.

## What was tested

### Published values recomputed from public data

- **Cell numbers.** The eight GSE178931 matrices contain 84,399 cells. With the
  5,000 Cao et al. cells stated in the paper this gives 89,399, the published
  number. Four published QC extremes also match
  ([data-sources.md](data-sources.md)).
- **Hearing-loss genes.** For the 35 published genes, the ClinGen file gives
  exactly the 41 gene-disease pairs of Table S1. Which module a gene belongs to
  could not be checked.

### Refactored code against original code

The original lines were executed on the same input as the refactored code.

| Script | Input | Compared | Result |
|---|---|---|---|
| 1 | Small dataset | Cells, clusters, variable features, UMAP, top markers | Same |
| 2 | Small dataset | Both subsets: cells, clusters, variable features, UMAP | Same, after the sample layers were restored (C5) |
| 3 | Small dataset | Genes, module assignment, kME values | Same |
| 4 | Simulated counts (unit test) | Correlations, p-values, selected genes and order | Same, with original lines 51 and 145 left out (C1) |
| 5 | Small dataset | GO terms and adjusted p-values of three modules | Same |
| 6 | Small dataset | Overlapping genes, Z-scores, disease pairs, correlations | Same |
| 7 | Small dataset | Plots were inspected by eye, not compared numerically | Runs |

Numbers were compared with a tolerance of 1e-8 or stricter. Cluster numbers and
module names were adapted to the small dataset; the replacements are visible in
`tests/smoke/compare_with_original.R`.

The unit tests (110 checks, all passing) also cover the count matrix reader, the
input checks, the published parameters and the integrity of `original/`:

```bash
Rscript tests/testthat.R
```

### Test on a small dataset

`tests/smoke/` runs all seven steps on 3,064 selected cells of GSE178931 and a
**mock** object of 300 cells in place of the Cao et al. data. It tests that the
code runs. Its results have no biological meaning.

All seven steps finished. The small dataset gives 5 clusters and 14 modules
instead of 8 and 10, so the checks for a changed clustering stopped the run until
the labels in the test configuration were adapted. *Foxg1* was not assigned to a
module, so *Fgf10* replaces it in the network step.

To repeat it:

```bash
Rscript tests/smoke/prepare_smoke_data.R data/raw/sun_2022
COCHLEAR_CONFIG=tests/smoke/analysis.yml Rscript run_analysis.R
COCHLEAR_CONFIG=tests/smoke/analysis.yml Rscript tests/smoke/compare_with_original.R 1
```

The last command accepts 1, 2, 3, 5 or 6 for the script to compare. Script 4 is
covered by the unit tests.

### Static checks

- All R files parse, including the seven originals.
- `lintr` (default rules without `object_usage_linter`) reports no issue;
  `styler` proposes no change.
- No analysis file calls `setwd()` or contains an absolute path.
- No helper function is defined twice.
- All local links and images in the documentation exist.

## Not tested

- Any step on the full dataset, including its memory use and run time.
- Reading the real `Auditory_epithelial_trajectory_cds.RDS`. The object may need
  the Monocle package to load.
- Whether a full run gives eight clusters, 2,095 cells and ten modules.
- Scripts 03-06 with the ten published modules.
- macOS and Linux.

## Running the full analysis

1. Install the packages with `renv::restore()`.
2. Place the data as described in [data/README.md](../data/README.md).
3. Check the inputs with `Rscript run_analysis.R --check`.
4. Run `Rscript run_analysis.R`.
5. Compare with the paper before using any result:

| Check | File | Published value |
|---|---|---|
| Cells before and after filtering | `qc_cells.csv` | 89,399 and 81,102 |
| Clusters and their markers | `top_markers.csv` | 8 clusters, Figure 2E |
| E13.5 otic epithelial cells | Log of step 02 | 2,095 |
| Soft power | `soft_power.csv` | 14 |
| Modules and hub genes | `hub_genes.csv` | 10 modules, Figure 3A |
| Network partners | `network_genes_<gene>.csv` | Figure 4B-C |
| Hearing-loss genes in modules | `hearing_loss_overlap.csv` | 35 genes, Table S1 |

A script stops when the number of clusters or modules differs. In that case,
inspect the markers and update the numbers in `config/analysis.yml`. Do not
reuse the published labels for a different clustering.

## Files that would allow an exact reproduction

- `CD_seu_harmony.rds`, `CD_seu_harmony_sub1.rds` and `CD_seu_harmony_sub2.rds`
  from the published run
- The module table with kME values
- The `sessionInfo()` of the published run
- The code for Figure S2, Figure S3B-E and Figure 1F
- The `RunModuleUMAP()` settings for Figure 3C

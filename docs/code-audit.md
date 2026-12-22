# Code audit

Review of the seven original scripts, December 2026. Line numbers refer to the
unchanged files in [`original/`](../original). The corrected code is in
[`scripts/`](../scripts) and [`R/`](../R).

**Main result.** The original scripts record the published method in detail, but
they do not run from start to finish as committed: five problems stop execution
(C1-C5). None of them shows that a published result is wrong. The scripts were
evidently used interactively, and several numbers in the paper were confirmed
independently ([reproducibility.md](reproducibility.md)).

Severity:

- **Critical**: the script stops, or a required step is missing.
- **Major**: may change results or their interpretation.
- **Minor**: affects maintenance, clarity or convenience.
- **Recommendation**: optional improvement, not implemented.

"Fixed" always refers to the refactored scripts. The original files stay as they
were.

## Script overview

| Script | Purpose | Input | Output | Depends on | Agreement with Methods |
|---|---|---|---|---|---|
| 1 | QC, SCTransform, Harmony, clustering, markers, annotation | Cao CDS object, 8 Sun matrices | `CD_seu_harmony`, `top5` | None | 4.3-4.4: agrees, except the number of PCs (M4) |
| 2 | Otic subset and E13.5 subset | `CD_seu_harmony` | `CD_seu_harmony_sub1`, `_sub2` | 1 | 4.5: the subcluster selection is not in the paper (M1) |
| 3 | hdWGCNA, modules, radar chart | `CD_seu_harmony_sub2` | Object with network, `modules` | 2 | 4.6: agrees |
| 4 | Foxg1 and Gata3 correlations and networks | Object with network | `Corr_df_*`, network plots | 3 | 4.7: the p-value filter is not applied (M2) |
| 5 | GO enrichment | `modules`, `Corr_df_*_0.15` | Dot plots | 3, 4 | 4.8: parameters agree |
| 6 | ClinGen overlap, kME heatmap, correlation | ClinGen CSV, `modules`, object | Heatmaps | 3 | 4.9: agrees, but plotted with pheatmap |
| 7 | UMAPs, dot plot, feature plots | Both Seurat objects, `top5` | Figure 2, Figure 4A | 1, 2 | 4.10: agrees |

Packages loaded by each original script:

| Script | Loaded | Used but not loaded |
|---|---|---|
| 1 | Seurat, dplyr, tidyverse, gridExtra, harmony, Matrix, tidyr, glmGamPoi, future | Biobase (`exprs`, `pData`, `fData`) |
| 2 | None | Seurat, dplyr |
| 3 | Seurat, tidyverse, cowplot, patchwork, magrittr, WGCNA, hdWGCNA, corrplot, igraph, UCell, fmsb | None |
| 4 | igraph, ggraph | ggrepel, dplyr, ggplot2, hdWGCNA |
| 5 | GOSemSim, org.Mm.eg.db, AnnotationHub, clusterProfiler | ggplot2 |
| 6 | readxl, stringr, ggplot2, reshape2, dplyr, Seurat, pheatmap | readr (`read_csv`) |
| 7 | cowplot | Seurat, ggplot2 |

External material needed: the two single-cell datasets
([data-sources.md](data-sources.md)). Figure correspondence is in
[paper-code-mapping.md](paper-code-mapping.md).

## Critical

### C1. Correlation column is removed before sorting

- **File, lines:** `4_Foxg1_Gata3_Network.R`, 51 and 54 (Foxg1), 145 and 148 (Gata3)
- **Problem:** `[, c(1, 3:7)]` drops column 2, which is `Correlation`. The next
  statement sorts by `Correlation` and fails with "argument 1 is not a vector".
- **Effect:** Figure 4B-E cannot be produced from the committed code. The
  published run must have used a table with a different column order.
- **Fix:** columns are selected by name. With line 51 or 145 left out, original
  and refactored code return the same genes in the same order.
- **Status:** Fixed, covered by a unit test.
- **To confirm:** the exact version of the script used for the paper.

### C2. `RunModuleUMAP()` is never called

- **File, lines:** `3_hdWGCNA.R`, 167-175
- **Problem:** `ModuleUMAPPlot()` reads coordinates that only
  `RunModuleUMAP()` creates. The call is absent.
- **Effect:** Figure 3C cannot be produced, and its UMAP settings (hub genes,
  neighbours, minimum distance) are not documented.
- **Fix:** the call was added with the package defaults.
- **Status:** Partly fixed. The layout may differ from Figure 3C.
- **To confirm:** the parameters used for the paper.

### C3. Radar chart legend uses an undefined object

- **File, line:** `3_hdWGCNA.R`, 226
- **Problem:** `radar_df3` does not exist; the table is `radar_df`.
- **Effect:** the script stops after drawing the chart, without a legend.
- **Fix:** the legend uses the plotted gene names.
- **Status:** Fixed.
- **To confirm:** nothing.

### C4. Functions are used without their packages

- **File, lines:** `1_Seurat_Pipeline.R` 28, 31, 34; `4_Foxg1_Gata3_Network.R`
  83, 177; `6_Disease_Association.R` 15; all of script 2
- **Problem:** see the package table above. The scripts depend on packages and
  objects left in the session by earlier work.
- **Effect:** each script fails in a fresh R session.
- **Fix:** every script loads its packages, reads its inputs from disk and
  reports missing ones by name.
- **Status:** Fixed.
- **To confirm:** whether the Cao et al. object needs the Monocle package to be
  read. This could not be tested without the file.

### C5. Sample layers are joined before the otic subset is integrated

- **File, lines:** `1_Seurat_Pipeline.R` 192; `2_Subset_Clustering.R` 22-29
- **Problem:** in Seurat 5.1.0, `PrepSCTFindMarkers()` joins the count layers of
  the samples. SCTransform in script 2 then fits one model, and
  `HarmonyIntegration` has no groups to integrate. It fails with "contrasts can
  be applied only to factors with 2 or more levels".
- **Effect:** the E13.5 subset, and with it Figures 3, 4 and 6, cannot be
  produced by running script 1 and then script 2. The published run must have
  used an object with separate layers.
- **Fix:** the separate layers are restored after the marker tests, so the subset
  is integrated over the samples, like the full dataset.
- **Status:** Fixed, confirmed on the small test dataset. That the published run
  also integrated over samples is an assumption.
- **To confirm:** how the object was prepared for script 2, and which variable
  Harmony integrated over.

## Major

### M1. Undocumented selection of otic subclusters

- **File, lines:** `2_Subset_Clustering.R`, 33 and 46
- **Problem:** the otic cells are re-clustered and only subclusters 2 and 3 are
  kept before the E13.5 filter. The paper and Figure S8 describe a direct step
  from cluster C2 to E13.5.
- **Effect:** it defines the 2,095 cells on which every later result rests.
  A reader who follows the Methods would select other cells.
- **Fix:** the selection is kept, named in the configuration, and documented.
  The script writes a table of subclusters by stage and warns if the number of
  cells is not 2,095.
- **Status:** Documented.
- **To confirm:** the reason for choosing subclusters 2 and 3.

### M2. The Bonferroni filter is computed but not used

- **File, lines:** `4_Foxg1_Gata3_Network.R`, 30 and 42 (Foxg1), 124 and 136 (Gata3)
- **Problem:** the paper requires adjusted p < 0.05 and r > 0.15. The network is
  built from the unfiltered table with r > 0.15 only.
- **Effect:** none expected. With 2,095 cells, r = 0.15 gives p = 5.2e-12, which
  stays below 0.05 even after correction for 31,054 genes (1.6e-7).
- **Fix:** the original behaviour is kept. The script reports how many network
  genes miss the criterion.
- **Status:** Documented.
- **To confirm:** nothing.

### M3. Selection by cluster and module number

- **File, lines:** `1_Seurat_Pipeline.R` 206-215; `2_Subset_Clustering.R` 4, 46;
  `3_hdWGCNA.R` 111-120, 183-189; `4_Foxg1_Gata3_Network.R` 57, 151
- **Problem:** labels, subsets and module roles are tied to numbers that can
  change with package versions or random state.
- **Effect:** a rerun could label cells or modules wrongly without an error.
- **Fix:** the numbers are in the configuration. The scripts stop if the number
  of clusters or modules changes, or if Foxg1 or Gata3 is in another module.
- **Status:** Partly fixed. Two swapped groups are not detected automatically.
- **To confirm:** compare the markers with Figure 2E and Figure 3A after a rerun.

### M4. The number of principal components differs from the paper

- **File, line:** `1_Seurat_Pipeline.R`, 148
- **Problem:** the paper states 30 PCs; the code computes 50 and uses 1-30 for
  neighbours and UMAP. Harmony receives all 50.
- **Effect:** Harmony results can differ slightly between 30 and 50 input PCs.
- **Fix:** the value in the code is kept.
- **Status:** Documented.
- **To confirm:** the value used for the paper.

### M5. Clustering depends on a plotting step

- **File, line:** `1_Seurat_Pipeline.R`, 149
- **Problem:** the UMAP computed before integration looks unused; the plot that
  used it is commented out. It still matters: it leaves the random state from
  which Harmony starts. The script itself does not mention this.
- **Effect:** in a test, removing the call changed the cluster assignment. Anyone
  cleaning up the script could alter the results unknowingly.
- **Fix:** the call is kept and explained in a comment.
- **Status:** Fixed.
- **To confirm:** nothing.

### M6. Metacells depend on the last clustering

- **File, lines:** `3_hdWGCNA.R` 41-46; `2_Subset_Clustering.R` 74-77
- **Problem:** `MetacellsByGroups()` groups cells by `seurat_clusters` by
  default. That column holds the result of the last `FindClusters()` call. The
  calls for resolutions 0.1, 0.5 and 1 are commented out, but the paper reports
  0.1 and 0.5.
- **Effect:** metacells, and so the modules, differ if another resolution was
  run last.
- **Fix:** the resolution of the active line (0.03) always runs last.
- **Status:** Fixed according to the committed code.
- **To confirm:** which resolution was active before the network analysis.

### M7. Human to mouse conversion by letter case

- **File, line:** `6_Disease_Association.R`, 18
- **Problem:** symbols are converted by case, not by orthology.
- **Effect:** 8 of 148 ClinGen genes get a symbol that is absent from the data,
  for example `Kitlg` instead of `Kitl`.
- **Fix:** the conversion is kept. Affected genes are listed in
  [analysis-notes.md](analysis-notes.md), section 4.
- **Status:** Documented.
- **To confirm:** whether these genes belong to a module (needs `modules`).

### M8. ClinGen evidence level is ignored

- **File, lines:** `6_Disease_Association.R`, 15-21 and 82
- **Problem:** Disputed and Refuted associations are treated like Definitive ones.
- **Effect:** *Tmtc2* appears as an NSHL gene in Figure 6A although its only
  entry is Disputed.
- **Fix:** the gene list is kept; the output table now shows the classification.
- **Status:** Documented.
- **To confirm:** whether this was intended.

### M9. Overlap described as enrichment

- **File, line:** `6_Disease_Association.R`, 11
- **Problem:** no enrichment test is performed.
- **Effect:** readers may assume a statistical result.
- **Fix:** the refactored script and the README say "overlap".
- **Status:** Fixed in the documentation.
- **To confirm:** nothing.

### M10. GO background is the whole annotation

- **File, lines:** `5_Gene_Ontology.R`, 23-93 and 204-217
- **Problem:** no `universe` is given although the network was built from at most
  3,000 variable genes.
- **Effect:** p-values can be too small for tissue-specific terms.
- **Fix:** parameters are kept.
- **Status:** Documented.
- **To confirm:** nothing.

## Minor

| ID | File, lines | Problem | Effect | Fix | Status | To confirm |
|---|---|---|---|---|---|---|
| m1 | `1_Seurat_Pipeline.R` 18, 55 | Two relative `setwd()` calls; the second resolves inside the first folder | Runs only in one folder layout | Project-relative paths with `here` | Fixed | None |
| m2 | `1_...R` 219; `2_...R` 41, 84 | `saveRDS()` commented out | No restart; later scripts need a live session | Every step saves its result | Fixed | Whether the published objects still exist |
| m3 | `1_...R` 46; `2_...R` 5 | Metadata columns chosen by position | Breaks silently if columns change | Chosen by name; column 13 must be `day` because E10.5 and E12.5 occur only in Cao et al. | Fixed | Column name in the CDS object |
| m4 | `1_...R` 62-68 | Whole matrix read as a dense data frame | High memory use (24,344 x 31,054 for E9.5) | Read in blocks into a sparse matrix | Fixed, tested | None |
| m5 | `4_...R` 13-21, 107-115 | `rbind()` in a loop; target expression extracted for every gene | Slow | Vectorised; same values | Fixed, tested | None |
| m6 | `4_...R` 13, 20 | Empty table has column `Corr`, the filled one `Correlation` | None; `rbind()` keeps `Correlation` | One name | Fixed | None |
| m7 | `4_...R` 58, 152 | `[1:21, ]` adds `NA` rows if there are fewer genes | Plot error | `head()` | Fixed | None |
| m8 | `6_...R` 135 | Number of overlapping genes fixed at 35 | Wrong labels if the overlap changes | Derived from the data | Fixed | None |
| m9 | `6_...R` 30-31 | Heatmap has ten module columns; Figure 6B has eight | Figure differs from the code | Code version kept | Documented | How M8 and M10 were removed |
| m10 | `5_...R` 12-185; `7_...R` 89-216 | Same block repeated 9 and 8 times | Hard to maintain | Functions | Fixed | None |
| m11 | `7_...R` 68 | `seurat_clusters` overwritten by the plotting script | Changes the shared object | Separate column | Fixed | None |
| m12 | `3_...R` 10-12 | Packages loaded twice; `corrplot` unused | None | Removed | Fixed | None |
| m13 | All | `pdf()` calls mostly commented out | Figures not saved | Every figure is saved under its original name | Fixed | None |
| m14 | `README.md` | Script 6 was listed as `6_HL_Association.R` | Broken reference | README rewritten | Fixed | None |
| m15 | `4_...R` 79, 173 | No seed before the network layout | Node positions differ between runs; genes and edges do not | Seed set in every script | Fixed | None |
| m16 | `6_...R` 171-172 | Comments in Korean | Less accessible | English in the new script | Fixed | None |

## Recommendations (not implemented)

| ID | Suggestion | Affected files | Reason it was left open |
|---|---|---|---|
| R1 | Archive `CD_seu_harmony_sub2` and the module table (for example on Zenodo) | Data | Needs the authors' files; most valuable step for reproducibility |
| R2 | Identify clusters and modules by markers | Scripts 01-04 | Would change the published method |
| R3 | Use an orthologue table | Script 06 | Would change the gene list |
| R4 | Use the network genes as GO background | Script 05 | Would change the published p-values |
| R5 | Add a license | Repository | Needs agreement of the authors |
| R6 | Add code for Figures 1F, S2 and S3 | New scripts | The original code is not in the repository |

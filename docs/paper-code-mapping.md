# Paper to code mapping

Paper: Gil et al., *Int. J. Mol. Sci.* 2024, 25(23), 12700,
[doi:10.3390/ijms252312700](https://doi.org/10.3390/ijms252312700).

## Reproduction status

| Status | Meaning |
|---|---|
| Verified | Published values were recomputed and match |
| Partially verified | Some published values were recomputed and match |
| Code available, not executed | Code exists but was not run on the full published data |
| Experimental image | Microscopy or drawing; not produced by R code |
| External data required | Blocked by data that are not in this repository |
| Not available | No code in this repository |

No figure was regenerated from the full dataset, so none has the status
"Verified". Scripts marked "Code available, not executed" did run on a small
test dataset, which checks the software but not the published result
([reproducibility.md](reproducibility.md)).

## Main figures

| Figure | Panel | Analysis | Source script | Input object | Output | Reproduction status | Notes |
|---|---|---|---|---|---|---|---|
| 1 | A-E | Immunofluorescence of FOXG1 and GATA3, E9.5-E13.5 | None | Tissue sections | None | Experimental image | |
| 1 | F | Area quantification in ImageJ, t-test with rstatix | None | Image measurements | None | Not available | Neither measurements nor code are in the repository |
| 2 | A | UMAP by cell type | 01, 07 | `CD_seu_harmony` | `2_UMAP_Cell_Type_umap.pdf` | Code available, not executed | The input cell number (89,399) was confirmed |
| 2 | B | UMAP by dataset | 01, 07 | `CD_seu_harmony` | `1_UMAP_Ref_umap.pdf` | Code available, not executed | |
| 2 | C | UMAP by stage | 01, 07 | `CD_seu_harmony` | `3_UMAP_Stage_umap.pdf` | Code available, not executed | |
| 2 | D | Expression of eight markers | 01, 07 | `CD_seu_harmony` | `5_Feature_marker_vertical_umap.pdf` | Code available, not executed | Genes and colours match the code |
| 2 | E | Dot plot of top five markers | 01, 07 | `CD_seu_harmony`, `top_markers.csv` | `4_DotPlot_umap.pdf` | Code available, not executed | C4 shows four genes because Fabp7 is already listed for C1, as the code implies |
| 3 | A | Module eigengenes and hub genes | 03 | `CD_seu_harmony_sub2` | `Modules_feature_plot.pdf`, `Modules_top_genes.pdf` | Code available, not executed | Module colours match the code |
| 3 | B | Radar chart of kME values | 03 | Module table | `module_score_foxg1_gata3_radar.pdf` | Code available, not executed | Legend bug in the original (C3) |
| 3 | C | Hub gene network UMAP | 03 | Network object | `Module_UMAP_OV.pdf` | Code available, not executed | Original lacks `RunModuleUMAP()` (C2); layout parameters unknown |
| 4 | A | Foxg1 and Gata3 blended UMAP | 07 | `CD_seu_harmony_sub2` | `15_Feature_UMAP_Foxg1_Gata3.pdf` | Code available, not executed | |
| 4 | B | Foxg1 network, 20 partners | 04 | Network object | `Foxg1_network_box_padding.pdf` | Code available, not executed | Original stops at line 54 (C1) |
| 4 | C | Gata3 network, 20 partners | 04 | Network object | `Gata3_network_box_padding.pdf` | Code available, not executed | Original stops at line 148 (C1) |
| 4 | D | GO terms, Foxg1 network | 05 | `network_genes_Foxg1.csv` | `Dotplot_Foxg1_Gata3.pdf` | Code available, not executed | Uses 50 genes, not the 20 drawn (D5) |
| 4 | E | GO terms, Gata3 network | 05 | `network_genes_Gata3.csv` | `Dotplot_Foxg1_Gata3.pdf` | Code available, not executed | Uses 50 genes, not the 20 drawn (D5) |
| 5 | A-D | Immunofluorescence of OTX2, SOX2, SOX9, JAG1 | None | Tissue sections | None | Experimental image | |
| 6 | A | Hearing-loss genes and diseases by module | 06 | `modules.csv`, ClinGen table | `Disease_term_genes_binary.pdf` | Partially verified | All gene-disease pairs of the 35 genes were recomputed from the ClinGen table; module membership was not |
| 6 | B | Z-scored kME values | 06 | `modules.csv` | `HL_heatmap_kME.pdf` | Code available, not executed | The figure shows eight modules, the code ten (D6) |
| 6 | C | Summary drawing | None | None | None | Experimental image | Drawing, not code output |

## Supplementary material

| Item | Analysis | Source script | Reproduction status | Notes |
|---|---|---|---|---|
| Figure S1 | Serial sections, E13.5 | None | Experimental image | |
| Figure S2 | QC violin plots, cell proportions | None | Not available | The underlying Sun et al. cell counts were recomputed |
| Figure S3A | Clustering at three resolutions | 02 | Code available, not executed | Resolutions 0.1 and 0.5 are commented out in the original |
| Figure S3B-E | UMAPs, marker plots, marker dot plot | None | Not available | |
| Figure S4 | Soft power and dendrogram | 03 | Code available, not executed | |
| Figure S5 | Hub gene network per module | 03 | Code available, not executed | |
| Figure S6 | GO terms of modules M1-M9 | 05 | Code available, not executed | M10 is absent from both figure and code |
| Figure S7 | Correlation of 35 hearing-loss genes | 06 | Code available, not executed | |
| Figure S8 | Workflow drawing | None | Experimental image | Drawing; same image as `Foxg1_Pipeline2` |
| Table S1 | Hearing-loss genes in modules | 06 | Partially verified | See Figure 6A |

## Differences between paper and code

The published record and the original code are left as they are.

| ID | Topic | Paper | Original code | Assessment |
|---|---|---|---|---|
| D1 | E13.5 subset | E13.5 cells of cluster C2 (Methods 4.5, Figure S8) | C2 is re-clustered, subclusters 2 and 3 are kept, then E13.5 is selected (script 2, lines 4-47) | A selection step is missing from the paper |
| D2 | Principal components | 30 | 50 computed, 1-30 used for neighbours and UMAP (script 1, lines 148-149, 174) | Small effect possible through Harmony |
| D3 | Network gene filter | Adjusted p < 0.05 and r > 0.15 | r > 0.15 only (script 4, lines 42 and 136) | No effect expected with 2,095 cells |
| D4 | Subclustering resolutions | 0.03, 0.1 and 0.5 | Only 0.03 is active (script 2, lines 74-77) | Matters because metacells use the last clustering |
| D5 | GO input in Figure 4D-E | "Genes included in the network" | Top 50 correlated module genes (script 5, lines 204 and 211) | The gene ratios in the figure fit about 48 and 47 annotated genes, which agrees with the code |
| D6 | Modules in Figure 6B | Eight columns, without M8 and M10 | Ten columns (script 6, lines 30-31) | The figure was edited or made with other code |
| D7 | Heatmap package | ComplexHeatmap 2.21.1 | pheatmap (script 6, line 165) | Figure S7 may come from other code |
| D8 | hdWGCNA version | 0.3.03 | README: 0.3.02 | Unresolved |
| D9 | clusterProfiler version | 4.12.0 | README: 4.13.4 | Unresolved |
| D10 | org.Mm.eg.db version | 3.19.1 | README: 3.20.0 | Unresolved; affects GO annotations |
| D11 | Hearing-loss "enrichment" | Term used in the heading of 4.9 | Gene overlap without a test | Wording |
| D12 | Integration of the subset | "Harmony integration was performed" (Results 2.3) | Fails after script 1, because the sample layers have been joined (C5) | The published run used another object state |
| D13 | Data availability | On request from the corresponding author | Inputs are public datasets | Processed objects are not public |

Within the paper itself, Results 2.3 cites Figure S3A-G, but the published
Figure S3 has panels A-E.

## Author information

The paper gives the repository as `github.com/YJkil/Cochlear_Duct`. This address
redirects to `github.com/Yongjin-Gil/Cochlear_Duct`. The analysis scripts moved
from the repository root to `original/`, so direct links to a script on the
default branch would break; no such link appears in the paper.

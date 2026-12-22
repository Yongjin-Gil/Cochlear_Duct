# Results

The scripts write everything here except figures. Generated files are ignored
by Git; no result file from the published analysis is available in this
repository.

| Path | Created by | Content |
|---|---|---|
| `objects/CD_seu_clustered.rds` | 01 | Integrated cells before annotation |
| `objects/CD_seu_harmony.rds` | 01 | Integrated, annotated cells |
| `objects/CD_seu_harmony_sub1.rds` | 02 | Otic epithelial cells, all stages |
| `objects/CD_seu_harmony_sub2.rds` | 02 | E13.5 otic epithelial cells |
| `objects/CD_seu_hdwgcna.rds` | 03 | E13.5 cells with the co-expression network |
| `tables/qc_cells.csv` | 01 | Cells before and after filtering |
| `tables/cluster_markers.csv`, `top_markers.csv` | 01 | Cluster markers |
| `tables/subset_cells.csv` | 02 | Otic subclusters by stage |
| `tables/soft_power.csv`, `modules.csv`, `hub_genes.csv`, `radar_kme.csv` | 03 | Network results |
| `tables/correlation_<gene>.csv` | 04 | Correlation with Foxg1 or Gata3, all genes |
| `tables/network_genes_<gene>.csv` | 04 | Ranked network genes |
| `tables/go_bp_<set>.csv`, `unmapped_symbols.csv` | 05 | GO enrichment |
| `tables/hearing_loss_*.csv` | 06 | ClinGen overlap, kME Z-scores, correlations |
| `TOM/` | 03 | Topological overlap matrix |
| `session_info/<step>.txt` | all | Package versions; also marks a step as finished |

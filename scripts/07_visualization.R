# UMAPs, marker dot plot and feature plots.
# Input:  CD_seu_harmony.rds, CD_seu_harmony_sub2.rds, top_markers.csv
# Output: Figure 2A-E and Figure 4A panels
# Paper:  Figure 2, Figure 4A

source(here::here("scripts", "00_setup.R"))
load_packages(c("Seurat", "ggplot2", "cowplot"))

cochlea <- read_object("CD_seu_harmony", config, "01_seurat_pipeline.R")
top_markers <- read_table("top_markers.csv", config, "01_seurat_pipeline.R")

# One colour per cluster, C0 to C7; the marker plots reuse the same colours.
cluster_colors <- c(
  "#E41A1C", "#FF7F00", "#377EB8", "#4DAF4A",
  "#984EA3", "#A65628", "#F781BF", "#66C2A5"
)
stage_colors <- c("#E41A1C", "#FF7F00", "#377EB8", "#4DAF4A", "#984EA3")
marker_genes <- c(
  "Col1a2", "Sox2", "Epcam", "Dcx", "Plp1", "Hba-a1", "Ramp2", "Fcer1g"
)

# Figure 2A-C: UMAPs ----------------------------------------------------------

save_pdf(
  plot_umap_groups(cochlea, "ref", c("#E41A1C", "#377EB8"), "Reference"),
  "1_UMAP_Ref_umap.pdf", 7, 7, config
)
save_pdf(
  plot_umap_groups(
    cochlea, "Cell_type", cluster_colors, "Cell Type",
    axis_size = 10, title_size = 10
  ),
  "2_UMAP_Cell_Type_umap.pdf", 7, 7, config
)
save_pdf(
  plot_umap_groups(cochlea, "day", stage_colors, "Stage"),
  "3_UMAP_Stage_umap.pdf", 7, 7, config
)

# Figure 2E: top markers per cluster ------------------------------------------

cochlea$cluster_label <- paste0("C", cochlea$seurat_clusters)
marker_plot <- DotPlot(
  cochlea,
  assay = "SCT", features = top_markers$gene, group.by = "cluster_label"
) +
  theme(
    axis.line = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.2),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5)
  ) +
  scale_color_gradient(low = "white", high = "black") +
  coord_flip()
save_pdf(marker_plot, "4_DotPlot_umap.pdf", 5, 7, config)

# Figure 2D: one marker per cluster -------------------------------------------

require_genes(marker_genes, rownames(cochlea), "the SCT assay")
feature_plots <- Map(
  function(gene, color) plot_umap_gene(cochlea, gene, color),
  marker_genes, cluster_colors
)
save_pdf(
  plot_grid(plotlist = feature_plots, ncol = 4, nrow = 2),
  "5_Feature_marker_vertical_umap.pdf", 28, 14, config
)
rm(cochlea, feature_plots)

# Figure 4A: Foxg1 and Gata3 in E13.5 otic epithelial cells -------------------

otic <- read_object("CD_seu_harmony_sub2", config, "02_subset_clustering.R")
blend_plot <- FeaturePlot(
  otic,
  features = c("Foxg1", "Gata3"), blend = TRUE, blend.threshold = 1,
  reduction = "umap_harmony", pt.size = 0.005,
  cols = c("lightgrey", "#E41A1C", "#4DAF4A")
)
save_pdf(blend_plot, "15_Feature_UMAP_Foxg1_Gata3.pdf", 12, 3, config)

write_session_info("07_visualization", config)

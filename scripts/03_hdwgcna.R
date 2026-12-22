# Co-expression network analysis of the E13.5 otic epithelial cells.
# Input:  CD_seu_harmony_sub2.rds
# Output: CD_seu_hdwgcna.rds, module, hub-gene and soft-power tables, figures
# Paper:  Results 2.4, Methods 4.6, Figure 3, Figures S4-S5

source(here::here("scripts", "00_setup.R"))
# hdWGCNA looks up functions such as bicor() by name, so WGCNA is attached.
load_packages(c(
  "Seurat", "dplyr", "ggplot2", "cowplot", "patchwork", "igraph", "WGCNA",
  "hdWGCNA", "UCell", "fmsb", "withr"
))
theme_set(theme_cowplot())
settings <- config$wgcna
module_colors <- unlist(config$module_colors)

otic <- read_object("CD_seu_harmony_sub2", config, "02_subset_clustering.R")
set.seed(config$seed)
enableWGCNAThreads(nThreads = settings$threads)

# Metacells and expression matrix ---------------------------------------------

otic <- SetupForWGCNA(otic, wgcna_name = settings$name)
otic <- MetacellsByGroups(
  otic,
  reduction = "umap_harmony",
  k = settings$metacell_k,
  max_shared = settings$metacell_max_shared
)
otic <- NormalizeMetacells(otic)
otic <- SetDatExpr(otic, assay = "SCT")

# Network construction --------------------------------------------------------

otic <- TestSoftPowers(otic, networkType = settings$network_type)
write_table(GetPowerTable(otic), "soft_power.csv", config)
save_pdf(
  wrap_plots(PlotSoftPowers(otic), ncol = 2),
  "Soft_Power.pdf", 10, 9, config
)

# No soft power is passed: hdWGCNA takes the lowest one with model fit >= 0.8.
# hdWGCNA stores the matrix path relative to the working directory, so the call
# runs inside the output folder.
otic <- withr::with_dir(
  ensure_dir(project_path(config$paths$tom)),
  ConstructNetwork(
    otic,
    tom_name = settings$name, tom_outdir = ".", overwrite_tom = TRUE
  )
)
save_pdf(
  function() PlotDendrogram(otic, main = "CD hdWGCNA Dendrogram"),
  "Module_dendrogram.pdf", 10, 2.5, config
)

# Module eigengenes and connectivity ------------------------------------------

otic <- ScaleData(otic, features = VariableFeatures(otic))
otic <- ModuleEigengenes(otic)
otic <- ModuleConnectivity(otic)
otic <- ResetModuleNames(otic, new_name = settings$module_prefix)

# Saved before the check, so that a changed network can be inspected.
write_table(GetModules(otic), "modules.csv", config)
found <- setdiff(levels(GetModules(otic)$module), "grey")
if (!setequal(found, names(module_colors))) {
  stop(
    "Found modules ", paste(found, collapse = ", "), " but colours exist for ",
    paste(names(module_colors), collapse = ", "),
    ". Module numbers of the published run do not apply to this network.",
    call. = FALSE
  )
}
otic <- ResetModuleColors(otic, as.list(module_colors))

modules <- GetModules(otic)
write_table(modules, "modules.csv", config)
write_table(
  GetHubGenes(otic, n_hubs = settings$n_hubs), "hub_genes.csv", config
)
save_pdf(PlotKMEs(otic, ncol = 5), "Modules_top_genes.pdf", 12, 4.5, config)

otic <- ModuleExprScore(
  otic,
  n_genes = settings$n_score_genes, method = "UCell"
)

# Module figures --------------------------------------------------------------

save_pdf(
  wrap_plots(ModuleFeaturePlot(
    otic,
    features = "hMEs", order = TRUE, reduction = "umap_harmony",
    plot_ratio = 1.3, point_size = 0.7
  ), ncol = 5),
  "Modules_feature_plot.pdf", 20, 15, config
)
ensure_dir(project_path(config$paths$figures))
ModuleNetworkPlot(
  otic,
  outdir = project_path(config$paths$figures, "ModuleNetworks")
)

# ModuleUMAPPlot() needs RunModuleUMAP(), which the original script lacks. The
# package defaults used here may differ from the settings behind Figure 3C.
otic <- RunModuleUMAP(otic)
save_pdf(
  function() {
    ModuleUMAPPlot(
      otic,
      edge.alpha = 1,
      sample_edges = TRUE,
      edge_prop = settings$umap_edge_prop,
      label_hubs = 0,
      keep_grey_edges = FALSE,
      return_graph = FALSE
    )
  },
  "Module_UMAP_OV.pdf", 7, 7, config
)

# Radar chart of kME values ---------------------------------------------------

radar_genes <- unlist(config$wgcna$radar_genes)
require_genes(radar_genes, modules$gene_name, "the co-expression network")

# Axis order of Figure 3B, with grey between M7 and M8.
module_axes <- append(names(module_colors), "grey", after = 7)
radar <- modules[
  match(radar_genes, modules$gene_name), paste0("kME_", module_axes)
]
dimnames(radar) <- list(
  radar_genes,
  sub("grey", "Grey", sub("^CD-", "", module_axes))
)
radar[] <- lapply(radar, pmax, 0)
write_table(cbind(Gene = radar_genes, radar), "radar_kme.csv", config)

radar_colors <- c(
  "#FF9999", "#4DAF4A", "#FF7F00", "#E41A1C", "#33CCCC", "#6666CC"
)[seq_along(radar_genes)]
save_pdf(
  function() {
    # fmsb reads the axis maximum and minimum from the first two rows.
    radarchart(
      rbind(max = 1, min = 0, radar),
      axistype = 1, pcol = radar_colors, pfcol = alpha(radar_colors, 0.3),
      plwd = 3, plty = 1, cglcol = "grey", cglty = 1, axislabcol = "grey",
      caxislabels = seq(0, 100, 25), cglwd = 0.6, vlcex = 1.4
    )
    legend(
      x = 1.3, y = 1, legend = radar_genes, bty = "n", pch = 20,
      col = radar_colors, text.col = "black", cex = 1.2, pt.cex = 3
    )
  },
  "module_score_foxg1_gata3_radar.pdf", 8, 6, config
)

save_object(otic, "CD_seu_hdwgcna", config)
write_session_info("03_hdwgcna", config)

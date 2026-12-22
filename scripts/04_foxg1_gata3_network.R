# Genes correlated with Foxg1 and Gata3, and their co-expression networks.
# Input:  CD_seu_hdwgcna.rds
# Output: correlation_<gene>.csv, network_genes_<gene>.csv, network figures
# Paper:  Results 2.5, Methods 4.7, Figure 4B-C

source(here::here("scripts", "00_setup.R"))
load_packages(c("Seurat", "hdWGCNA", "ggraph", "ggrepel", "igraph"))
settings <- config$network

otic <- read_object("CD_seu_hdwgcna", config, "03_hdwgcna.R")
modules <- GetModules(otic)
counts <- GetAssayData(otic, assay = "SCT", layer = "counts")

for (target in names(settings$targets)) {
  log_step("Correlating ", target, " with ", nrow(counts), " genes")
  correlations <- correlate_with_gene(counts, target)
  write_table(
    correlations[order(correlations$Bon_P), ],
    paste0("correlation_", target, ".csv"), config
  )

  genes <- select_network_genes(
    correlations, modules, target,
    target_modules = settings$targets[[target]],
    min_correlation = settings$min_correlation
  )
  # The paper also requires a Bonferroni-adjusted p < 0.05. The original code
  # did not apply it to the network, so exceptions are reported, not removed.
  not_significant <- sum(genes$Bon_P >= settings$alpha)
  log_step(
    target, ": ", nrow(genes), " network genes, ", not_significant,
    " with adjusted p >= ", settings$alpha
  )
  write_table(genes, paste0("network_genes_", target, ".csv"), config)

  # The target is the first row, followed by its strongest partners.
  shown <- head(genes, settings$n_partners + 1)
  save_pdf(
    plot_gene_network(shown, target, unlist(config$module_colors)),
    paste0(target, "_network_box_padding.pdf"), 5, 5, config
  )
}

write_session_info("04_foxg1_gata3_network", config)

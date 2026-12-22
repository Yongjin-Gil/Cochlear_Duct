# GO Biological Process enrichment of modules and of the two gene networks.
# Input:  modules.csv, network_genes_<gene>.csv
# Output: go_bp_<set>.csv, unmapped_symbols.csv, dot plots
# Paper:  Methods 4.8, Figure 4D-E, Figure S6

source(here::here("scripts", "00_setup.R"))
load_packages(c("clusterProfiler", "enrichplot", "org.Mm.eg.db", "ggplot2"))
settings <- config$go

# No universe is given, as in the original: the background is every mouse gene
# annotated to a BP term, not the genes tested in the network.
run_go <- function(genes, name) {
  result <- enrichGO(
    gene = genes,
    OrgDb = org.Mm.eg.db,
    keyType = "SYMBOL",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = settings$p_cutoff,
    qvalueCutoff = settings$q_cutoff
  )
  terms <- if (is.null(result)) data.frame() else as.data.frame(result)
  log_step(name, ": ", length(genes), " genes, ", nrow(terms), " GO terms")
  write_table(terms, paste0("go_bp_", name, ".csv"), config)
  if (nrow(terms) == 0) NULL else result
}

run_go_sets <- function(gene_sets, colors, titles) {
  plots <- lapply(names(gene_sets), function(name) {
    result <- run_go(gene_sets[[name]], name)
    if (!is.null(result)) {
      plot_go_terms(
        result, colors[[name]], titles[[name]], settings$show_category
      )
    }
  })
  Filter(Negate(is.null), plots)
}

modules <- read_table("modules.csv", config, "03_hdwgcna.R")
module_sets <- split(modules$gene_name, modules$module)
missing <- setdiff(settings$modules, names(module_sets))
if (length(missing) > 0) {
  stop("Modules not found: ", paste(missing, collapse = ", "), call. = FALSE)
}
module_sets <- module_sets[unlist(settings$modules)]

targets <- names(config$network$targets)
network_sets <- lapply(setNames(targets, targets), function(target) {
  genes <- read_table(
    paste0("network_genes_", target, ".csv"),
    config, "04_foxg1_gata3_network.R"
  )
  head(genes$Gene, settings$n_network_genes)
})

# Record the symbols that the annotation database does not contain.
all_sets <- c(module_sets, network_sets)
known <- keys(org.Mm.eg.db, keytype = "SYMBOL")
unmapped <- do.call(rbind, lapply(names(all_sets), function(name) {
  genes <- setdiff(all_sets[[name]], known)
  data.frame(set = rep(name, length(genes)), gene = genes)
}))
write_table(unmapped, "unmapped_symbols.csv", config)

module_plots <- run_go_sets(
  module_sets, config$module_colors, setNames(nm = names(module_sets))
)
if (length(module_plots) > 0) {
  save_pdf(module_plots, "Dotplot_module.pdf", 6.5, 8, config)
}

network_plots <- run_go_sets(
  network_sets, settings$network_colors,
  setNames(paste0("Biological Process (", targets, " Network)"), targets)
)
if (length(network_plots) > 0) {
  save_pdf(network_plots, "Dotplot_Foxg1_Gata3.pdf", 6, 8, config)
}

write_session_info("05_gene_ontology", config)

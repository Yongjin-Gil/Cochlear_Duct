# Overlap of ClinGen hearing-loss genes with the co-expression modules.
# This is a gene overlap; neither the original code nor this script runs an
# enrichment test.
# Input:  CD_seu_hdwgcna.rds, modules.csv, Hearing_Loss_Genes_Clingen.csv
# Output: hearing_loss_*.csv, two heatmaps and a correlation matrix
# Paper:  Results 2.7, Methods 4.9, Figure 6A-B, Figure S7, Table S1

source(here::here("scripts", "00_setup.R"))
load_packages(c("Seurat", "dplyr", "ggplot2", "readr", "reshape2", "pheatmap"))
module_names <- names(config$module_colors)

# Match ClinGen genes to the modules ------------------------------------------

clingen <- read_csv(
  require_file(project_path(config$paths$clingen_csv), "the ClinGen table"),
  show_col_types = FALSE
) |>
  filter(!is.na(Gene)) |>
  rename(Disease = "Curated Disease Association") |>
  mutate(Human_symbol = Gene, Gene = human_to_mouse_title_case(Gene))

modules <- read_table("modules.csv", config, "03_hdwgcna.R")
# read.csv() turns "kME_CD-M1" into "kME_CD.M1"; restore the module names.
colnames(modules) <- sub("^kME_CD\\.", "kME_CD-", colnames(modules))
kme_columns <- paste0("kME_", module_names)
require_columns(modules, kme_columns, "modules.csv")

# Genes in the grey (unassigned) module are left out, as in the original.
overlap <- modules |>
  filter(gene_name %in% clingen$Gene, module %in% module_names) |>
  mutate(module = factor(module, levels = module_names)) |>
  arrange(module)
if (nrow(overlap) < 2) {
  stop("Fewer than two ClinGen genes overlap the modules.", call. = FALSE)
}
log_step(nrow(overlap), " ClinGen genes overlap the modules")

clingen |>
  inner_join(
    overlap |> select(gene_name, module),
    by = c(Gene = "gene_name")
  ) |>
  select(Gene, Human_symbol, module, Disease, Inheritance, Classification) |>
  arrange(module, Gene) |>
  write_table("hearing_loss_overlap.csv", config)

# Z-scored kME heatmap --------------------------------------------------------

# The Z-score is computed over all genes and modules together.
kme <- melt(
  overlap,
  id.vars = c("gene_name", "module"), measure.vars = kme_columns
) |>
  na.omit() |>
  mutate(
    value_zscore = z_score(value),
    variable = factor(sub("^kME_", "", variable), levels = module_names)
  )
write_table(kme, "hearing_loss_kme_zscore.csv", config)

kme_plot <- ggplot(kme, aes(variable, gene_name, fill = value_zscore)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_viridis_c(option = "viridis") +
  labs(
    title = "Heatmap of kME Values", x = "kME",
    y = "Genes (Grouped by Module)", fill = "Z-Score"
  ) +
  heatmap_theme(text_size = 10, x_vjust = 0.4, y_vjust = 0.4) +
  facet_grid(rows = vars(module), scales = "free_y", space = "free_y")
save_pdf(kme_plot, "HL_heatmap_kME.pdf", 4.8, 10, config)

# Gene-disease heatmap --------------------------------------------------------

associations <- clingen |>
  filter(Gene %in% overlap$gene_name) |>
  distinct(Gene, Disease)
disease_grid <- expand.grid(
  Gene = unique(associations$Gene),
  Disease = sort(unique(associations$Disease)),
  stringsAsFactors = FALSE
) |>
  left_join(mutate(associations, Match = 1), by = c("Gene", "Disease")) |>
  mutate(
    Match = coalesce(Match, 0),
    module = overlap$module[match(Gene, overlap$gene_name)]
  )

disease_plot <- ggplot(disease_grid, aes(Disease, Gene, fill = factor(Match))) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_manual(values = c("0" = "gray", "1" = "black"), name = "Match") +
  heatmap_theme(text_size = 9, x_vjust = 1, y_vjust = 0.5) +
  facet_grid(rows = vars(module), scales = "free_y", space = "free_y") +
  NoLegend()
save_pdf(disease_plot, "Disease_term_genes_binary.pdf", 4.5, 10, config)

# Pairwise expression correlation ---------------------------------------------

otic <- read_object("CD_seu_hdwgcna", config, "03_hdwgcna.R")
expression <- FetchData(otic, vars = overlap$gene_name)
correlation <- stats::cor(expression, method = "pearson")
write_table(
  data.frame(Gene = rownames(correlation), correlation, check.names = FALSE),
  "hearing_loss_correlation.csv", config
)

shown_modules <- as.character(unique(overlap$module))
save_pdf(
  function() {
    pheatmap(
      correlation,
      annotation_row = data.frame(
        module = as.character(overlap$module),
        row.names = overlap$gene_name
      ),
      annotation_colors = list(
        module = unlist(config$module_colors)[shown_modules]
      ),
      clustering_distance_rows = "euclidean",
      clustering_distance_cols = "euclidean",
      clustering_method = "complete",
      display_numbers = TRUE,
      number_format = "%.2f",
      main = "Pairwise Gene Expression Correlation"
    )
  },
  "HL_genes_Correlation_matrix.pdf", 12, 11, config
)

write_session_info("06_disease_association", config)

# Re-cluster the otic epithelial cells, then the E13.5 otic epithelial cells.
# Input:  CD_seu_harmony.rds
# Output: CD_seu_harmony_sub1.rds, CD_seu_harmony_sub2.rds, subset_cells.csv
# Paper:  Results 2.3, Methods 4.5, Figure S3

source(here::here("scripts", "00_setup.R"))
load_packages(c("Seurat", "harmony", "glmGamPoi"))

cochlea <- read_object("CD_seu_harmony", config, "01_seurat_pipeline.R")
if (length(Layers(cochlea[["RNA"]], search = "counts")) < 2) {
  stop(
    "The RNA assay has a single count layer, so Harmony has no samples to ",
    "integrate. Repeat 01_seurat_pipeline.R.",
    call. = FALSE
  )
}
resolution_column <- paste0("SCT_snn_res.", config$integration$resolution)

select_cells <- function(object, keep, description) {
  if (!any(keep)) {
    stop("No cells left after selecting ", description, call. = FALSE)
  }
  log_step(description, ": ", sum(keep), " of ", ncol(object), " cells")
  object[, keep]
}

# Subset 1: otic epithelial cells, all stages ---------------------------------

otic <- select_cells(
  cochlea,
  as.character(cochlea$Cell_type) == config$subset$otic_cell_type,
  config$subset$otic_cell_type
)
rm(cochlea)
# The original dropped this column by position (9) before re-clustering.
otic[[resolution_column]] <- NULL
otic <- recluster_subset(otic, config)
save_object(otic, "CD_seu_harmony_sub1", config)

# Subset 2: selected otic clusters at E13.5 -----------------------------------

subclusters <- as.character(otic[[resolution_column]][[1]])
subset_cells <- as.data.frame(
  table(subcluster = subclusters, day = otic$day),
  responseName = "cells"
)
write_table(subset_cells, "subset_cells.csv", config)
unknown <- setdiff(config$subset$otic_subclusters, subclusters)
if (length(unknown) > 0) {
  stop(
    "Otic subclusters not found: ", paste(unknown, collapse = ", "),
    ". Available: ", paste(sort(unique(subclusters)), collapse = ", "),
    call. = FALSE
  )
}

otic_e13 <- select_cells(
  otic,
  subclusters %in% config$subset$otic_subclusters &
    as.character(otic$day) %in% config$subset$stage,
  paste("Selected otic subclusters at", config$subset$stage)
)
rm(otic)
warn_if_count_differs(
  ncol(otic_e13), config$subset$expected_cells, "E13.5 otic epithelial cells"
)
otic_e13 <- recluster_subset(
  otic_e13, config,
  extra_resolutions = config$subset$extra_resolutions
)

save_object(otic_e13, "CD_seu_harmony_sub2", config)
write_session_info("02_subset_clustering", config)

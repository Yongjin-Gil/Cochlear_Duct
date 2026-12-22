# nolint start: object_name_linter. The names come from the original scripts.
# Compare refactored results with the code in original/ on the smoke dataset.
#
#   COCHLEAR_CONFIG=tests/smoke/analysis.yml \
#     Rscript tests/smoke/compare_with_original.R <1|2|3|5|6>
#
# Requires a finished smoke run. Each part runs the original lines on the same
# input and the same random seed. Only labels and numbers that depend on the
# dataset (cluster numbers, module names) are replaced; see `run_lines()`.

source(here::here("scripts", "00_setup.R"))
part <- commandArgs(trailingOnly = TRUE)[1]
grDevices::pdf(NULL)

# Run original lines in the global environment after optional replacements.
run_lines <- function(script, lines, replace = character()) {
  path <- here::here("original", script)
  code <- readLines(path, encoding = "UTF-8", warn = FALSE)[lines]
  for (old in names(replace)) {
    stopifnot(any(grepl(old, code, fixed = TRUE)))
    code <- gsub(old, replace[[old]], code, fixed = TRUE)
  }
  eval(parse(text = code, keep.source = FALSE), globalenv())
}

check <- function(label, refactored, original, tolerance = 1e-8) {
  result <- all.equal(
    refactored, original,
    tolerance = tolerance, check.attributes = FALSE
  )
  cat(if (isTRUE(result)) "SAME   " else "DIFFERS", label, "\n")
  if (!isTRUE(result)) {
    print(utils::head(result))
    failed <<- TRUE
  }
}
failed <- FALSE

compare_seurat <- function(refactored, original, embedding = "umap_harmony") {
  check("cells", colnames(refactored), colnames(original))
  check(
    "clusters", as.character(refactored$seurat_clusters),
    as.character(original$seurat_clusters)
  )
  check(
    "variable features", Seurat::VariableFeatures(refactored),
    Seurat::VariableFeatures(original)
  )
  check(
    "UMAP coordinates", Seurat::Embeddings(refactored, embedding),
    Seurat::Embeddings(original, embedding)
  )
}

clusters_as_r <- function(values) {
  paste0("c(", paste(values, collapse = ", "), ")")
}

if (part == "1") {
  load_packages(c("Seurat", "tidyverse", "harmony", "Matrix", "glmGamPoi"))
  library(Biobase)
  Cao_auditory_raw <- readRDS(project_path(config$paths$cao_cds))
  # The mock metadata has fewer columns than the CDS object, so the stage is
  # column 5 instead of 13.
  run_lines("1_Seurat_Pipeline.R", 28:47, c("c(1:3,13)" = "c(1:3,5)"))
  run_lines("1_Seurat_Pipeline.R", 61:71)
  Sun_seus <- lapply(config$sun_samples, function(sample) {
    object <- create_seurat_object(
      project_path(config$paths$sun_dir, sample$file)
    )
    object$day <- sample$day
    object$ref <- "Sun_2022"
    object
  })
  CD_seu <- merge(x = Cao_seu, y = Sun_seus, merge.data = TRUE)
  # A different seed on purpose: Seurat sets its own seeds before Harmony.
  set.seed(config$seed + 1)
  run_lines("1_Seurat_Pipeline.R", c(131, 135, 142:189))
  future::plan("multisession", workers = config$markers$workers)
  run_lines("1_Seurat_Pipeline.R", 192:203)
  future::plan("sequential")
  compare_seurat(
    read_object("CD_seu_harmony", config, "script 01"), CD_seu_harmony
  )
  check(
    "top marker genes",
    read_table("top_markers.csv", config, "script 01")$gene, top5$gene
  )
} else if (part == "2") {
  load_packages(c("Seurat", "tidyverse", "harmony", "glmGamPoi"))
  CD_seu_harmony <- read_object("CD_seu_harmony", config, "script 01")
  set.seed(config$seed + 1)
  number <- match(config$subset$otic_cell_type, config$cell_types) - 1
  run_lines("2_Subset_Clustering.R", 4:36, c("c(2)" = clusters_as_r(number)))
  compare_seurat(
    read_object("CD_seu_harmony_sub1", config, "script 02"),
    CD_seu_harmony_sub1
  )
  run_lines(
    "2_Subset_Clustering.R", 46:80,
    c("c(2, 3)" = clusters_as_r(config$subset$otic_subclusters))
  )
  compare_seurat(
    read_object("CD_seu_harmony_sub2", config, "script 02"),
    CD_seu_harmony_sub2
  )
} else if (part == "3") {
  CD_seu_harmony_sub2 <- read_object("CD_seu_harmony_sub2", config, "02")
  setwd(ensure_dir(tempfile("original")))
  # Up to the module names; colours and figures depend on the module count.
  run_lines("3_hdWGCNA.R", c(2:15, 18:108))
  modules <- GetModules(CD_seu_harmony_sub2)
  refactored <- GetModules(read_object("CD_seu_hdwgcna", config, "script 03"))
  check("genes", refactored$gene_name, modules$gene_name)
  check(
    "module assignment", as.character(refactored$module),
    as.character(modules$module)
  )
  check("kME values", refactored[, -(1:3)], modules[, -(1:3)])
  outcome <- try(run_lines("3_hdWGCNA.R", 167:175), silent = TRUE)
  cat(
    "Original ModuleUMAPPlot() without RunModuleUMAP():",
    if (inherits(outcome, "try-error")) "fails\n" else "runs\n"
  )
} else if (part == "5") {
  load_packages(c("clusterProfiler", "org.Mm.eg.db", "hdWGCNA"))
  modules <- GetModules(read_object("CD_seu_hdwgcna", config, "script 03"))
  run_lines("5_Gene_Ontology.R", c(12:14, 23:45))
  for (name in intersect(c("CD-M1", "CD-M2", "CD-M3"), config$go$modules)) {
    original <- as.data.frame(get(paste0(sub("CD-", "", name), "_BP")))
    refactored <- read_table(paste0("go_bp_", name, ".csv"), config, "05")
    check(paste(name, "GO terms"), refactored$ID, original$ID)
    check(paste(name, "p-values"), refactored$p.adjust, original$p.adjust)
  }
} else if (part == "6") {
  load_packages(c("Seurat", "hdWGCNA", "readr"))
  CD_seu_harmony_sub2 <- read_object("CD_seu_hdwgcna", config, "script 03")
  modules <- GetModules(CD_seu_harmony_sub2)
  file.copy(
    project_path(config$paths$clingen_csv),
    directory <- ensure_dir(tempfile("original"))
  )
  setwd(directory)
  # The original lists ten modules by name; use those of the smoke network.
  as_r <- function(names) paste0('c("', paste(names, collapse = '", "'), '")')
  levels_used <- setNames(
    as_r(names(config$module_colors)), as_r(paste0("CD-M", 1:10))
  )
  run_lines("6_Disease_Association.R", c(2:8, 15:27), levels_used)
  kME_columns <- paste0("kME_", names(config$module_colors))
  run_lines("6_Disease_Association.R", c(34:49, 80:106), levels_used)
  refactored <- read_table("hearing_loss_kme_zscore.csv", config, "script 06")
  check("overlapping genes", refactored$gene_name, HL_df_melted_z$gene_name)
  check(
    "kME Z-scores", refactored$value_zscore, HL_df_melted_z$value_zscore
  )
  overlap <- read_table("hearing_loss_overlap.csv", config, "script 06")
  original_pairs <- expand_disease_df[expand_disease_df$Match == 1, ]
  check(
    "gene-disease pairs", sort(unique(paste(overlap$Gene, overlap$Disease))),
    sort(paste(original_pairs$Gene, original_pairs$Disease))
  )
  run_lines(
    "6_Disease_Association.R", 135:145,
    c("1:35" = paste0("1:", nrow(HL_modules)))
  )
  refactored <- read_table("hearing_loss_correlation.csv", config, "script 06")
  check("correlation genes", refactored$Gene, colnames(cor_matrix))
  check(
    "correlation matrix", unname(as.matrix(refactored[, -1])),
    unname(cor_matrix)
  )
} else {
  stop("Give a part: 1, 2, 3, 5 or 6 (part 4 is covered by the unit tests).")
}

if (failed) {
  stop("At least one comparison differs.", call. = FALSE)
}
# nolint end

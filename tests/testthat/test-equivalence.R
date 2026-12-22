# Compare refactored helpers with the code in original/ on simulated input.

setClass("StubAssays", slots = c(assays = "list"))

simulated_counts <- function() {
  withr::local_seed(1)
  shared <- rpois(150, 4)
  genes <- c("Foxg1", "Gata3", paste0("Gene", 1:498))
  counts <- t(vapply(seq_along(genes), function(i) {
    rpois(150, 1 + shared * (i %% 3 == 0 || i <= 2) * runif(1, 0.2, 1))
  }, numeric(150)))
  counts[10, ] <- 0 # a gene without variance
  dimnames(counts) <- list(genes, paste0("cell", 1:150))
  Matrix::Matrix(counts, sparse = TRUE)
}

simulated_modules <- function(genes) {
  withr::local_seed(2)
  module <- sample(c("CD-M2", "CD-M3", "CD-M6", "grey"), length(genes), TRUE)
  module[genes == "Foxg1"] <- "CD-M6"
  module[genes == "Gata3"] <- "CD-M2"
  data.frame(gene_name = genes, module = module, color = "x", kME = 0)
}

original_environment <- function(counts) {
  environment <- new.env()
  environment$CD_seu_harmony_sub2 <- new(
    "StubAssays",
    assays = list(SCT = list(counts = counts))
  )
  modules <- simulated_modules(rownames(counts))
  environment$GetModules <- function(object) modules
  environment
}

cases <- list(
  Foxg1 = list(
    cor = 10:27, network = 42:58, drops_column = 51,
    modules = c("CD-M3", "CD-M6")
  ),
  Gata3 = list(
    cor = 104:121, network = 136:152, drops_column = 145,
    modules = "CD-M2"
  )
)

for (target in names(cases)) {
  test_that(paste(target, "correlations and network match the original"), {
    counts <- simulated_counts()
    environment <- original_environment(counts)
    case <- cases[[target]]
    suppressWarnings(
      run_original("4_Foxg1_Gata3_Network.R", case$cor, environment)
    )
    original <- environment[[paste0("Corr_df_", target)]]
    refactored <- correlate_with_gene(counts, target, chunk_size = 70)

    expect_identical(refactored$Gene, original$Gene)
    expect_identical(
      is.na(refactored$Correlation), is.na(original$Correlation)
    )
    expect_true(anyNA(refactored$Correlation))
    for (column in c("Correlation", "P_Value", "Bon_P", "Negative_log10_P")) {
      expect_equal(
        refactored[[column]], original[[column]],
        tolerance = 1e-10, info = column
      )
    }

    # As committed, the original removes the Correlation column by position and
    # then fails to sort by it. Without that line it runs as intended.
    expect_error(
      run_original("4_Foxg1_Gata3_Network.R", case$network, environment),
      "not a vector"
    )
    environment <- original_environment(counts)
    environment[[paste0("Corr_df_", target)]] <- original
    lines <- setdiff(case$network, case$drops_column)
    run_original("4_Foxg1_Gata3_Network.R", lines, environment)

    genes <- select_network_genes(
      refactored, simulated_modules(rownames(counts)), target,
      case$modules, 0.15
    )
    all_genes <- environment[[paste0("Corr_df_", target, "_0.15")]]
    top_genes <- environment[[paste0("Corr_df_", target, "_0.15_top21")]]
    expect_gt(nrow(genes), 21)
    expect_identical(genes$Gene, all_genes$Gene)
    expect_identical(head(genes$Gene, 21), top_genes$Gene)
    expect_identical(genes$Gene[1], target)
  })
}

test_that("count matrices are read as in the original", {
  path <- withr::local_tempfile(fileext = ".csv.gz")
  counts <- matrix(rpois(60, 1), 12, dimnames = list(
    paste0("Gene", 1:12),
    c("AAAC-1", "AAAC-2", "AAAG-1", "AAAG-1", "1ACG_1")
  ))
  connection <- gzfile(path, "w")
  write.csv(counts, connection)
  close(connection)

  data <- read.csv(gzfile(path), header = TRUE)
  rownames(data) <- data[, 1]
  original <- as(as.matrix(data[, -1]), "CsparseMatrix")

  for (block in c(5, 12, 100)) {
    expect_equal(read_count_csv(path, genes_per_block = block), original)
  }
})

test_that("module colours and cell types match the original", {
  environment <- new.env()
  run_original("3_hdWGCNA.R", 111:120, environment)
  expect_identical(test_config$module_colors, environment$new_colors)
  run_original("1_Seurat_Pipeline.R", 206:213, environment)
  expect_identical(unlist(test_config$cell_types), environment$new.cluster.ids)
})

test_that("Sun et al. samples and stages match the original", {
  environment <- new.env()
  run_original("1_Seurat_Pipeline.R", 74:81, environment)
  files <- vapply(test_config$sun_samples, `[[`, "", "file")
  days <- vapply(test_config$sun_samples, `[[`, "", "day")
  expect_identical(files, environment$file_paths)
  expect_identical(days, c("9.5", rep("11.5", 3), rep("13.5", 4)))
})

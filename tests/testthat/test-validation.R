test_that("missing inputs name the file and the step that creates it", {
  expect_error(require_file("absent.csv", "the table"), "the table: absent.csv")
  expect_error(
    read_object("absent", test_config, "01_seurat_pipeline.R"),
    "01_seurat_pipeline.R"
  )
})

test_that("a changed clustering stops the annotation", {
  expect_error(
    require_cluster_count(0:6, test_config$cell_types), "7 clusters but 8"
  )
  expect_no_error(require_cluster_count(0:7, test_config$cell_types))
})

test_that("a target outside its published module stops the network step", {
  correlations <- data.frame(Gene = c("Foxg1", "A"), Correlation = c(1, 0.5))
  modules <- data.frame(
    gene_name = c("Foxg1", "A"), module = c("CD-M1", "CD-M3"), color = "x"
  )
  expect_error(
    select_network_genes(correlations, modules, "Foxg1", "CD-M3", 0.15),
    "Foxg1 is not assigned to CD-M3"
  )
})

test_that("missing columns, genes and cell counts are reported", {
  expect_error(require_columns(data.frame(a = 1), "day", "Metadata"), "day")
  expect_error(require_genes("Foxg1", "Gata3", "the matrix"), "Foxg1")
  expect_warning(warn_if_count_differs(10, 2095, "Cells"), "2095 reported")
  expect_silent(warn_if_count_differs(2095, 2095, "Cells"))
})

clingen <- read.csv(
  here::here("data/Hearing_Loss_Genes_Clingen.csv"),
  fileEncoding = "UTF-8-BOM", check.names = FALSE
)
clingen <- clingen[clingen$Gene != "", ]
clingen$Mouse <- human_to_mouse_title_case(clingen$Gene)
published <- read.csv(here::here("tests/fixtures/published_table_s1.csv"))

test_that("the ClinGen table reproduces the pairs of published Table S1", {
  genes <- unique(published$Gene)
  expect_length(genes, 35)
  observed <- unique(clingen[
    clingen$Mouse %in% genes,
    c("Mouse", "Curated Disease Association")
  ])
  expect_setequal(
    paste(observed[[1]], observed[[2]]),
    paste(published$Gene, published$Disease)
  )
})

test_that("the ClinGen table has the documented size", {
  expect_identical(nrow(clingen), 173L)
  expect_length(unique(clingen$Gene), 148)
})

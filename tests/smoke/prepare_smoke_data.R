# Create a small dataset that exercises all seven steps in minutes.
#
#   Rscript tests/smoke/prepare_smoke_data.R <folder with GSE178931 files>
#   COCHLEAR_CONFIG=tests/smoke/analysis.yml Rscript run_analysis.R
#
# The cells are a selection of real GSE178931 cells. The "Cao et al." object is
# a MOCK made from other GSE178931 cells with invented stages. The results test
# the software only; they have no biological meaning and do not reproduce the
# paper.

source(here::here("R", "validation.R"))
source(here::here("R", "io.R"))

source_dir <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(source_dir)) {
  stop("Give the folder that holds the GSE178931 count matrices.")
}
base <- load_config("config/analysis.yml")
smoke <- load_config("tests/smoke/analysis.yml")
sun_dir <- ensure_dir(project_path(smoke$paths$sun_dir))
set.seed(1)

write_counts <- function(counts, path) {
  table <- data.table::as.data.table(as.matrix(counts), keep.rownames = "gene")
  data.table::fwrite(table, path)
}

# One sample per stage. E13.5 is enriched for Epcam-positive (epithelial) cells
# so that enough of them remain for the network step.
used <- list(
  "9.5" = "GSM5401072_E9_5_raw_count.csv.gz",
  "11.5" = "GSM5401073_E11_5_1_raw_count.csv.gz",
  "13.5" = "GSM5401076_E13_5_1_raw_count.csv.gz",
  "13.5" = "GSM5401077_E13_5_2_raw_count.csv.gz"
)
for (index in seq_along(used)) {
  counts <- read_count_csv(file.path(source_dir, used[[index]]))
  cells <- sample(ncol(counts), 500)
  if (names(used)[index] == "13.5") {
    epithelial <- which(counts["Epcam", ] >= 3)
    if (index == 3) {
      # Epithelial cells, because the real object is an epithelial trajectory.
      mock_cells <- sample(epithelial, 300)
      mock <- counts[, mock_cells]
      epithelial <- setdiff(epithelial, mock_cells)
    }
    others <- setdiff(which(counts["Epcam", ] < 3), epithelial)
    cells <- c(sample(others, 250), epithelial)
  }
  write_counts(counts[, cells], file.path(sun_dir, used[[index]]))
  message(used[[index]], ": ", length(cells), " cells")
}

metadata <- data.frame(
  sample = colnames(mock),
  day = rep(c("9.5", "10.5", "11.5", "12.5", "13.5"), length.out = ncol(mock)),
  row.names = colnames(mock)
)
features <- data.frame(
  gene_short_name = rownames(mock),
  row.names = paste0("MOCK", seq_len(nrow(mock)))
)
rownames(mock) <- rownames(features)
cds <- Biobase::ExpressionSet(
  as.matrix(mock),
  phenoData = Biobase::AnnotatedDataFrame(metadata),
  featureData = Biobase::AnnotatedDataFrame(features)
)
cao_path <- project_path(smoke$paths$cao_cds)
ensure_dir(dirname(cao_path))
saveRDS(cds, cao_path)

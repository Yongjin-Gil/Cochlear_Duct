# Build, filter, integrate, cluster and annotate the inner-ear dataset.
# Input:  Cao et al. (2019) CDS object, Sun et al. (2022) count matrices
# Output: CD_seu_clustered.rds (before annotation), CD_seu_harmony.rds,
#         cluster_markers.csv, top_markers.csv, qc_cells.csv
# Paper:  Methods 4.3-4.4, Figure 2, Figure S2
#
# To repeat only the annotation after editing cell_types in the configuration:
#   Rscript scripts/01_seurat_pipeline.R --annotate

source(here::here("scripts", "00_setup.R"))
load_packages(c(
  "Seurat", "harmony", "glmGamPoi", "dplyr", "Biobase", "future"
))

# Cell-type annotation --------------------------------------------------------

annotate_and_save <- function(object) {
  cell_types <- unlist(config$cell_types)
  require_cluster_count(levels(object), cell_types)
  names(cell_types) <- levels(object)
  object <- RenameIdents(object, cell_types)
  object$Cell_type <- Idents(object)
  save_object(object, "CD_seu_harmony", config)
  write_session_info("01_seurat_pipeline", config)
}

if ("--annotate" %in% commandArgs(trailingOnly = TRUE)) {
  annotate_and_save(read_object("CD_seu_clustered", config, "a full run"))
  quit(save = "no")
}

# Load Cao et al. (2019): auditory epithelial trajectory ----------------------

load_cao <- function(path) {
  cds <- readRDS(require_file(path, "the Cao et al. CDS object"))
  counts <- Biobase::exprs(cds)
  rownames(counts) <- make.unique(
    as.character(Biobase::fData(cds)$gene_short_name)
  )
  object <- CreateSeuratObject(
    counts = counts,
    meta.data = Biobase::pData(cds),
    project = "Cao"
  )

  # The original kept metadata columns c(1:3, 13); column 13 is the stage.
  keep <- c("orig.ident", "nCount_RNA", "nFeature_RNA", "day")
  require_columns(object[[]], keep, "The Cao et al. metadata")
  object@meta.data <- object@meta.data[, keep]
  object$ref <- "Cao_2019"
  object
}

# Load Sun et al. (2022): GSE178931 -------------------------------------------

load_sun_sample <- function(sample) {
  path <- project_path(config$paths$sun_dir, sample$file)
  object <- CreateSeuratObject(
    counts = read_count_csv(path),
    assay = "RNA",
    project = "Sun"
  )
  object$day <- sample$day
  object$ref <- "Sun_2022"
  object
}

# Fail on missing inputs before any long computation.
cao_path <- project_path(config$paths$cao_cds)
require_file(cao_path, "the Cao et al. CDS object")
for (sample in config$sun_samples) {
  require_file(
    project_path(config$paths$sun_dir, sample$file),
    "a Sun et al. count matrix"
  )
}

log_step("Loading raw counts")
cao <- load_cao(cao_path)
sun <- lapply(config$sun_samples, load_sun_sample)
cochlea <- merge(x = cao, y = sun, merge.data = TRUE)
rm(cao, sun)

# Quality control -------------------------------------------------------------

cochlea[["mitoRatio"]] <- PercentageFeatureSet(
  cochlea,
  pattern = config$qc$mito_pattern
)
passes_qc <- cochlea$nCount_RNA > config$qc$min_counts &
  cochlea$nFeature_RNA > config$qc$min_features &
  cochlea$mitoRatio < config$qc$max_mito_percent
# A cell without counts has an undefined mitochondrial percentage.
passes_qc[is.na(passes_qc)] <- FALSE

qc_cells <- data.frame(
  ref = cochlea$ref,
  day = as.character(cochlea$day),
  kept = passes_qc
) |>
  group_by(ref, day) |>
  summarise(before = n(), after = sum(kept), .groups = "drop")
write_table(qc_cells, "qc_cells.csv", config)
cochlea <- cochlea[, passes_qc]

# Normalisation, integration and clustering -----------------------------------

log_step("Normalising and integrating ", ncol(cochlea), " cells")
cochlea <- normalize_sct(cochlea, config)
# Here PCA runs on the SCTransform features, before feature selection.
cochlea <- RunPCA(cochlea, assay = "SCT", npcs = config$integration$npcs)
# Keep this call: besides the unintegrated UMAP, it sets the random state that
# Harmony starts from, so removing it changes the clustering.
cochlea <- RunUMAP(
  cochlea,
  reduction = "pca", dims = seq_len(config$integration$dims)
)
features <- SelectIntegrationFeatures5(
  cochlea,
  assay = "SCT",
  nfeatures = config$integration$n_features
)
VariableFeatures(cochlea) <- features
cochlea <- integrate_and_cluster(cochlea, features, config)
cochlea$day <- factor(paste0("E", cochlea$day), levels = config$stages)

# Marker genes ----------------------------------------------------------------

log_step("Finding cluster markers")
# PrepSCTFindMarkers() joins the count layers of the samples. Script 02 needs
# them separate, because Harmony integrates over these layers.
sample_layers <- cochlea[["RNA"]]
cochlea <- PrepSCTFindMarkers(cochlea)
# Extra workers only shorten the run; the tests are the same.
future::plan("multisession", workers = config$markers$workers)
markers <- FindAllMarkers(cochlea, only.pos = TRUE, assay = "SCT")
future::plan("sequential")
cochlea[["RNA"]] <- sample_layers
rm(sample_layers)
top_markers <- markers |>
  group_by(cluster) |>
  filter(avg_log2FC > config$markers$min_log2fc) |>
  slice_head(n = config$markers$top_n) |>
  ungroup() |>
  distinct(gene, .keep_all = TRUE)
write_table(markers, "cluster_markers.csv", config)
write_table(top_markers, "top_markers.csv", config)

# Save before annotation, which stops if the number of clusters has changed.
save_object(cochlea, "CD_seu_clustered", config)
annotate_and_save(cochlea)

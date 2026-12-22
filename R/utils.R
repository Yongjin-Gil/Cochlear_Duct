# General helpers: logging, seeds, checkpoints and the shared Seurat workflow.

log_step <- function(...) {
  message(format(Sys.time(), "[%H:%M:%S] "), ...)
}

# Load the packages a script needs and report every missing one at once.
load_packages <- function(packages) {
  installed <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  if (!all(installed)) {
    stop(
      "Missing R packages: ", paste(packages[!installed], collapse = ", "),
      ". See docs/reproducibility.md for installation.",
      call. = FALSE
    )
  }
  for (package in packages) {
    suppressPackageStartupMessages(library(package, character.only = TRUE))
  }
  invisible(packages)
}

# Sun et al. objects are normalised, integrated and clustered three times with
# identical settings (all cells, otic cells, E13.5 otic cells).
normalize_sct <- function(object, config) {
  options(
    future.globals.maxSize = config$integration$future_max_gib * 1024^3
  )
  object <- Seurat::SCTransform(object, vars.to.regress = "mitoRatio")
  Seurat::DefaultAssay(object) <- "SCT"
  object
}

integrate_and_cluster <- function(object, features, config,
                                  extra_resolutions = NULL) {
  settings <- config$integration
  dims <- seq_len(settings$dims)

  object <- Seurat::IntegrateLayers(
    object = object,
    method = Seurat::HarmonyIntegration,
    orig.reduction = "pca",
    assay = "SCT",
    features = features,
    new.reduction = "harmony"
  )
  object <- Seurat::FindNeighbors(object, reduction = "harmony", dims = dims)

  # FindClusters() overwrites seurat_clusters. The published resolution runs
  # last because hdWGCNA groups metacells by seurat_clusters.
  for (resolution in c(extra_resolutions, settings$resolution)) {
    object <- Seurat::FindClusters(object, resolution = resolution)
  }

  Seurat::RunUMAP(
    object,
    reduction = "harmony",
    dims = dims,
    reduction.name = "umap_harmony"
  )
}

# Subsets select integration features before PCA, in the original order.
recluster_subset <- function(object, config, extra_resolutions = NULL) {
  object <- normalize_sct(object, config)
  features <- Seurat::SelectIntegrationFeatures5(
    object,
    assay = "SCT",
    nfeatures = config$integration$n_features
  )
  Seurat::VariableFeatures(object) <- features
  object <- Seurat::RunPCA(
    object,
    assay = "SCT",
    npcs = config$integration$npcs
  )
  integrate_and_cluster(object, features, config, extra_resolutions)
}

# Pearson correlation of one gene with every gene. Gives the same estimate and
# two-sided p-value as cor.test(), without one test call per gene.
correlate_with_gene <- function(counts, target, chunk_size = 2000) {
  require_genes(target, rownames(counts), "the expression matrix")
  target_values <- as.numeric(counts[target, ])
  df <- length(target_values) - 2
  chunks <- split(
    seq_len(nrow(counts)),
    ceiling(seq_len(nrow(counts)) / chunk_size)
  )

  # Genes without variance have an undefined correlation and stay NA.
  estimate <- unlist(lapply(chunks, function(rows) {
    values <- Matrix::t(counts[rows, , drop = FALSE])
    suppressWarnings(drop(stats::cor(as.matrix(values), target_values)))
  }), use.names = FALSE)

  statistic <- sqrt(df) * estimate / sqrt(1 - estimate^2)
  p_value <- 2 * pmin(
    stats::pt(statistic, df),
    stats::pt(statistic, df, lower.tail = FALSE)
  )

  data.frame(
    Gene = rownames(counts),
    Correlation = estimate,
    P_Value = p_value,
    Bon_P = stats::p.adjust(p_value, method = "bonferroni"),
    Negative_log10_P = -log10(p_value)
  )
}

# Genes above the correlation cut-off that belong to the given modules, ranked
# by correlation. The target itself is the first row.
select_network_genes <- function(correlations, modules, target,
                                 target_modules, min_correlation) {
  selected <- correlations[
    which(correlations$Correlation > min_correlation), ,
    drop = FALSE
  ]
  selected <- merge(
    selected,
    modules[, c("gene_name", "module", "color")],
    by.x = "Gene",
    by.y = "gene_name"
  )
  selected <- selected[selected$module %in% target_modules, , drop = FALSE]
  selected <- selected[order(selected$Correlation, decreasing = TRUE), ]
  rownames(selected) <- NULL

  if (!target %in% selected$Gene) {
    stop(
      target, " is not assigned to ", paste(target_modules, collapse = "/"),
      ". Module numbers differ from the published run; update ",
      "network$targets in the configuration.",
      call. = FALSE
    )
  }
  selected
}

# Published symbol conversion: GATA3 -> Gata3. This is not an orthologue lookup
# (docs/analysis-notes.md, section 4).
human_to_mouse_title_case <- function(symbols) {
  stringr::str_to_title(tolower(symbols))
}

z_score <- function(x) {
  (x - mean(x)) / stats::sd(x)
}

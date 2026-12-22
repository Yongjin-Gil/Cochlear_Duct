# Checks that stop early with an actionable message.

require_file <- function(path, description = "an input file") {
  if (!file.exists(path)) {
    stop(
      "Cannot find ", description, ": ", path,
      ". See data/README.md for inputs and run_analysis.R for the step order.",
      call. = FALSE
    )
  }
  invisible(path)
}

require_columns <- function(table, columns, description) {
  missing <- setdiff(columns, colnames(table))
  if (length(missing) > 0) {
    stop(
      description, " lacks the columns: ", paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(table)
}

require_genes <- function(genes, available, description) {
  missing <- setdiff(genes, available)
  if (length(missing) > 0) {
    stop(
      "Genes absent from ", description, ": ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(genes)
}

# Labels are assigned by cluster number, so they hold only while the clustering
# matches the published one.
require_cluster_count <- function(clusters, labels) {
  if (length(clusters) != length(labels)) {
    stop(
      "Found ", length(clusters), " clusters but ", length(labels),
      " cell-type labels. The clustering differs from the published run; ",
      "check the marker table, revise cell_types in the configuration and run ",
      "scripts/01_seurat_pipeline.R --annotate.",
      call. = FALSE
    )
  }
  invisible(clusters)
}

warn_if_count_differs <- function(observed, expected, description) {
  if (!is.null(expected) && observed != expected) {
    warning(
      description, ": ", observed, " observed, ", expected, " reported.",
      call. = FALSE
    )
  }
  invisible(observed)
}

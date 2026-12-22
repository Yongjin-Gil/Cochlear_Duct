# Run the analysis steps in order, each in a fresh R session.
#
#   Rscript run_analysis.R            run every step that has not finished
#   Rscript run_analysis.R --from=3   run steps 3 to 7 again
#   Rscript run_analysis.R --only=5   run step 5 again
#   Rscript run_analysis.R --check    list inputs and finished steps
#
# A step counts as finished once its session information has been written.

source(here::here("scripts", "00_setup.R"))

steps <- c(
  "01_seurat_pipeline", "02_subset_clustering", "03_hdwgcna",
  "04_foxg1_gata3_network", "05_gene_ontology", "06_disease_association",
  "07_visualization"
)
arguments <- commandArgs(trailingOnly = TRUE)

step_argument <- function(name) {
  prefix <- paste0("--", name, "=")
  value <- sub(prefix, "", arguments[startsWith(arguments, prefix)])
  if (length(value) == 0) {
    return(NULL)
  }
  number <- suppressWarnings(as.integer(value[[1]]))
  if (is.na(number) || !number %in% seq_along(steps)) {
    stop(prefix, " needs a step from 1 to ", length(steps), call. = FALSE)
  }
  number
}

known <- grepl("^--(from|only)=|^--check$", arguments)
if (!all(known)) {
  stop("Unknown argument: ", paste(arguments[!known], collapse = " "))
}

marker <- project_path(config$paths$sessions, paste0(steps, ".txt"))
from <- step_argument("from")
only <- step_argument("only")

if ("--check" %in% arguments) {
  inputs <- c(
    config$paths$cao_cds,
    file.path(
      config$paths$sun_dir,
      vapply(config$sun_samples, `[[`, character(1), "file")
    ),
    config$paths$clingen_csv
  )
  status <- function(paths) ifelse(file.exists(paths), "found  ", "missing")
  full_paths <- project_path(inputs)
  cat("Inputs\n", paste0("  ", status(full_paths), " ", inputs, "\n"), sep = "")
  done <- ifelse(file.exists(marker), "done   ", "pending")
  cat("Steps\n", paste0("  ", done, " ", steps, "\n"), sep = "")
  quit(save = "no", status = as.integer(!all(file.exists(full_paths))))
}

selected <- if (!is.null(only)) {
  only
} else if (!is.null(from)) {
  seq(from, length(steps))
} else {
  # Everything from the first unfinished step, because later steps depend on it.
  unfinished <- which(!file.exists(marker))
  if (length(unfinished) == 0) integer() else seq(unfinished[1], length(steps))
}
if (length(selected) == 0) {
  log_step("All steps are finished. Use --from or --only to repeat a step.")
}

rscript <- file.path(R.home("bin"), "Rscript")
for (index in selected) {
  unlink(marker[index])
  log_step("Running ", steps[index])
  script <- here::here("scripts", paste0(steps[index], ".R"))
  exit_code <- system2(rscript, shQuote(script))
  if (exit_code != 0) {
    stop("Step ", steps[index], " failed.", call. = FALSE)
  }
}

# Input and output helpers. All paths are relative to the project root.

project_path <- function(...) {
  path <- file.path(...)
  is_absolute <- grepl("^(/|[A-Za-z]:)", path)
  unname(ifelse(is_absolute, path, here::here(path)))
}

# A configuration may name a base file in `inherits` and override parts of it.
# A key set to null removes the inherited entry.
load_config <- function(path = Sys.getenv("COCHLEAR_CONFIG")) {
  if (!nzchar(path)) {
    path <- "config/analysis.yml"
  }
  config <- yaml::read_yaml(
    require_file(project_path(path), "the configuration")
  )
  if (is.null(config$inherits)) {
    return(config)
  }
  base <- load_config(config$inherits)
  config$inherits <- NULL
  override_config(base, config)
}

override_config <- function(base, changes) {
  for (key in names(changes)) {
    is_section <- is.list(base[[key]]) && !is.null(names(changes[[key]]))
    base[[key]] <- if (is_section) {
      override_config(base[[key]], changes[[key]])
    } else {
      changes[[key]]
    }
  }
  base
}

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

object_path <- function(name, config) {
  project_path(config$paths$objects, paste0(name, ".rds"))
}

save_object <- function(object, name, config) {
  path <- object_path(name, config)
  ensure_dir(dirname(path))
  # Write to a temporary name so an interrupted run leaves no partial file.
  partial <- paste0(path, ".partial")
  saveRDS(object, partial)
  file.rename(partial, path)
  log_step("Saved ", path)
  invisible(path)
}

read_object <- function(name, config, created_by) {
  readRDS(require_file(
    object_path(name, config),
    paste("the output of", created_by)
  ))
}

write_table <- function(table, name, config) {
  path <- file.path(ensure_dir(project_path(config$paths$tables)), name)
  utils::write.csv(table, path, row.names = FALSE)
  log_step("Saved ", path)
  invisible(path)
}

read_table <- function(name, config, created_by) {
  utils::read.csv(require_file(
    file.path(project_path(config$paths$tables), name),
    paste("the output of", created_by)
  ))
}

write_session_info <- function(step, config) {
  directory <- ensure_dir(project_path(config$paths$sessions))
  path <- file.path(directory, paste0(step, ".txt"))
  writeLines(
    c(
      paste("Step:", step),
      paste("Finished:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
      paste("Seed:", config$seed),
      "",
      utils::capture.output(utils::sessionInfo())
    ),
    path
  )
  invisible(path)
}

# Read a genes x cells count table (csv.gz) block by block into a sparse
# matrix. Row and column names match read.csv(), without its dense data frame.
read_count_csv <- function(path, genes_per_block = 2000) {
  loadNamespace("Matrix") # provides the conversion to CsparseMatrix
  connection <- gzfile(require_file(path, "a Sun et al. count matrix"), "r")
  on.exit(close(connection))

  header <- scan(
    connection,
    what = character(), sep = ",", nlines = 1, quiet = TRUE
  )
  cells <- make.names(header[-1], unique = TRUE)
  columns <- c(list(character()), rep(list(numeric()), length(cells)))
  blocks <- list()

  repeat {
    block <- scan(
      connection,
      what = columns, sep = ",", nlines = genes_per_block, quiet = TRUE
    )
    if (length(block[[1]]) == 0) {
      break
    }
    values <- do.call(cbind, block[-1])
    dimnames(values) <- list(block[[1]], cells)
    blocks[[length(blocks) + 1]] <- methods::as(values, "CsparseMatrix")
  }
  do.call(rbind, blocks)
}

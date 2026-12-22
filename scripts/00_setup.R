# Shared setup: load the helper functions and the configuration.
# Sourced by every analysis script; it creates `config` and the R/ functions.

if (!requireNamespace("here", quietly = TRUE)) {
  stop("Install the 'here' package first: install.packages('here')")
}

for (helper in c("utils.R", "validation.R", "io.R", "plotting.R")) {
  source(here::here("R", helper))
}
rm(helper)

config <- load_config()
set.seed(config$seed)

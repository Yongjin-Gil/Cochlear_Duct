for (file in list.files(here::here("R"), full.names = TRUE)) {
  source(file)
}

test_config <- load_config("config/analysis.yml")

# Evaluate selected lines of an unmodified original script, so that the
# refactored code is compared with the published code itself.
run_original <- function(script, lines, environment) {
  path <- here::here("original", script)
  code <- readLines(path, encoding = "UTF-8", warn = FALSE)
  utils::capture.output(
    eval(parse(text = code[lines], keep.source = FALSE), environment)
  )
  invisible(environment)
}

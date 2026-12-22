r_files <- list.files(
  here::here(c("R", "scripts", "tests")),
  pattern = "[.]R$", recursive = TRUE, full.names = TRUE
)
r_files <- c(r_files, here::here("run_analysis.R"))
analysis_files <- grep("/tests/", r_files, value = TRUE, invert = TRUE)

test_that("original scripts are unchanged", {
  expected <- read.csv(here::here("tests/fixtures/original_checksums.csv"))
  observed <- vapply(expected$file, function(file) {
    # Compare content independently of the checkout's line endings.
    copy <- withr::local_tempfile()
    lines <- readLines(here::here("original", file), warn = FALSE)
    writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), copy)
    unname(tools::md5sum(copy))
  }, character(1))
  expect_identical(unname(observed), expected$md5)
})

test_that("every R file parses", {
  originals <- list.files(here::here("original"), full.names = TRUE)
  for (file in c(r_files, originals)) {
    expect_no_error(parse(file, encoding = "UTF-8"))
  }
})

test_that("analysis code sets no working directory or absolute path", {
  for (file in analysis_files) {
    code <- readLines(file)
    expect_false(any(grepl("setwd\\(", code)), info = file)
    expect_false(any(grepl("\"([A-Za-z]:|/home|/Users)", code)), info = file)
  }
})

test_that("helper functions are defined once", {
  names <- unlist(lapply(
    list.files(here::here("R"), full.names = TRUE),
    function(file) {
      expressions <- as.list(parse(file))
      is_function <- vapply(expressions, function(x) {
        is.call(x) && identical(x[[1]], as.name("<-")) &&
          is.call(x[[3]]) && identical(x[[3]][[1]], as.name("function"))
      }, logical(1))
      vapply(expressions[is_function], function(x) as.character(x[[2]]), "")
    }
  ))
  expect_gt(length(names), 15)
  expect_identical(anyDuplicated(names), 0L)
})

test_that("local links and images in the documentation exist", {
  documents <- list.files(
    here::here(),
    pattern = "[.]md$", recursive = TRUE, full.names = TRUE
  )
  for (document in documents) {
    text <- paste(readLines(document, encoding = "UTF-8"), collapse = "\n")
    pattern <- "(?<=\\]\\()[^)\\s]+|(?<=src=\")[^\"]+"
    links <- regmatches(text, gregexpr(pattern, text, perl = TRUE))[[1]]
    links <- links[!grepl("^(https?:|mailto:|#)", links)]
    paths <- file.path(dirname(document), sub("#.*$", "", links))
    expect_identical(links[!file.exists(paths)], character(), info = document)
  }
})

# Run all unit tests from the project root: Rscript tests/testthat.R
library(testthat)
test_dir(here::here("tests", "testthat"), stop_on_failure = TRUE)

# Regression tests for run_predict() (review finding RP-1). predictf90 is a /bin/sh script that records
# the parameter file it was given.

test_that("run_predict adds OPTION include_effects to a copy of renf90.par (RP-1)", {
  skip_on_os("windows")
  d <- tempfile(); dir.create(d); ex <- tempfile(); dir.create(ex)
  p <- file.path(ex, "predictf90")
  writeLines(c("#!/bin/sh", "echo \"$1\" > used_par; grep include_effects \"$1\" > used_opt; echo 1 2 3 > yhat_residual"), p)
  Sys.chmod(p, "755")
  par <- c("DATAFILE", " renf90.dat", " RANDOM_GROUP", "     2", " RANDOM_TYPE", " add_an_upginb", " FILE",
           "renadd02.ped", "(CO)VARIANCES", " 0.3", " RANDOM_GROUP", "     3", " RANDOM_TYPE", " diagonal",
           " FILE", " ", "(CO)VARIANCES", " 0.15", "OPTION missing -999")
  old <- setwd(d); on.exit(setwd(old), add = TRUE)
  writeLines(par, "renf90.par")
  run <- function(...) { k <- NULL; suppressMessages(utils::capture.output(k <- run_predict(ex, ...))); k }

  expect_equal(run(), c(2L, 3L))                                        # default: every random effect
  expect_identical(readLines("used_par"), "renf90_predict.par")
  expect_identical(readLines("used_opt"), "OPTION include_effects 2 3")
  expect_identical(readLines("renf90.par"), par)                        # renf90.par is not changed

  expect_equal(run(include_effects = 2), 2L)
  expect_identical(readLines("used_opt"), "OPTION include_effects 2")

  expect_null(run(include_effects = NULL))                              # as before: renf90.par as it is
  expect_identical(readLines("used_par"), "renf90.par")

  writeLines(c(par, "OPTION include_effects 3"), "renf90.par")          # the user's own line is kept
  expect_equal(run(), 3L)
  expect_identical(readLines("used_par"), "renf90.par")
})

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
  run <- function(...) { k <- NULL; suppressMessages(utils::capture.output(k <- run_predict(ex, ...)))
                         attr(k, "include_effects") }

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

test_that("run_predict and run_blup take input and output folders and return the output paths (PK-5)", {
  skip_on_os("windows")
  ex <- tempfile(); dir.create(ex)
  writeLines(c("#!/bin/sh", "echo 1 2 3 > yhat_residual"), file.path(ex, "predictf90"))
  writeLines(c("#!/bin/sh", "echo header > solutions; echo 1 2 1 0.5 >> solutions"), file.path(ex, "blupf90+"))
  Sys.chmod(file.path(ex, c("predictf90", "blupf90+")), "755")
  base <- tempfile(); dir.create(base)
  inp <- file.path(base, "renum dir"); out <- file.path(base, "results"); dir.create(inp); dir.create(out)
  writeLines(c("DATAFILE", " renf90.dat", " RANDOM_GROUP", "     2", " FILE", "renadd02.ped"),
             file.path(inp, "renf90.par"))
  old <- setwd(base); on.exit(setwd(old), add = TRUE)

  b <- run_blup(ex, input_files_dir = "renum dir", output_files_dir = "results", verbose = FALSE)
  expect_identical(unname(b["solutions"]), file.path(normalizePath(out), "solutions"))
  expect_true(all(file.exists(b)))
  expect_setequal(names(b), c("solutions", "run_blup.log"))
  expect_false(file.exists(file.path(inp, "solutions")))                 # moved
  expect_identical(getwd(), normalizePath(base))                          # working folder restored

  p <- suppressMessages(run_predict(ex, input_files_dir = "renum dir", output_files_dir = "results",
                                    verbose = FALSE))
  expect_setequal(names(p), c("yhat_residual", "run_predict.log", "renf90_predict.par"))
  expect_true(all(file.exists(p)))
  expect_identical(attr(p, "include_effects"), 2L)
  expect_true(file.exists(file.path(inp, "renf90.par")))                 # the input stays

  # default folders: everything stays in the current folder, as in 1.0
  setwd(inp)
  b2 <- run_blup(ex, verbose = FALSE)
  expect_identical(unname(b2["solutions"]), file.path(normalizePath(inp), "solutions"))
  expect_error(run_blup(ex, input_files_dir = "nope", verbose = FALSE), "does not exist")
})

# Tests for internal helpers in utils.R.
# create_folds() splits a data frame into contiguous folds; the last fold
# absorbs the remainder when num_folds does not divide the row count evenly.
# (Two-column frames are used so row subsetting keeps its data.frame shape.)

test_that("create_folds splits rows into equal contiguous folds", {
  d <- data.frame(id = 1:10, x = 11:20)
  f <- create_folds(d, 5)
  expect_length(f, 5)
  expect_equal(vapply(f, nrow, integer(1)), rep(2L, 5))
  expect_equal(sort(unlist(lapply(f, `[[`, "id"))), 1:10)   # every row kept exactly once (no dups/missing)
})

test_that("create_folds puts the remainder in the last fold", {
  d <- data.frame(id = 1:11, x = 21:31)
  f <- create_folds(d, 5)
  expect_equal(vapply(f, nrow, integer(1)), c(2L, 2L, 2L, 2L, 3L))
  expect_equal(sort(unlist(lapply(f, `[[`, "id"))), 1:11)
})

test_that("create_folds with a single fold returns all rows", {
  d <- data.frame(id = 1:7, x = 8:14)
  f <- create_folds(d, 1)
  expect_length(f, 1)
  expect_equal(nrow(f[[1]]), 7)
  expect_equal(sort(f[[1]]$id), 1:7)
})

test_that("the 1.0 argument names still work, with a deprecation warning (PK-5)", {
  d <- tempfile(); dir.create(d)
  # calc_h2: random_effect -> animal_effect (postmean of a one-trait animal model)
  writeLines(c(" G matrix for effect =    2", "  0.30000", " R matrix", "  0.70000"), file.path(d, "postmean"))
  writeLines(c("RANDOM_GROUP", "     2", "RANDOM_TYPE", "add_animal", "FILE", "renadd02.ped",
               "(CO)VARIANCES", " 0.3"), file.path(d, "renf90.par"))
  new <- calc_h2(animal_effect = 2, input_files_dir = d, verbose = FALSE)
  expect_warning(old <- calc_h2(random_effect = 2, input_files_dir = d, verbose = FALSE),
                 "'random_effect' is deprecated; use 'animal_effect'")
  expect_equal(old$h2, new$h2)
  expect_equal(new$h2, 0.3)
  # old name plus the remaining argument given by position, as calc_h2(random_effect = 2, d) did in 1.0
  expect_warning(pos <- calc_h2(random_effect = 2, d, verbose = FALSE), "deprecated")
  expect_equal(pos$h2, new$h2)
  expect_error(calc_h2(animal_effect = 2, input_files_dir = d, random_effect = 2), "only")

  # clean_ebvs: random_effect_col -> animal_effect, including clean_ebvs(random_effect_col = 2, "out")
  writeLines(c("trait/effect level solution", "1 2 1 0.5", "1 2 2 -0.5"), file.path(d, "solutions"))
  writeLines(c("1 0 0 1 0 2 0 0 0 A", "2 0 0 1 0 2 0 0 0 B"), file.path(d, "renadd02.ped"))
  old_wd <- setwd(d); on.exit(setwd(old_wd), add = TRUE)
  a <- utils::capture.output(e_new <- clean_ebvs(2, "new.txt"))
  expect_warning(a <- utils::capture.output(e_old <- clean_ebvs(random_effect_col = 2, "old.txt")),
                 "'random_effect_col' is deprecated")
  expect_identical(readLines("old.txt"), readLines("new.txt"))
  expect_identical(attr(e_new, "file"), file.path(normalizePath(d), "new.txt"))

  # .deprecated_arg names the function and the replacement
  expect_warning(.deprecated_arg(1, "output_dir", "output_files_dir", fun = "mcmc_diagnostics"),
                 "mcmc_diagnostics\\(\\): argument 'output_dir' is deprecated; use 'output_files_dir'")
})

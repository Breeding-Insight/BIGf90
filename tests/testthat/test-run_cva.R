# Regression tests for the cross-validation fixes in 1.1.0 (review findings CV-1, CV-2 and CV-4).
# The end-to-end tests run run_cva() against fake blupf90+/predictf90 programs written in R
# (helper-fake_bf90.R), so they need Rscript on the PATH and a Unix-like system.

test_that("animal_folds puts every animal in exactly one fold of near-equal size", {
  set.seed(1)
  ids <- rep(1:23, times = c(rep(1, 10), rep(3, 13)))      # repeated IDs, as with repeated records
  f <- animal_folds(ids, 5)
  expect_length(f, 5)
  expect_setequal(unlist(f), 1:23)
  expect_false(anyDuplicated(unlist(f)) > 0)
  expect_lte(diff(range(lengths(f))), 1)
})

test_that("animal_folds rejects impossible fold counts", {
  expect_error(animal_folds(1:3, 5), "eligible animal")
  expect_error(animal_folds(1:10, 1), ">= 2")
})

test_that("par_random_files keeps only non-empty FILE entries (CV-4)", {
  par <- c("DATAFILE", " renf90.dat", " RANDOM_GROUP", "     3", " RANDOM_TYPE", " add_animal",
           " FILE", "renadd03.ped                    ", "(CO)VARIANCES", "   0.5",
           " RANDOM_GROUP", "     4", " RANDOM_TYPE", " diagonal", " FILE", " ", "(CO)VARIANCES", "   0.2",
           " RANDOM_GROUP", "     5", " RANDOM_TYPE", " diagonal", " FILE", "(CO)VARIANCES", "   0.1")
  expect_identical(par_random_files(par), "renadd03.ped")       # PE / diagonal groups are skipped
  two <- c(par, " RANDOM_GROUP", "     6", " RANDOM_TYPE", " user_file", " FILE", "Ginv.txt", " FILE", "renadd03.ped")
  expect_identical(par_random_files(two), c("renadd03.ped", "Ginv.txt"))
  expect_identical(par_random_files(c("DATAFILE", " renf90.dat", "OPTION SNP_file x.geno")), character(0))
})

skip_fake <- function() {
  skip_on_cran()
  skip_on_os("windows")
  skip_if(Sys.which("Rscript") == "", "Rscript not on PATH")
}

run_fake_cva <- function(input, n_traits, runs = 2, folds = 5) {
  execs <- tempfile("execs"); dir.create(execs); fake_bf90_execs(execs)
  out <- tempfile("out"); dir.create(out)
  withr_env <- Sys.getenv("FAKE_BF90_TRUTH")
  Sys.setenv(FAKE_BF90_TRUTH = file.path(input, "truth.txt"))
  on.exit(Sys.setenv(FAKE_BF90_TRUTH = withr_env), add = TRUE)
  utils::capture.output(suppressWarnings(run_cva(
    missing_value_code = -999, animal_effect = 2, h2 = rep(0.4, n_traits),
    num_runs = runs, num_folds = folds, multivariate = n_traits, path_2_execs = execs,
    input_files_dir = input, output_files_dir = out, output_table_name = "cv.txt",
    seed = 101919, verbose = FALSE)))
  out
}

test_that("records that were already missing are never scored (CV-1)", {
  skip_fake()
  input <- tempfile("in"); dir.create(input)
  sim <- fake_cv_inputs(input, n_animals = 120, n_traits = 2, miss_trait2 = 0.3, seed = 5)
  out <- run_fake_cva(input, 2)
  has_t2 <- unique(sim$data$id[sim$data[[2]] != -999])
  for (r in 1:2) {
    scored <- unlist(lapply(1:5, function(f)
      as.integer(readLines(file.path(out, sprintf("trait2/run%d/fold%d/test_ids_run%d_fold%d.txt", r, f, r, f))))))
    expect_setequal(scored, has_t2)                           # every observed animal once, no missing ones
    expect_false(anyDuplicated(scored) > 0)
  }
  # predictive ability for trait 2 equals the value computed directly from the simulation
  d <- sim$data; obs <- d[[2]] != -999; tr <- sim$truth
  expected <- cor((0.5 * tr$u2 + 0.5 * tr$n2)[match(d$id[obs], tr$id)], d[[2]][obs] - mean(d[[2]][obs]))
  res <- readLines(file.path(out, "cv.txt"))
  got <- as.numeric(sub(".* ", "", grep("^2 predictive ability Average", res, value = TRUE)))
  expect_equal(got, round(expected, 3), tolerance = 1e-3)
})

test_that("folds are drawn over animals, not records (CV-2)", {
  skip_fake()
  input <- tempfile("in"); dir.create(input)
  sim <- fake_cv_inputs(input, n_animals = 100, n_traits = 1, max_rec = 4, seed = 6)
  out <- run_fake_cva(input, 1)
  for (r in 1:2) {
    ids <- unlist(lapply(1:5, function(f)
      as.integer(readLines(file.path(out, sprintf("run%d/fold%d/test_ids_run%d_fold%d.txt", r, f, r, f))))))
    expect_setequal(ids, sim$truth$id)                        # each animal validated exactly once per run
    expect_false(anyDuplicated(ids) > 0)
    for (f in 1:5) {                                          # a fold masks all records of its animals and no others
      d <- utils::read.table(file.path(out, sprintf("run%d/fold%d/renf90_run%d_fold%d.dat", r, f, r, f)))
      fold_ids <- as.integer(readLines(file.path(out, sprintf("run%d/fold%d/test_ids_run%d_fold%d.txt", r, f, r, f))))
      expect_identical(d[[1]] == -999, d[[3]] %in% fold_ids)
    }
  }
})

test_that("a yhat_residual that does not line up with the data stops the analysis", {
  skip_fake()
  input <- tempfile("in"); dir.create(input)
  fake_cv_inputs(input, n_animals = 60, n_traits = 1, seed = 7)
  execs <- tempfile("execs"); dir.create(execs); fake_bf90_execs(execs)
  pred <- readLines(file.path(execs, "predictf90"))             # make predictf90 drop the last record
  pred <- sub("write.table(round(cbind(dat[[idc]], ys, yh, res), 6)",
              "write.table(head(round(cbind(dat[[idc]], ys, yh, res), 6), -1)", pred, fixed = TRUE)
  writeLines(pred, file.path(execs, "predictf90"))
  out <- tempfile("out"); dir.create(out)
  Sys.setenv(FAKE_BF90_TRUTH = file.path(input, "truth.txt"))
  expect_error(utils::capture.output(suppressWarnings(run_cva(
    missing_value_code = -999, animal_effect = 2, h2 = 0.4, num_runs = 1, num_folds = 3,
    path_2_execs = execs, input_files_dir = input, output_files_dir = out,
    output_table_name = "cv.txt", verbose = FALSE))), "does not line up")
})

test_that("a repeatability model with a permanent-environment effect runs (CV-4)", {
  skip_fake()
  input <- tempfile("in"); dir.create(input)
  sim <- fake_cv_inputs(input, n_animals = 90, n_traits = 1, max_rec = 3, pe = TRUE, seed = 8)
  out <- run_fake_cva(input, 1)
  expect_true(file.exists(file.path(out, "cv.txt")))
  for (f in 1:5)                                                 # the pedigree, and only it, is linked into each fold
    expect_true(file.exists(file.path(out, sprintf("run1/fold%d/renadd02.ped", f))))
  ids <- unlist(lapply(1:5, function(f)
    as.integer(readLines(file.path(out, sprintf("run1/fold%d/test_ids_run1_fold%d.txt", f, f))))))
  expect_setequal(ids, sim$truth$id)
})

test_that("a model with no FILE line at all runs", {
  skip_fake()
  input <- tempfile("in"); dir.create(input)
  fake_cv_inputs(input, n_animals = 60, n_traits = 1, ped = FALSE, seed = 10)
  out <- run_fake_cva(input, 1, runs = 1, folds = 3)
  expect_true(file.exists(file.path(out, "cv.txt")))
})

test_that("multi-trait runs mask every trait of the validation animals by default (CV-6)", {
  skip_fake()
  input <- tempfile("in"); dir.create(input)
  sim <- fake_cv_inputs(input, n_animals = 80, n_traits = 2, miss_trait2 = 0.2, seed = 12)
  out <- run_fake_cva(input, 2, runs = 1, folds = 4)                      # default mask_traits = "all"
  for (t in 1:2) for (f in 1:4) {
    d   <- utils::read.table(file.path(out, sprintf("trait%d/run1/fold%d/renf90_run1_fold%d.dat", t, f, f)))
    ids <- d[[4]][d[[4]] %in% as.integer(readLines(file.path(out, sprintf("trait%d/run1/fold%d/test_ids_run1_fold%d.txt", t, f, f))))]
    expect_true(all(d[[1]][d[[4]] %in% ids] == -999) && all(d[[2]][d[[4]] %in% ids] == -999))
  }
  expect_true(any(grepl("mask_traits = all", readLines(file.path(out, "cv.txt")))))
})

test_that("mask_traits = \"target\" masks only the validated trait, with a warning (CV-6)", {
  skip_fake()
  input <- tempfile("in"); dir.create(input)
  fake_cv_inputs(input, n_animals = 60, n_traits = 2, seed = 13)
  execs <- tempfile("execs"); dir.create(execs); fake_bf90_execs(execs)
  out <- tempfile("out"); dir.create(out)
  Sys.setenv(FAKE_BF90_TRUTH = file.path(input, "truth.txt"))
  expect_warning(utils::capture.output(run_cva(
    missing_value_code = -999, animal_effect = 2, h2 = c(0.5, 0.5), multivariate = 2, mask_traits = "target",
    num_runs = 1, num_folds = 3, path_2_execs = execs, input_files_dir = input, output_files_dir = out,
    output_table_name = "cv.txt", verbose = FALSE)), "other traits stay observed")
  d <- utils::read.table(file.path(out, "trait1/run1/fold1/renf90_run1_fold1.dat"))
  expect_true(any(d[[1]] == -999)); expect_false(any(d[[2]] == -999))
})

test_that("y* keeps every random effect, and a mismatched h2 is flagged (CV-8)", {
  skip_fake()
  input <- tempfile("in"); dir.create(input)
  fake_cv_inputs(input, n_animals = 60, n_traits = 1, max_rec = 2, pe = TRUE, seed = 14)   # variances 1, 1, 1 -> h2 = 1/3
  execs <- tempfile("execs"); dir.create(execs); fake_bf90_execs(execs)
  out <- tempfile("out"); dir.create(out)
  Sys.setenv(FAKE_BF90_TRUTH = file.path(input, "truth.txt"))
  expect_warning(utils::capture.output(run_cva(
    missing_value_code = -999, animal_effect = 2, h2 = 0.5, num_runs = 1, num_folds = 3,
    path_2_execs = execs, input_files_dir = input, output_files_dir = out,
    output_table_name = "cv.txt", verbose = FALSE)), "imply h2 = 0.333")
  expect_true("OPTION include_effects 2 3" %in% readLines(file.path(out, "full_data", "renf90_predict.par")))
})

test_that("the animal column is read from renf90.par when renf90.dat has a weight column (CV-3)", {
  skip_fake()
  plain <- tempfile("in"); dir.create(plain); fake_cv_inputs(plain, n_animals = 80, n_traits = 1, seed = 15)
  wtd   <- tempfile("in"); dir.create(wtd);   fake_cv_inputs(wtd, n_animals = 80, n_traits = 1, seed = 15, weight = TRUE)
  expect_equal(.par_effect_column(readLines(file.path(wtd, "renf90.par")), 2), 4)   # trait, weight, CG, animal
  a <- readLines(file.path(run_fake_cva(plain, 1), "cv.txt"))
  b <- readLines(file.path(run_fake_cva(wtd, 1), "cv.txt"))
  expect_identical(b, a)                     # weights of 1 change nothing; the CG column is not used as the ID
})

test_that("multivariate must match the number of traits in renf90.par", {
  skip_fake()
  input <- tempfile("in"); dir.create(input); fake_cv_inputs(input, n_animals = 60, n_traits = 2, seed = 16)
  expect_error(run_fake_cva(input, 1), "renf90.par has 2 trait")
})

test_that("dispersion (b1) and mean bias are reported, computed from y* and the EBVs (CV-7)", {
  skip_fake()
  input <- tempfile("in"); dir.create(input); fake_cv_inputs(input, n_animals = 120, n_traits = 1, seed = 21)
  out <- run_fake_cva(input, 1)
  res <- readLines(file.path(out, "cv.txt"))
  avg <- function(m) as.numeric(sub(".* ", "", grep(paste0("^", m, " Average"), res, value = TRUE)))
  expect_length(avg("dispersion \\(b1\\)"), 1)
  expect_length(avg("mean bias"), 1)
  expect_false(any(grepl("^bias ", res)))
  # recompute run 1 from the files run_cva leaves behind
  e <- do.call(rbind, lapply(1:5, function(f) utils::read.table(file.path(out, sprintf("run1/fold%d/ebvs_for_cv_run1_fold%d.dat", f, f)), header = TRUE)))
  yh <- utils::read.table(file.path(out, "full_data", "yhat_residual"))
  ys <- data.frame(V3 = yh$V1, ys = yh$V2)
  m <- merge(e, ys, by = "V3")
  per_run <- function(metric) as.numeric(sub(".* ", "", grep(paste0("^", metric, " Run 1 "), res, value = TRUE)))
  expect_equal(per_run("dispersion \\(b1\\)"), round(unname(coef(lm(ys ~ V4, m))[2]), 3))
  expect_equal(per_run("mean bias"), round(mean(m$ys - m$V4), 3))
})

test_that("run_cva returns its results and accepts the 1.0 name random_effect_col with a warning (PK-5)", {
  skip_fake()
  input <- tempfile("in"); dir.create(input)
  fake_cv_inputs(input, n_animals = 60, n_traits = 1, seed = 3)
  execs <- tempfile("execs"); dir.create(execs); fake_bf90_execs(execs)
  old_truth <- Sys.getenv("FAKE_BF90_TRUTH")
  Sys.setenv(FAKE_BF90_TRUTH = file.path(input, "truth.txt"))
  on.exit(Sys.setenv(FAKE_BF90_TRUTH = old_truth), add = TRUE)
  cva <- function(...) {
    out <- tempfile("out"); dir.create(out); res <- NULL
    utils::capture.output(res <- run_cva(missing_value_code = -999, h2 = 0.4, num_runs = 1, num_folds = 3,
                                         path_2_execs = execs, input_files_dir = input, output_files_dir = out,
                                         output_table_name = "cv.txt", seed = 7, verbose = FALSE, ...))
    res
  }
  new <- suppressWarnings(cva(animal_effect = 2))
  expect_named(new, c("summary", "runs", "file"))
  expect_identical(as.character(new$summary$Metric), c("predictive ability", "dispersion (b1)", "mean bias", "accuracy"))
  expect_true(file.exists(new$file))
  expect_true(any(grepl("animal_effect = 2", readLines(new$file))))
  expect_warning(old <- cva(random_effect_col = 2), "'random_effect_col' is deprecated")
  expect_equal(old$summary, new$summary)
  expect_error(cva(animal_effect = 2, random_effect_col = 2), "only")
})

test_that("renf90.dat is read on any whitespace and metrics are averaged before rounding (CV-11, CV-14)", {
  skip_fake()
  a <- tempfile("in"); dir.create(a); fake_cv_inputs(a, n_animals = 80, n_traits = 1, seed = 31)
  b <- tempfile("in"); dir.create(b); file.copy(list.files(a, full.names = TRUE), b)
  dat <- readLines(file.path(b, "renf90.dat"))                  # same data, other spacing
  writeLines(paste0("   ", gsub(" ", "   ", trimws(dat))), file.path(b, "renf90.dat"))
  cva <- function(input) {
    execs <- tempfile("execs"); dir.create(execs); fake_bf90_execs(execs)
    out <- tempfile("out"); dir.create(out); res <- NULL
    old <- Sys.getenv("FAKE_BF90_TRUTH"); Sys.setenv(FAKE_BF90_TRUTH = file.path(input, "truth.txt"))
    on.exit(Sys.setenv(FAKE_BF90_TRUTH = old), add = TRUE)
    utils::capture.output(res <- suppressWarnings(run_cva(
      missing_value_code = -999, animal_effect = 2, h2 = 0.4, num_runs = 2, num_folds = 4, path_2_execs = execs,
      input_files_dir = input, output_files_dir = out, output_table_name = "cv.txt", seed = 5, verbose = FALSE)))
    res
  }
  ra <- cva(a); rb <- cva(b)
  expect_equal(rb$summary, ra$summary)                         # spacing does not change anything
  runs <- ra$runs$Value[ra$runs$Metric == "predictive ability"]
  expect_equal(ra$summary$Value[1], mean(runs))                # average of unrounded runs
  expect_true(any(ra$runs$Value != round(ra$runs$Value, 3)))   # returned at full precision
  file_avg <- grep("^predictive ability Average", readLines(ra$file), value = TRUE)
  expect_equal(as.numeric(sub(".* ", "", file_avg)), round(mean(runs), 3))
})

test_that("run_cva checks num_runs, num_folds and h2 (CV-16)", {
  skip_fake()
  input <- tempfile("in"); dir.create(input); fake_cv_inputs(input, n_animals = 6, n_traits = 1, seed = 2)
  out <- tempfile("out"); dir.create(out)
  go <- function(...) run_cva(missing_value_code = -999, animal_effect = 2, path_2_execs = tempdir(),
                              input_files_dir = input, output_files_dir = out, output_table_name = "cv.txt",
                              verbose = FALSE, ...)
  expect_error(go(h2 = 0.4, num_runs = 1, num_folds = 1), "num_folds' must be a whole number >= 2")
  expect_error(go(h2 = 0.4, num_runs = 1.5, num_folds = 3), "num_runs")
  expect_error(go(h2 = 0, num_runs = 1, num_folds = 3), "greater than 0")
  expect_error(go(h2 = 1.2, num_runs = 1, num_folds = 3), "at most 1")
  execs <- tempfile("execs"); dir.create(execs); fake_bf90_execs(execs)
  old <- Sys.getenv("FAKE_BF90_TRUTH"); Sys.setenv(FAKE_BF90_TRUTH = file.path(input, "truth.txt"))
  on.exit(Sys.setenv(FAKE_BF90_TRUTH = old), add = TRUE)
  expect_error(utils::capture.output(suppressWarnings(run_cva(
    missing_value_code = -999, animal_effect = 2, h2 = 0.4, num_runs = 1, num_folds = 10, path_2_execs = execs,
    input_files_dir = input, output_files_dir = out, output_table_name = "cv.txt", verbose = FALSE))),
    "num_folds = 10 but only 6 animals can be tested")
})

test_that("run_cva only reads input_files_dir, also when the results go to the same folder (CV-12)", {
  skip_fake()
  snapshot <- function(d) { f <- list.files(d); f <- f[!dir.exists(file.path(d, f))]
                            stats::setNames(unname(tools::md5sum(file.path(d, f))), f) }
  input <- tempfile("in"); dir.create(input); fake_cv_inputs(input, n_animals = 60, n_traits = 1, seed = 8)
  writeLines("the user's own solutions", file.path(input, "solutions"))       # from an earlier run_blup()
  writeLines("the user's own y*", file.path(input, "yhat_residual"))
  before <- snapshot(input)
  out <- run_fake_cva(input, 1, runs = 1, folds = 3)                          # results elsewhere
  expect_identical(snapshot(input), before)                                   # nothing added, changed or moved
  expect_true(all(file.exists(file.path(out, "full_data", c("solutions", "yhat_residual", "renf90_predict.par")))))
  expect_false(file.exists(file.path(out, "solutions")))
  execs <- tempfile("execs"); dir.create(execs); fake_bf90_execs(execs)        # results in the input folder
  old_truth <- Sys.getenv("FAKE_BF90_TRUTH"); Sys.setenv(FAKE_BF90_TRUTH = file.path(input, "truth.txt"))
  on.exit(Sys.setenv(FAKE_BF90_TRUTH = old_truth), add = TRUE)
  utils::capture.output(suppressWarnings(run_cva(
    missing_value_code = -999, animal_effect = 2, h2 = 0.4, num_runs = 1, num_folds = 3, path_2_execs = execs,
    input_files_dir = input, output_files_dir = input, output_table_name = "cv.txt", verbose = FALSE)))
  after <- snapshot(input)
  expect_identical(after[names(before)], before)                              # the user's files are untouched
  expect_setequal(setdiff(names(after), names(before)), "cv.txt")             # only the results table is added
})

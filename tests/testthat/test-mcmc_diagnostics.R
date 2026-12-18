# Regression tests for mcmc_diagnostics() (review finding MD-1).

diag_quiet <- function(dir) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  suppressWarnings(suppressMessages(mcmc_diagnostics(input_files_dir = dir, animal_effect = 3, verbose = FALSE)))
}
desc4 <- c("1 3 3 1 1", "2 4 4 1 1", "3 5 5 1 1", "4 0 0 1 1")

test_that("a well-mixed chain stored every 10 rounds is not flagged (MD-1)", {
  skip_if_not_installed("coda")
  set.seed(3); n <- 4000
  V <- cbind(rgamma(n, 300, 1000), rgamma(n, 100, 1000), rgamma(n, 200, 1000), rgamma(n, 600, 1000))
  thinned <- tempfile(); dir.create(thinned)
  write_gibbs_samples(file.path(thinned, "gibbs_samples"), desc4, V, seq(20010, by = 10, length.out = n))
  every   <- tempfile(); dir.create(every)
  write_gibbs_samples(file.path(every, "gibbs_samples"), desc4, V, seq(20001, by = 1, length.out = n))
  a <- diag_quiet(thinned); b <- diag_quiet(every)
  expect_true(a$converged)
  expect_true(all(a$table$raftery_I < 2))
  expect_equal(a$table$raftery_I, b$table$raftery_I)          # same samples -> same I, whatever the interval
  expect_equal(a$suggested$gibbs_burn, 10 * b$suggested$gibbs_burn, tolerance = 0.01)   # reported in rounds
})

test_that("suggested storage interval follows the autocorrelation, in rounds", {
  skip_if_not_installed("coda")
  set.seed(4); n <- 6000
  ar <- function(phi, mu, s) { x <- numeric(n); x[1] <- 0; e <- rnorm(n)
    for (i in 2:n) x[i] <- phi * x[i - 1] + e[i]; mu + s * x }
  V <- cbind(ar(0.9, 0.3, 0.01), ar(0.5, 0.1, 0.01), ar(0.5, 0.2, 0.01), ar(0.5, 0.6, 0.01))
  d <- tempfile(); dir.create(d)
  write_gibbs_samples(file.path(d, "gibbs_samples"), desc4, V, seq(1005, by = 5, length.out = n))
  r <- diag_quiet(d)
  lag <- which(abs(acf(V[, 1], lag.max = 200, plot = FALSE)$acf[-1]) < 0.1)[1]   # phi = 0.9 -> about 22
  expect_equal(r$suggested$gibbs_keep, 5L * as.integer(lag))
})

test_that("Geweke limits are corrected for the number of parameters (MD-4)", {
  skip_if_not_installed("coda")
  set.seed(11); n <- 4000; conv <- logical(40)
  for (k in seq_along(conv)) {                                 # 40 converged chains, 5 parameters + h2
    V <- cbind(rgamma(n, 300, 1000), rgamma(n, 100, 1000), rgamma(n, 200, 1000), rgamma(n, 600, 1000))
    d <- tempfile(); dir.create(d)
    write_gibbs_samples(file.path(d, "gibbs_samples"), desc4, V, seq(20010, by = 10, length.out = n))
    r <- diag_quiet(d); conv[k] <- r$converged
  }
  np <- nrow(r$table)
  expect_equal(unname(r$geweke_limits), stats::qnorm(1 - c(0.05, 0.001) / (2 * np)))
  # with |z| < 2 for every parameter about 1 - 0.95^np of converged chains fail; corrected, about 5%
  expect_gte(mean(conv), 0.85)
})

test_that("Heidelberger-Welch and cross-correlations are reported, and no Rplots.pdf is left (MD-6, MD-8)", {
  skip_if_not_installed("coda")
  set.seed(12); n <- 4000
  V <- cbind(rgamma(n, 300, 1000), rgamma(n, 100, 1000), rgamma(n, 200, 1000), rgamma(n, 600, 1000))
  d <- tempfile(); dir.create(d)
  write_gibbs_samples(file.path(d, "gibbs_samples"), desc4, V, seq(20010, by = 10, length.out = n))
  old <- setwd(d); on.exit(setwd(old), add = TRUE)
  while (grDevices::dev.cur() > 1) grDevices::dev.off()       # no device open, as under Rscript
  r <- suppressWarnings(suppressMessages(mcmc_diagnostics(input_files_dir = d, animal_effect = 3, verbose = FALSE,
                                                          separate_plots = TRUE)))
  expect_false(file.exists(file.path(d, "Rplots.pdf")))
  expect_true(all(r$table$heidel_stationarity %in% c("passed", "failed")))
  expect_true(all(c("heidel_stationarity", "heidel_halfwidth") %in% names(r$table)))
  expect_false(is.null(r$heidel))
  expect_equal(dim(r$crosscorr), c(nrow(r$table), nrow(r$table)))
  expect_true(file.exists(file.path(d, "mcmc_crosscorr.pdf")))
  txt <- readLines(r$stats_file)
  expect_true(any(grepl("Cross-correlations", txt)) && any(grepl("Bonferroni", txt)))
})

test_that("a missing output folder is created; a wrong input folder creates nothing (MD-9)", {
  skip_if_not_installed("coda")
  set.seed(5); n <- 500
  V <- cbind(rgamma(n, 300, 1000), rgamma(n, 100, 1000), rgamma(n, 200, 1000), rgamma(n, 600, 1000))
  d <- tempfile(); dir.create(d)
  write_gibbs_samples(file.path(d, "gibbs_samples"), desc4, V, seq(20010, by = 10, length.out = n))
  out <- file.path(tempfile(), "diagnostics")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  r <- suppressWarnings(suppressMessages(mcmc_diagnostics(input_files_dir = d, animal_effect = 3, verbose = FALSE,
                                                          output_files_dir = out)))
  expect_true(file.exists(file.path(out, "mcmc_diagnostics.txt")))
  expect_true(file.exists(file.path(out, "mcmc_diagnostics.pdf")))
  never <- file.path(tempfile(), "never")
  expect_error(suppressWarnings(mcmc_diagnostics(input_files_dir = file.path(d, "nope"), animal_effect = 3,
                                                 verbose = FALSE, output_files_dir = never)))
  expect_false(dir.exists(never))
})

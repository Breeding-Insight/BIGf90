# Tests for manhattan_plot() and qq_plot() on a simulated snp_sol table.
# Plots are written to temporary files (save_to), so no graphics device is
# left open and nothing is written to the working directory.

sim_snp_sol <- function(n = 90) {
  set.seed(1)
  data.frame(trait = 1, effect = 2, snp = seq_len(n), chr = rep(1:3, each = n / 3),
             pos = rep(seq(1e5, 3e6, length.out = n / 3), 3),
             snp_effect = stats::rnorm(n, sd = 0.01), weight = 1,
             variance_explained = stats::rexp(n, rate = 5), var_a_hat = 1e-4)
}

test_that("qq_plot writes save_to and closes its device (per chromosome too)", {
  d  <- sim_snp_sol()
  n0 <- length(grDevices::dev.list())
  f  <- tempfile(fileext = ".pdf")
  lam <- qq_plot(d, per_chromosome = TRUE, save_to = f)
  expect_true(file.exists(f))
  expect_equal(nrow(lam), 3)
  expect_equal(length(grDevices::dev.list()), n0)    # no device left open
  lam_all <- qq_plot(d, gc_correct = TRUE, save_to = tempfile(fileext = ".pdf"))
  expect_equal(lam_all$lambda, 1)                    # genomic control recentres lambda
})

test_that("manhattan_plot returns the plotted data and draws threshold lines", {
  d  <- sim_snp_sol()
  n0 <- length(grDevices::dev.list())
  f  <- tempfile(fileext = ".pdf")
  res <- manhattan_plot(d, statistic = "pvalue", threshold = "bonferroni", save_to = f)
  expect_true(file.exists(f))
  expect_named(res, c("chr", "pos", "y", "x_cum"))
  expect_equal(nrow(res), nrow(d))
  expect_equal(length(grDevices::dev.list()), n0)
  expect_error(manhattan_plot(d, threshold = "bonferroni", save_to = tempfile(fileext = ".pdf")),
               "apply only to statistic")      # multiple-testing lines are refused on the variance plot
})

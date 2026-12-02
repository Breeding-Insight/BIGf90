# Regression tests for the shared heritability calculation used by calc_h2(), mcmc_diagnostics() and
# run_cva() (review findings CH-1, CH-2, CH-5, MD-3, U-7, U-8).

diag_h2 <- function(dir, ...) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  suppressWarnings(suppressMessages(mcmc_diagnostics(input_files_dir = dir, verbose = FALSE, ...)))
}
chain <- function(means, n = 3000, seed = 1) {        # independent draws around the given means
  set.seed(seed)
  sapply(means, function(m) m + stats::rnorm(n, 0, 0.02))
}
write_postgibbs <- function(path, vals, rounds)
  utils::write.table(cbind(seq_len(nrow(vals)), rounds, ncol(vals), vals), path,
                     row.names = FALSE, col.names = FALSE)

## direct-maternal model: animal = effect 2, maternal = effect 3 in one RANDOM_GROUP
desc_mat <- c("1 2 2 1 1", "2 2 3 1 1", "3 3 3 1 1", "4 0 0 1 1")
true_mat <- c(a = 0.30, am = -0.06, m = 0.20, e = 0.50)
willham  <- function(V) V[, 1] / (V[, 1] + V[, 3] + V[, 2] + V[, 4])   # a / (a + m + am + e)

test_that("direct-maternal h2 uses Willham's phenotypic variance in every function (CH-1, MD-3)", {
  skip_if_not_installed("coda")
  V <- chain(true_mat); d <- tempfile(); dir.create(d)
  write_gibbs_samples(file.path(d, "gibbs_samples"), desc_mat, V, seq(1001, length.out = nrow(V)))
  h_s <- calc_h2(random_effect = 2, input_files_dir = d, from_postmean = FALSE, verbose = FALSE)
  dg  <- diag_h2(d, random_effect = 2)
  expect_equal(h_s$h2, mean(willham(V)))
  expect_equal(unname(dg$heritability$mean), h_s$h2)                    # same number in both functions
  expect_equal(h_s$sigma_p, mean(rowSums(V)))
  expect_equal(dg$table$parameter[1:4], c("genetic_var", "cov_2_3", "var_eff3", "residual_var"))

  # postgibbsf90 names the direct-maternal group by its first effect only (format of a real postmean)
  writeLines(c(" G matrix for effect =           2", "  0.30000     -0.60000E-01",
               " -0.60000E-01  0.20000    ", " R matrix", "  0.50000    "), file.path(d, "postmean"))
  expect_error(calc_h2(2, d, verbose = FALSE), "renf90.par was not found")   # 2 x 2 block, 1 trait: effects unknown
  writeLines(c("RANDOM_RESIDUAL VALUES", "  0.50000", " RANDOM_GROUP", "     2     3", " RANDOM_TYPE",
               " add_an_upginb", " FILE", "renadd02.ped", "(CO)VARIANCES", "  0.30000  -0.06000",
               " -0.06000   0.20000"), file.path(d, "renf90.par"))
  h_p <- calc_h2(random_effect = 2, input_files_dir = d, verbose = FALSE)        # effects 2 3 from renf90.par
  expect_equal(h_p$h2, 0.30 / 0.94)                    # e89625e gave 0.30 / 0.80 (maternal terms dropped)
  expect_equal(calc_h2(2, d, cov_weight = 0, verbose = FALSE)$h2, 0.30 / 1.00)
  writeLines(c(" G matrix for effect =           2           3", "  0.30000     -0.60000E-01",
               " -0.60000E-01  0.20000    ", " R matrix", "  0.50000    "), file.path(d, "postmean"))
  expect_equal(calc_h2(2, d, verbose = FALSE)$h2, 0.30 / 0.94)                  # CH-2: "= 2 3" also read
})

test_that("a covariance stored in both triangles is counted once", {
  V <- chain(true_mat); d <- tempfile(); dir.create(d)
  write_gibbs_samples(file.path(d, "gibbs_samples"), c(desc_mat[1:2], "3 3 2 1 1", desc_mat[3:4]),
                      cbind(V[, 1:2], V[, 2], V[, 3:4]), seq(1001, length.out = nrow(V)))
  expect_equal(calc_h2(2, d, from_postmean = FALSE, verbose = FALSE)$h2, mean(willham(V)))
})

test_that("permanent-environment model: PE variance is in sigma_p, result unchanged from v1.0.2", {
  V <- chain(c(0.30, 0.15, 0.55)); d <- tempfile(); dir.create(d)
  write_gibbs_samples(file.path(d, "gibbs_samples"), c("1 2 2 1 1", "2 3 3 1 1", "3 0 0 1 1"), V,
                      seq(1001, length.out = nrow(V)))
  h <- calc_h2(2, d, from_postmean = FALSE, verbose = FALSE)
  expect_equal(h$h2, mean(V[, 1] / rowSums(V)))
  expect_equal(h$sigma_e, mean(V[, 3]))
  expect_true(h$h2_hpd_low < h$h2_median && h$h2_median < h$h2_hpd_high)
})

## two traits, one animal effect (2): G0 and R0 of the simulated test data
desc_2t <- c("1 2 2 1 1", "2 2 2 1 2", "3 2 2 2 2", "4 0 0 1 1", "5 0 0 1 2", "6 0 0 2 2")
true_2t <- c(0.30, 0.1732, 0.40, 0.70, 0.1296, 0.60)

test_that("two-trait model: one h2 per trait, between-trait covariances left out (CH-5, MD-3, U-7)", {
  skip_if_not_installed("coda")
  V <- chain(true_2t); d <- tempfile(); dir.create(d)
  write_gibbs_samples(file.path(d, "gibbs_samples"), desc_2t, V, seq(1001, length.out = nrow(V)))
  h1 <- mean(V[, 1] / (V[, 1] + V[, 4])); h2 <- mean(V[, 3] / (V[, 3] + V[, 6]))
  h <- calc_h2(2, d, from_postmean = FALSE, verbose = FALSE)
  expect_equal(h$h2, c(trait1 = h1, trait2 = h2))
  dg <- diag_h2(d, random_effect = 2)
  expect_equal(dg$table$parameter[1:6], c("genetic_var_t1", "cov_eff2_t1_t2", "genetic_var_t2",
                                          "residual_var_t1", "residual_cov_t1_t2", "residual_var_t2"))
  expect_equal(unname(c(dg$heritability$trait1$mean, dg$heritability$trait2$mean)), c(h1, h2))

  writeLines(c(" G matrix for effect =           2", "  0.30000      0.17320", "  0.17320      0.40000",
               " R matrix", "  0.70000      0.12960", "  0.12960      0.60000"), file.path(d, "postmean"))
  expect_equal(calc_h2(2, d, verbose = FALSE)$h2, c(trait1 = 0.30, trait2 = 0.40))
})

test_that("postgibbs_samples is labelled from gibbs_samples (U-8)", {
  skip_if_not_installed("coda")
  V <- chain(true_2t); d <- tempfile(); dir.create(d)
  write_gibbs_samples(file.path(d, "gibbs_samples"), desc_2t, V, seq(1001, length.out = nrow(V)))
  write_postgibbs(file.path(d, "postgibbs_samples"), V, seq(1001, length.out = nrow(V)))
  a <- diag_h2(d, random_effect = 2, source = "postgibbs")
  b <- diag_h2(d, random_effect = 2)
  expect_equal(a$table$parameter, b$table$parameter)
  expect_equal(a$heritability, b$heritability)

  file.remove(file.path(d, "gibbs_samples"))                  # no labels: no heritability, and a warning
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  expect_warning(r <- mcmc_diagnostics(input_files_dir = d, random_effect = 2, source = "postgibbs",
                                       verbose = FALSE), "cannot be labelled")
  expect_null(r$heritability)
})

test_that("the renf90.par check in run_cva uses the same formula", {
  par <- c("RANDOM_RESIDUAL VALUES", "  0.50000", " RANDOM_GROUP", "     2     3", " RANDOM_TYPE",
           " add_an_upginb", " FILE", "renadd02.ped", "(CO)VARIANCES", "  0.30000  -0.06000",
           " -0.06000   0.20000", "OPTION missing -999")
  vc <- .read_par_vc(par)
  expect_equal(unname(.h2_from_vc(vc$values, vc$desc, 2)$h2[1, ]), 0.30 / 0.94)
  expect_error(.h2_from_vc(vc$values, vc$desc, 5), "No variance for effect 5")
})

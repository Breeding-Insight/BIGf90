# The R-side steps of the vignette, run on the toy data set in inst/extdata/toy (review finding PK-2).
# Every BLUPF90 output there comes from a real run (data-raw/make_toy_data.R), so these tests check the
# readers against the programs' actual formats, on every platform and without the programs.

toy_dir <- function() {
  d <- system.file("extdata", "toy", package = "BIGf90")
  if (!nzchar(d)) d <- normalizePath(test_path("..", "..", "inst", "extdata", "toy"), mustWork = FALSE)
  d
}

test_that("the toy data set is installed with every file the vignette reads", {
  toy <- toy_dir()
  expect_true(dir.exists(toy))
  need <- c("README.txt", "raw/pheno.txt", "raw/ped.txt", "raw/toy_blup.par", "raw/truth.csv",
            "raw/geno_slice.ped", "raw/geno_slice.map", "blup/renf90.par", "blup/solutions",
            "gibbs/gibbs_samples", "gibbs/postmean", "gibbs/renf90.par", "gwas/snp_sol",
            "gwas/windows_variance", "cv/cv_results.txt")
  expect_true(all(file.exists(file.path(toy, need))), info = paste(need[!file.exists(file.path(toy, need))]))
  expect_length(list.files(file.path(toy, "blup"), pattern = "^renadd[0-9]+\\.ped$"), 1)
})

test_that("write_par reproduces the toy parameter file and write_geno reads the toy slice", {
  toy <- toy_dir(); skip_if_not(dir.exists(toy))
  tmp <- tempfile(); dir.create(tmp)
  lines <- write_par(file = file.path(tmp, "toy.par"), datafile = "pheno.txt", traits = 3,
                     residual_variance = 0.70,
                     effects = list(cg     = list(col = 2, type = "cross", class = "alpha"),
                                    animal = list(col = 1, type = "cross", class = "alpha")),
                     random = 1, covariances = 0.30, pedigree_file = "ped.txt",
                     ped_depth = 0, inbreeding = TRUE, missing_value = -999, options = "sol se")
  expect_identical(lines, readLines(file.path(toy, "raw", "toy_blup.par")))   # the vignette says so
  ids <- suppressMessages(write_geno(ped = file.path(toy, "raw", "geno_slice.ped"),
                                     map = file.path(toy, "raw", "geno_slice.map"),
                                     file = file.path(tmp, "geno.txt"), map_out = file.path(tmp, "geno.mapout")))
  expect_length(ids, 10)
  g <- readLines(file.path(tmp, "geno.txt"))
  expect_true(all(nchar(sub("^\\S+\\s+", "", g)) == 40))
  expect_identical(readLines(file.path(tmp, "geno.mapout"), n = 1), "SNP_ID CHR POS SNP_NAME")
})

test_that("calc_h2 and mcmc_diagnostics agree on the toy Gibbs run", {
  toy <- toy_dir(); skip_if_not(dir.exists(toy))
  gd <- file.path(toy, "gibbs")
  hp <- calc_h2(animal_effect = 2, input_files_dir = gd, verbose = FALSE)
  hs <- calc_h2(animal_effect = 2, input_files_dir = gd, from_postmean = FALSE, verbose = FALSE)
  expect_true(hp$h2 > 0 && hp$h2 < 1)
  expect_equal(hp$h2, hs$h2, tolerance = 0.05)                # posterior mean of ratios vs ratio of means
  expect_true(hs$h2_hpd_low < hs$h2 && hs$h2 < hs$h2_hpd_high)
  skip_if_not_installed("coda")
  tmp <- tempfile(); dir.create(tmp)
  pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  d <- suppressWarnings(mcmc_diagnostics(input_files_dir = gd, animal_effect = 2, output_files_dir = tmp,
                                         verbose = FALSE))
  expect_equal(d$heritability$mean, hs$h2, tolerance = 1e-6)   # same samples, same calculation
  expect_true(file.exists(file.path(tmp, "mcmc_diagnostics.pdf")))
  expect_false(file.exists(file.path(gd, "mcmc_diagnostics.pdf")))   # nothing written into the package
})

test_that("clean_ebvs maps the toy solutions to the original IDs, with SE and reliability", {
  toy <- toy_dir(); skip_if_not(dir.exists(toy))
  tmp <- tempfile(); dir.create(tmp)
  utils::capture.output(e <- suppressMessages(
    clean_ebvs(animal_effect = 2, solutions_output_name = "ebvs.txt",
               input_files_dir = file.path(toy, "blup"), output_files_dir = tmp)))
  ped <- utils::read.table(file.path(toy, "raw", "ped.txt"), colClasses = "character")
  expect_setequal(e$ID, ped$V1)                                # ped_depth = 0: every animal
  expect_named(e, c("ID", "EBV", "SE", "REL"))
  expect_true(all(e$REL >= 0 & e$REL <= 1))
  expect_identical(attr(e, "file"), file.path(normalizePath(tmp), "ebvs.txt"))
  truth <- utils::read.csv(file.path(toy, "raw", "truth.csv"))
  m <- merge(e, truth, by.x = "ID", by.y = "id")
  expect_gt(stats::cor(m$EBV, m$tbv), 0.3)                     # a wrong ID map gives about 0
})

test_that("the toy GWAS plots use every SNP for the lines and lambda, and the CV table has the new metrics", {
  toy <- toy_dir(); skip_if_not(dir.exists(toy))
  gw <- file.path(toy, "gwas")
  pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  n_snp <- nrow(.read_snp_sol(file.path(gw, "snp_sol")))
  mp <- manhattan_plot(gw, statistic = "pvalue", threshold = "bonferroni")
  expect_equal(unname(attr(mp, "thresholds")), -log10(0.05 / n_snp))
  mp1 <- manhattan_plot(gw, statistic = "pvalue", threshold = "bonferroni", chromosomes = 1)
  expect_equal(attr(mp1, "thresholds"), attr(mp, "thresholds"))
  expect_s3_class(manhattan_plot(gw, by = "window"), "data.frame")
  lam <- qq_plot(gw, per_chromosome = TRUE)
  expect_setequal(lam$chr, c(1, 2, 3))
  expect_true(all(is.finite(lam$lambda)))
  cv <- readLines(file.path(toy, "cv", "cv_results.txt"))
  expect_true(any(grepl("^dispersion \\(b1\\) Average", cv)))
  expect_true(any(grepl("^mean bias Average", cv)))
})

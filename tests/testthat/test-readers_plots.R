# Tests for clean_ebvs(), the postGSf90 file readers and the GWAS plot statistics (review finding PK-1).

in_tmp <- function(code) { d <- tempfile(); dir.create(d); old <- setwd(d); on.exit(setwd(old), add = TRUE); force(code) }

test_that("clean_ebvs maps renumbered levels back to the original IDs", {
  in_tmp({
    writeLines(c(" trait/effect level  solution", "1 1 1 0.5", "1 2 1 0.10", "1 2 2 -0.20", "1 2 3 0.30"),
               "solutions")
    writeLines(c("A01 0.00 2", "A02 0.00 3", "A03 0.25 1"), "renf90.inb")   # original id, F, renumbered id
    out <- suppressMessages(utils::capture.output(e <- clean_ebvs(2, "ebv.txt")))
    expect_identical(e$ID, c("A01", "A02", "A03"))
    expect_equal(e$EBV, c(-0.20, 0.30, 0.10))                               # effect 1 solutions not mixed in
    expect_true(file.exists("ebv.txt"))
    expect_error(clean_ebvs(5, "x.txt"), "No solutions found for effect 5")
  })
})

test_that("clean_ebvs gives one EBV column per trait in multi-trait models", {
  in_tmp({
    writeLines(c(" trait/effect level  solution", "1 2 1 0.1", "1 2 2 0.2", "2 2 1 1.1", "2 2 2 1.2"), "solutions")
    writeLines(c("X 0 1", "Y 0 2"), "renf90.inb")
    utils::capture.output(e <- clean_ebvs(2, "ebv.txt", multivariate = 2, trait_names = c("bw", "ww")))
    expect_identical(names(e), c("ID", "bw", "ww"))
    expect_equal(e$ww, c(1.1, 1.2))
  })
})

test_that(".read_snp_sol reads files with and without the postGSf90 header line", {
  rows <- c("1 2 1 1 100 0.010 1.0 0.20 0.0004", "1 2 2 1 200 -0.020 1.1 0.30 0.0004")
  a <- tempfile(); writeLines(rows, a)
  b <- tempfile(); writeLines(c("trait effect snp chr pos snp_effect weight var_exp var_a_hat", rows), b)
  ra <- .read_snp_sol(a); rb <- .read_snp_sol(b)
  expect_identical(ra, rb)
  expect_identical(names(ra), c("trait", "effect", "snp", "chr", "pos", "snp_effect", "weight",
                                "variance_explained", "var_a_hat"))
  expect_equal(ra$snp_effect, c(0.01, -0.02))
})

test_that(".read_windows takes the chromosome and the window midpoint", {
  f <- tempfile()
  writeLines(c("1 2 1 10 10 1_1000 1_9000 0.5", "1 2 11 20 10 2_500 2_1500 1.5"), f)
  w <- .read_windows(f)
  expect_equal(w$chr, c(1, 2)); expect_equal(w$pos, c(5000, 1000)); expect_equal(w$variance_explained, c(0.5, 1.5))
})

test_that("chi-square, lambda and FDR helpers give known values", {
  d <- data.frame(snp_effect = c(2, 1), var_a_hat = c(1, 4))
  expect_equal(.snp_chisq(d), c(4, 0.25))
  expect_error(.snp_chisq(data.frame(snp_effect = 1, var_a_hat = 0)), "No p-values available")
  expect_equal(.lambda_gc(rep(stats::qchisq(0.5, 1), 5)), 1)
  p <- c(0.001, 0.008, 0.039, 0.041, 0.6)                  # BH at q = 0.05: p(i) <= i/5 * 0.05 -> 0.008
  expect_equal(.fdr_threshold(p, 0.05), 0.008)
  expect_true(is.na(.fdr_threshold(c(0.5, 0.9), 0.05)))
})

test_that("manhattan_plot and qq_plot compute -log10(p) and lambda from snp_sol", {
  set.seed(2)
  n <- 400
  d <- data.frame(trait = 1, effect = 2, snp = seq_len(n), chr = rep(1:4, each = n / 4),
                  pos = rep(seq_len(n / 4) * 1000, 4), snp_effect = stats::rnorm(n), weight = 1,
                  variance_explained = stats::runif(n), var_a_hat = 1)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  m <- manhattan_plot(d, statistic = "pvalue")
  expect_equal(m$y[order(m$x_cum)], -log10(stats::pchisq(d$snp_effect^2, 1, lower.tail = FALSE)), tolerance = 1e-12)
  v <- manhattan_plot(d)                                     # variance explained
  expect_equal(sort(v$y), sort(d$variance_explained))
  q <- suppressMessages(qq_plot(d))
  expect_equal(q$lambda, round(stats::median(d$snp_effect^2) / stats::qchisq(0.5, 1), 3), tolerance = 1e-3)
})

gw_data <- function(n_per = 100, infl = c(1, 1.2, 1.5, 2), seed = 3) {
  set.seed(seed); k <- length(infl)
  data.frame(trait = 1, effect = 2, snp = seq_len(n_per * k), chr = rep(seq_len(k), each = n_per),
             pos = rep(seq_len(n_per) * 1000, k), snp_effect = stats::rnorm(n_per * k) * rep(sqrt(infl), each = n_per),
             weight = 1, variance_explained = stats::runif(n_per * k), var_a_hat = 1)
}

test_that("Bonferroni and FDR lines and lambda are genome-wide when only some chromosomes are drawn (MP-1, MP-2)", {
  d <- gw_data()
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  all1 <- suppressMessages(manhattan_plot(d, statistic = "pvalue", threshold = c("bonferroni", "fdr"), alpha = 0.5))
  one  <- suppressMessages(manhattan_plot(d, statistic = "pvalue", threshold = c("bonferroni", "fdr"), alpha = 0.5,
                                          chromosomes = 1))
  expect_equal(unname(attr(one, "thresholds")["Bonferroni"]), -log10(0.5 / nrow(d)))      # m = 400, not 100
  expect_equal(attr(one, "thresholds"), attr(all1, "thresholds"))
  lam <- stats::median(d$snp_effect^2) / stats::qchisq(0.5, 1)
  expect_equal(attr(one, "lambda"), lam)
  gc1 <- manhattan_plot(d, statistic = "pvalue", gc_correct = TRUE, chromosomes = 1)
  expect_equal(gc1$y, -log10(stats::pchisq(d$snp_effect[d$chr == 1]^2 / lam, 1, lower.tail = FALSE)))
})

test_that("manhattan_plot keeps the legend above the points and draws lines above the highest point (MP-5)", {
  d <- gw_data()
  d$snp_effect[1] <- 6                                       # one strong SNP, -log10(p) about 8.7
  grDevices::pdf(NULL, width = 10, height = 4); on.exit(grDevices::dev.off(), add = TRUE)
  m <- suppressMessages(manhattan_plot(d, statistic = "pvalue", threshold = c("bonferroni", "fdr")))
  th <- attr(m, "thresholds")
  leg <- graphics::legend("topright", bty = "n", cex = 0.75, lty = 2, plot = FALSE,
                          legend = sprintf("%s (%.2f)", names(th), th))
  expect_lt(max(m$y), leg$rect$top - leg$rect$h)             # highest point is below the legend

  low <- d; low$snp_effect <- low$snp_effect / 10            # nothing near the line
  ml <- suppressMessages(manhattan_plot(low, statistic = "pvalue", threshold = 8))
  expect_gt(graphics::par("usr")[4], 8)                      # the line at y = 8 is inside the plot

  v <- manhattan_plot(d)                                     # no legend: the y range is the data's
  expect_equal(graphics::par("usr")[3:4], range(v$y) + c(-1, 1) * 0.04 * diff(range(v$y)))
})

test_that("qq_plot returns each chromosome's lambda before and after genomic control (QQ-1)", {
  d <- gw_data()
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  cs <- d$snp_effect^2; lam_all <- stats::median(cs) / stats::qchisq(0.5, 1)
  lam_chr <- as.vector(tapply(cs, d$chr, function(x) stats::median(x) / stats::qchisq(0.5, 1)))
  q <- qq_plot(d, per_chromosome = TRUE, gc_correct = TRUE)
  expect_equal(q$lambda_original, unname(lam_chr))
  expect_equal(q$lambda, unname(lam_chr / lam_all))
  q0 <- qq_plot(d, per_chromosome = TRUE)
  expect_equal(q0$lambda, unname(lam_chr)); expect_true(all(is.na(q0$lambda_original)))
  qa <- qq_plot(d, gc_correct = TRUE)
  expect_equal(qa$lambda, 1); expect_equal(qa$lambda_original, lam_all)
  q4 <- qq_plot(d, gc_correct = TRUE, chromosomes = 4)                     # corrected with the genome-wide lambda
  expect_equal(q4$lambda, unname(lam_chr[4] / lam_all))
})

test_that("clean_ebvs maps IDs from the renumbered pedigree named in renf90.par, without renf90.inb (CE-1)", {
  in_tmp({
    writeLines(c(" trait/effect level  solution", "1 1 1 0.5", "1 2 1 0.10", "1 2 2 -0.20", "1 2 3 0.30"), "solutions")
    writeLines(c("1 0 0 3 0 0 0 0 0 C9", "2 0 0 3 0 0 0 0 0 A7", "3 1 2 1 0 1 0 0 0 B8"), "renadd03.ped")
    writeLines(c("RANDOM_RESIDUAL VALUES", " 0.7", " RANDOM_GROUP", "     2", " RANDOM_TYPE", " add_an_upginb",
                 " FILE", "renadd03.ped", "(CO)VARIANCES", " 0.3"), "renf90.par")
    utils::capture.output(e <- clean_ebvs(2, "ebv.txt"))
    expect_identical(e$ID, c("C9", "A7", "B8"))
    expect_equal(e$EBV, c(0.10, -0.20, 0.30))
    expect_false(any(c("SE", "REL") %in% names(e)))
  })
})

test_that("clean_ebvs adds SE and reliability 1 - SE^2 / ((1 + F) sigma2_a) when solutions have SEs (CE-3)", {
  in_tmp({
    writeLines(c(" trait/effect level  solution  s.e.", "1 1 1 0.5 0.1", "1 2 1 0.10 0.40",
                 "1 2 2 -0.20 0.60", "1 2 3 0.30 0.30"), "solutions")
    writeLines(c("1 0 0 3 0 0 0 0 0 C9", "2 0 0 3 0 0 0 0 0 A7", "3 1 2 1 0 1 0 0 0 B8"), "renadd03.ped")
    writeLines(c("C9 0.00 1", "A7 0.00 2", "B8 0.25 3"), "renf90.inb")
    writeLines(c("RANDOM_RESIDUAL VALUES", " 0.7", " RANDOM_GROUP", "     2", " RANDOM_TYPE", " add_an_upginb",
                 " FILE", "renadd03.ped", "(CO)VARIANCES", " 0.3"), "renf90.par")
    expect_message(utils::capture.output(e <- clean_ebvs(2, "ebv.txt")), "sigma2_a = 0.3 \\(from renf90.par\\)")
    expect_equal(e$SE, c(0.40, 0.60, 0.30))
    expect_equal(e$REL, c(1 - 0.16 / 0.3, 0, 1 - 0.09 / (1.25 * 0.3)))     # 1 - 0.36/0.3 < 0 -> 0
    utils::capture.output(e2 <- suppressMessages(clean_ebvs(2, "ebv.txt", sigma_a = 0.5)))
    expect_equal(e2$REL, c(1 - 0.16 / 0.5, 1 - 0.36 / 0.5, 1 - 0.09 / (1.25 * 0.5)))
  })
})

test_that("clean_ebvs multi-trait SE and REL columns follow the trait names", {
  in_tmp({
    writeLines(c(" trait/effect level  solution  s.e.", "1 2 1 0.1 0.2", "1 2 2 0.2 0.2", "2 2 1 1.1 0.3", "2 2 2 1.2 0.3"),
               "solutions")
    writeLines(c("X 0 1", "Y 0 2"), "renf90.inb")
    utils::capture.output(e <- suppressMessages(clean_ebvs(2, "ebv.txt", multivariate = 2, trait_names = c("bw", "ww"),
                                                           sigma_a = c(0.4, 0.9))))
    expect_identical(names(e), c("ID", "bw", "SE_bw", "REL_bw", "ww", "SE_ww", "REL_ww"))
    expect_equal(e$REL_ww, rep(1 - 0.09 / 0.9, 2))
  })
})

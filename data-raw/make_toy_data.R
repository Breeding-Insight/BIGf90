## Build the toy data set shipped in inst/extdata/toy (review finding PK-2).
##
## The vignette and tests/testthat/test-toy_data.R run the R-side steps of the pipeline on these
## files, so they are evaluated when the vignette is built and on CI, where the BLUPF90 programs
## are not available. Every BLUPF90 output in inst/extdata/toy comes from a real run of the
## programs made by this script; none is written by hand.
##
## Run it from the repository root with the BLUPF90 programs installed:
##   Rscript data-raw/make_toy_data.R ~/path/to/blupf90/executables
## or, from R in the repository root: source("data-raw/make_toy_data.R"); make_toy_data(execs)
## It replaces inst/extdata/toy and takes about a minute.
##
## The script was drafted with Claude (AI); the data were generated and checked by the maintainer.

make_toy_data <- function(execs, repo = getwd(), seed = 20261202) {
  stopifnot(file.exists(file.path(repo, "DESCRIPTION")))
  execs <- normalizePath(execs)
  devtools::load_all(repo, quiet = TRUE)
  work <- file.path(tempdir(), "bigf90_toy_build")
  unlink(work, recursive = TRUE); dir.create(work)
  dest <- file.path(repo, "inst", "extdata", "toy")
  unlink(dest, recursive = TRUE)
  for (d in c("raw", "blup", "gibbs", "gwas", "cv")) dir.create(file.path(dest, d), recursive = TRUE)
  old_wd <- setwd(work); on.exit(setwd(old_wd), add = TRUE)
  set.seed(seed)

  ## ---- simulate: 4 generations, 310 animals, 3 chromosomes x 200 SNPs, 8 QTL, h2 = 0.30 ----
  n_found <- 40; n_gen <- 3; n_per_gen <- 90
  ped <- data.frame(id = sprintf("A%03d", seq_len(n_found)), sire = "0", dam = "0", gen = 0L,
                    stringsAsFactors = FALSE)
  for (g in seq_len(n_gen)) {
    prev  <- ped[ped$gen == g - 1, ]
    males <- prev$id[c(TRUE, FALSE)]; females <- prev$id[c(FALSE, TRUE)]
    sires <- sample(males, 8); dams <- sample(females, min(30, length(females)))
    ped <- rbind(ped, data.frame(id = sprintf("A%03d", nrow(ped) + seq_len(n_per_gen)),
                                 sire = sample(sires, n_per_gen, replace = TRUE),
                                 dam = sample(dams, n_per_gen, replace = TRUE), gen = g))
  }
  n <- nrow(ped); n_chr <- 3; spc <- 200; m <- n_chr * spc
  chr <- rep(seq_len(n_chr), each = spc)
  pos <- rep(round(seq(1e5, 6e7, length.out = spc)), n_chr)           # base pairs, 60 Mb chromosomes
  p   <- stats::runif(m, 0.1, 0.5)
  H1 <- H2 <- matrix(0L, n, m)
  row <- stats::setNames(seq_len(n), ped$id)
  gamete <- function(i) {                                               # one crossover per Morgan
    g <- integer(m)
    for (k in seq_len(n_chr)) {
      idx <- which(chr == k); cuts <- sort(stats::runif(stats::rpois(1, 0.6)))
      strand <- (sample(0:1, 1) + findInterval((pos[idx] - 1e5) / 6e7, cuts)) %% 2
      g[idx] <- ifelse(strand == 0, H1[i, idx], H2[i, idx])
    }
    g
  }
  for (i in seq_len(n)) {
    if (ped$sire[i] == "0") { H1[i, ] <- stats::rbinom(m, 1, p); H2[i, ] <- stats::rbinom(m, 1, p) }
    else { H1[i, ] <- gamete(row[[ped$sire[i]]]); H2[i, ] <- gamete(row[[ped$dam[i]]]) }
  }
  G <- H1 + H2
  qtl <- sort(sample(which(chr != 3), 8))                               # chromosome 3 has no QTL
  eff <- stats::rnorm(8)
  tbv <- as.vector(G[, qtl] %*% eff)
  sc  <- sqrt(0.30 / stats::var(tbv[ped$gen == 0])); tbv <- (tbv - mean(tbv[ped$gen == 0])) * sc
  phen <- which(ped$gen >= 1)
  cg   <- sprintf("G%d_CG%d", ped$gen[phen], sample(1:3, length(phen), replace = TRUE))
  cg_eff <- stats::setNames(stats::rnorm(9, 0, sqrt(0.3)), sort(unique(cg)))
  y <- round(10 + cg_eff[cg] + tbv[phen] + stats::rnorm(length(phen), 0, sqrt(0.70)), 3)
  y[sample(length(y), 10)] <- -999                                      # a few missing records
  pheno <- data.frame(id = ped$id[phen], cg = cg, y = y)
  utils::write.table(pheno, "pheno.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
  utils::write.table(ped[, 1:3], "ped.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
  gt <- which(ped$gen >= 2)                                             # 180 genotyped animals
  alle <- matrix("", length(gt), 2 * m)
  alle[, c(TRUE, FALSE)] <- ifelse(H1[gt, ] == 1, "2", "1"); alle[, c(FALSE, TRUE)] <- ifelse(H2[gt, ] == 1, "2", "1")
  writeLines(paste(ped$id[gt], ped$id[gt], ped$sire[gt], ped$dam[gt], 0, -9, apply(alle, 1, paste, collapse = " ")),
             "geno.ped")
  writeLines(paste(chr, sprintf("snp%03d", seq_len(m)), 0, sprintf("%.0f", pos)), "geno.map")
  write_geno(file = "geno.txt", ped = "geno.ped", map = "geno.map", map_out = "geno.mapout", overwrite = TRUE)

  ## ---- the model: y = contemporary group + animal + e; animal_effect = 2 ----
  par_args <- list(datafile = "pheno.txt", traits = 3, residual_variance = 0.70,
                   effects = list(cg = list(col = 2, type = "cross", class = "alpha"),
                                  animal = list(col = 1, type = "cross", class = "alpha")),
                   random = 1, covariances = 0.30, pedigree_file = "ped.txt", ped_depth = 0,
                   inbreeding = TRUE, missing_value = -999, overwrite = TRUE)
  do.call(write_par, c(list(file = "toy_blup.par", options = "sol se"), par_args))
  do.call(write_par, c(list(file = "toy_gibbs.par"), par_args))
  do.call(write_par, c(list(file = "toy_gwas.par", snp_file = "geno.txt", options = "map_file geno.mapout"),
                       par_args))
  q <- function(expr) invisible(utils::capture.output(suppressMessages(expr)))

  ## BLUP with standard errors (clean_ebvs: IDs, SE, reliability)
  dir.create("blup")
  q(run_renum(execs, raw_par_file = "toy_blup.par", output_files_dir = "blup", verbose = FALSE))
  q(run_blup(execs, input_files_dir = "blup", verbose = FALSE))
  ## Gibbs sampling (calc_h2, mcmc_diagnostics): 20,000 rounds, burn-in 5,000, every 10th stored
  dir.create("gibbs")
  q(run_renum(execs, raw_par_file = "toy_gibbs.par", output_files_dir = "gibbs", verbose = FALSE))
  q(run_gibbs(execs, input_files_dir = "gibbs", gibbs_iter = 20000, gibbs_burn = 5000, gibbs_keep = 10,
              verbose = FALSE))
  # postgibbs_burn is a further burn-in in rounds (PG-3): postmean uses the 1,000 samples of rounds 10,010-20,000
  q(run_postgibbs(execs, input_files_dir = "gibbs", postgibbs_burn = 5000, postgibbs_keep = 10, verbose = FALSE))
  h2 <- calc_h2(animal_effect = 2, input_files_dir = "gibbs", verbose = FALSE)$h2
  ## Single-step GWAS, iteration 1 with p-values, windows of 10 SNPs (manhattan_plot, qq_plot)
  dir.create("gwas")
  q(run_gwas(execs, raw_par_file = "toy_gwas.par", output_files_dir = "gwas", iterations = 1,
               windows_snp = 10, snp_pvalue = TRUE, verbose = FALSE))
  ## Cross-validation, 2 runs x 5 folds, h2 from the Gibbs run
  dir.create("cv_renum"); dir.create("cv")
  q(run_renum(execs, raw_par_file = "toy_gibbs.par", output_files_dir = "cv_renum", verbose = FALSE))
  q(suppressWarnings(run_cva(missing_value_code = -999, animal_effect = 2, h2 = h2, num_runs = 2,
                             num_folds = 5, path_2_execs = execs, input_files_dir = "cv_renum",
                             output_files_dir = "cv", output_table_name = "cv_results.txt",
                             seed = seed, verbose = FALSE)))

  ## ---- copy what the vignette and tests use ----
  cp <- function(files, from, to) {
    ok <- file.copy(file.path(from, files), file.path(dest, to), overwrite = TRUE)
    if (!all(ok)) stop("missing: ", paste(file.path(from, files)[!ok], collapse = ", "))
  }
  head_ped <- readLines("geno.ped", n = 10)                              # small slice for the write_geno demo
  writeLines(vapply(strsplit(head_ped, " "), function(x) paste(x[1:(6 + 2 * 40)], collapse = " "), ""),
             file.path(dest, "raw", "geno_slice.ped"))
  writeLines(readLines("geno.map", n = 40), file.path(dest, "raw", "geno_slice.map"))
  cp(c("pheno.txt", "ped.txt", "toy_blup.par", "toy_gibbs.par", "toy_gwas.par"), ".", "raw")
  utils::write.csv(data.frame(id = ped$id, gen = ped$gen, tbv = round(tbv, 5)), file.path(dest, "raw", "truth.csv"),
                   row.names = FALSE)
  renadd <- list.files("blup", pattern = "^renadd[0-9]+\\.ped$")
  cp(c("renf90.par", "renf90.dat", renadd, "solutions"), "blup", "blup")
  if (file.exists("blup/renf90.inb")) cp("renf90.inb", "blup", "blup")   # INBREEDING pedigree; F for REL
  else message("renumf90 wrote no renf90.inb; clean_ebvs() will use F = 0")
  cp(c("renf90.par", "gibbs_samples", "postmean", "postsd"), "gibbs", "gibbs")
  cp(c("snp_sol", "windows_variance"), "gwas", "gwas")
  cp("cv_results.txt", "cv", "cv")

  ## ---- README with the program versions, read from the logs ----
  ver <- function(log) {                    # "RENUMF90 version 1.161", "BLUPF90+ ver. 2.49", ...
    l <- if (file.exists(log)) readLines(log, warn = FALSE) else character(0)
    v <- grep("\\bver(sion|\\.)?\\s*[0-9]", l, value = TRUE, ignore.case = TRUE)
    if (length(v)) trimws(sub("\\s+with zlib$", "", v[1])) else "(version line not found in the log)"
  }
  logs <- c(renumf90 = "blup/run_renum.log", `blupf90+` = "blup/run_blup.log", `gibbsf90+` = "gibbs/run_gibbs.log",
            postgibbsf90 = "gibbs/run_postgibbs.log", preGSf90 = "gwas/run_pregs.log",
            postGSf90 = "gwas/run_postgs.log", predictf90 = "cv/run_predict.log")
  writeLines(c(
    "BIGf90 toy data set",
    "",
    "A small simulated population and the outputs of real BLUPF90 runs on it, used by the vignette",
    "and tests/testthat/test-toy_data.R to run the R-side steps without the BLUPF90 programs.",
    sprintf("Built by data-raw/make_toy_data.R (seed %d) on %s, R %s.", seed, format(Sys.Date()),
            getRversion()),
    "The script was drafted with Claude (AI); the data were generated and checked by the maintainer.",
    "",
    "Population: 310 animals in 4 generations (40 founders, 90 per generation); one record on each",
    "animal of generations 1-3 (10 set to the missing code -999); 9 contemporary groups;",
    "180 animals (generations 2-3) genotyped for 600 SNPs on 3 chromosomes; 8 QTL on chromosomes",
    "1 and 2 (none on 3); additive variance 0.30, residual 0.70 (h2 = 0.30).",
    "Model: y = contemporary group (effect 1) + animal (effect 2) + e. animal_effect = 2.",
    "",
    "raw/   pheno.txt (id cg y), ped.txt (id sire dam), toy_*.par (write_par), truth.csv (true",
    "       breeding values), geno_slice.ped/.map (10 animals x 40 SNPs, PLINK --recode12, for write_geno)",
    "blup/  renumf90 + blupf90+ with OPTION sol se: renf90.par, renf90.dat, renadd*.ped, renf90.inb, solutions",
    "gibbs/ gibbsf90+ (20,000 rounds, burn-in 5,000, every 10th: 1,500 samples) + postgibbsf90 with a further",
    "       burn-in of 5,000 rounds (postmean and postsd use the 1,000 samples of rounds 10,010-20,000):",
    "       gibbs_samples, postmean, postsd, renf90.par",
    "gwas/  run_gwas(iterations = 1, snp_pvalue = TRUE, windows_snp = 10): snp_sol, windows_variance",
    "cv/    run_cva(2 runs x 5 folds, h2 from the Gibbs run): cv_results.txt",
    "",
    "Program versions (the version line each program writes to its log):",
    paste0("  ", names(logs), ": ", vapply(logs, ver, ""))
  ), file.path(dest, "README.txt"))

  sizes <- file.size(list.files(dest, recursive = TRUE, full.names = TRUE))
  message(sprintf("toy data written to %s: %d files, %.0f KB; h2 from Gibbs = %.3f",
                  dest, length(sizes), sum(sizes) / 1024, h2))
  invisible(dest)
}

if (sys.nframe() == 0L) {                                               # Rscript data-raw/make_toy_data.R <execs>
  args <- commandArgs(trailingOnly = TRUE)
  make_toy_data(if (length(args)) args[1] else "~/Desktop/Software/blupf90/")
}

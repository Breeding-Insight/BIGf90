## =============================================================================
## Simulated data for the BIGf90 manual (docs/index.Rmd) and for end-to-end tests of BIGf90
## with the BLUPF90 programs
##
## Re-running this script reproduces the same files (fixed seed, base R only):
##   Rscript simulate_workflow_data.R            (writes data/ in the current folder), or
##   source("simulate_workflow_data.R"); simulate_workflow_data("data")
##
## Population: 50 sires and 300 dams as founders (generation 0, no records), then 5 generations
##   of 700 offspring from random mating of 50 sires and 300 dams drawn from the previous
##   generation: 3,850 animals, no selection.
## Genome: 5 chromosomes of 1 Morgan (100 Mb; 1 cM = 1 Mb), 500 evenly spaced SNPs each
##   (2,500 SNPs), founder frequency of allele "2" drawn from U(0.05, 0.5), gene dropping with
##   Haldane crossovers. Chromosome 5 is coded "X" in the PLINK map, so write_geno() recodes it to 23.
## Genetic architecture: 150 QTL, all among the SNPs, each acting on both traits. 3 major QTL
##   (middle of chromosomes 1, 3 and 5) explain about 8% each of the founders' additive variance
##   of trait 1; 147 minor QTL have normal effects. Trait-2 effects are 0.5 x the trait-1 effect
##   plus independent noise (genetic correlation about 0.5). Effects are scaled so the founders'
##   additive variances are 0.30 (trait 1) and 0.40 (trait 2).
## Records: y1 = 10 + CG + sex + a1 + e1 and y2 = 5 + CG + sex + a2 + e2, residual variances 0.70
##   and 0.60 with residual correlation 0.2, so h2 = 0.30 and 0.40. Generations 1-4 (2,800 animals)
##   have y1; y2 is missing (-999) for a random 20% of them. Generation 5 (700 animals) has no
##   records: the young candidates. 8 contemporary groups per generation (effects N(0, 0.3) per
##   trait); males +0.5 on trait 1 and +0.3 on trait 2.
## Genotyped: generations 3-5 (2,100 animals), PLINK --recode12 layout, 0.5% of calls missing (0 0).
##
## Files written to out_dir:
##   pedigree.txt     id sire dam (0 = unknown), all 3,850 animals, parents before offspring
##   phenotypes.txt   id cg sex y1 y2, no header, space-separated, -999 = missing
##   genotypes.ped    PLINK ped (FID IID father mother sex phenotype, then 2 alleles per SNP)
##   genotypes.map    PLINK map (chr snp cM bp)
##   truth.csv        per animal: gen, sex, parents, genotyped, records, true breeding values
##   qtl.csv          per QTL: SNP, chromosome, position, founder frequency, effects, variance shares
##   parameters.txt   the true and realised parameters
##
## This script was drafted with Claude (AI); check it before relying on it.
## =============================================================================

simulate_workflow_data <- function(out_dir = "data", seed = 20261218) {
  set.seed(seed)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  n_sire <- 50; n_dam <- 300; n_off <- 700; n_gen <- 5
  n_chr <- 5; snp_per_chr <- 500; m <- n_chr * snp_per_chr
  va <- c(0.30, 0.40); ve <- c(0.70, 0.60); r_e <- 0.2

  ## pedigree -------------------------------------------------------------------
  ped <- data.frame(id = sprintf("W%05d", seq_len(n_sire + n_dam)), sire = "0", dam = "0", gen = 0L,
                    sex = rep(c("M", "F"), c(n_sire, n_dam)), stringsAsFactors = FALSE)
  for (g in seq_len(n_gen)) {
    prev    <- which(ped$gen == g - 1L)
    males   <- prev[ped$sex[prev] == "M"]; females <- prev[ped$sex[prev] == "F"]
    sires   <- if (g == 1) males else males[sample.int(length(males), n_sire)]
    dams    <- if (g == 1) females else females[sample.int(length(females), n_dam)]
    s <- sires[sample.int(length(sires), n_off, replace = TRUE)]
    d <- dams[sample.int(length(dams), n_off, replace = TRUE)]
    ped <- rbind(ped, data.frame(id = sprintf("W%05d", nrow(ped) + seq_len(n_off)), sire = ped$id[s],
                                 dam = ped$id[d], gen = g, sex = sample(c("M", "F"), n_off, replace = TRUE),
                                 stringsAsFactors = FALSE))
  }
  n <- nrow(ped)

  ## genotypes: gene dropping ---------------------------------------------------------
  chr <- rep(seq_len(n_chr), each = snp_per_chr)
  cm  <- rep(seq(0.1, 99.9, length.out = snp_per_chr), n_chr)          # cM within chromosome
  p   <- stats::runif(m, 0.05, 0.5)                                     # founder frequency of allele "2"
  H1 <- H2 <- matrix(0L, n, m)                                          # paternal / maternal haplotypes (1 = allele "2")
  by_chr <- split(seq_len(m), chr)
  gamete <- function(i) {                                               # one recombinant gamete of animal i
    g <- integer(m)
    for (k in seq_len(n_chr)) {
      idx  <- by_chr[[k]]
      cuts <- sort(stats::runif(stats::rpois(1, 1), 0, 100))            # Haldane: Poisson(1) crossovers per Morgan
      strand <- (sample(0:1, 1) + findInterval(cm[idx], cuts)) %% 2
      g[idx] <- ifelse(strand == 0, H1[i, idx], H2[i, idx])
    }
    g
  }
  row <- stats::setNames(seq_len(n), ped$id)
  for (i in seq_len(n)) {                                               # parents come before offspring
    if (ped$sire[i] == "0") { H1[i, ] <- stats::rbinom(m, 1, p); H2[i, ] <- stats::rbinom(m, 1, p) }
    else { H1[i, ] <- gamete(row[[ped$sire[i]]]); H2[i, ] <- gamete(row[[ped$dam[i]]]) }
  }
  G <- H1 + H2                                                          # dosage of allele "2"
  founders <- ped$gen == 0

  ## QTL and true breeding values ---------------------------------------------------
  major <- vapply(c(1, 3, 5), function(k) {
    cand <- which(chr == k & cm > 30 & cm < 70 & p > 0.2); cand[sample.int(length(cand), 1)] }, 1L)
  minor <- sort(sample(setdiff(seq_len(m), major), 147))
  qtl <- c(major, minor)
  b1 <- stats::rnorm(length(qtl)); z <- stats::rnorm(length(qtl))
  Gc <- scale(G[founders, qtl], center = TRUE, scale = FALSE)
  v_minor <- stats::var(as.vector(Gc[, -(1:3)] %*% b1[-(1:3)]))
  share <- 0.08                                                         # target share of each major QTL
  for (j in 1:3) b1[j] <- sign(b1[j]) * sqrt(share * v_minor / (1 - 3 * share) / stats::var(Gc[, j]))
  b2 <- 0.5 * b1 + sqrt(0.75) * z * stats::sd(b1[-(1:3)])
  a1 <- as.vector(G[, qtl] %*% b1); a2 <- as.vector(G[, qtl] %*% b2)
  s1 <- sqrt(va[1] / stats::var(a1[founders])); s2 <- sqrt(va[2] / stats::var(a2[founders]))
  b1 <- b1 * s1; b2 <- b2 * s2
  a1 <- (a1 - mean(a1[founders])) * s1; a2 <- (a2 - mean(a2[founders])) * s2

  ## records ---------------------------------------------------------------------
  rec <- which(ped$gen >= 1 & ped$gen <= 4)
  cg_names <- as.vector(outer(1:8, 1:4, function(k, g) sprintf("G%d_CG%d", g, k)))
  cg_eff <- matrix(stats::rnorm(2 * length(cg_names), 0, sqrt(0.3)), ncol = 2, dimnames = list(cg_names, NULL))
  cg <- sprintf("G%d_CG%d", ped$gen[rec], sample(1:8, length(rec), replace = TRUE))
  R0 <- matrix(c(ve[1], r_e * sqrt(prod(ve)), r_e * sqrt(prod(ve)), ve[2]), 2)
  e  <- matrix(stats::rnorm(2 * length(rec)), ncol = 2) %*% chol(R0)
  male <- ped$sex[rec] == "M"
  y1 <- round(10 + cg_eff[cg, 1] + 0.5 * male + a1[rec] + e[, 1], 3)
  y2 <- round(5 + cg_eff[cg, 2] + 0.3 * male + a2[rec] + e[, 2], 3)
  y2[stats::runif(length(rec)) < 0.2] <- -999
  pheno <- data.frame(id = ped$id[rec], cg = cg, sex = ped$sex[rec], y1 = sprintf("%.3f", y1),
                      y2 = ifelse(y2 == -999, "-999", sprintf("%.3f", y2)))
  utils::write.table(pheno, file.path(out_dir, "phenotypes.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  utils::write.table(ped[, c("id", "sire", "dam")], file.path(out_dir, "pedigree.txt"),
                     quote = FALSE, row.names = FALSE, col.names = FALSE)

  ## PLINK files of the genotyped animals ------------------------------------------------
  gt <- which(ped$gen >= 3)
  A1 <- H1[gt, ] + 1L; A2 <- H2[gt, ] + 1L                              # allele codes 1 / 2
  miss <- matrix(stats::runif(length(gt) * m) < 0.005, length(gt))
  A1[miss] <- 0L; A2[miss] <- 0L
  alle <- matrix(0L, length(gt), 2 * m)
  alle[, seq(1, 2 * m, 2)] <- A1; alle[, seq(2, 2 * m, 2)] <- A2
  lead <- paste(ped$id[gt], ped$id[gt], ped$sire[gt], ped$dam[gt], ifelse(ped$sex[gt] == "M", 1, 2), -9)
  writeLines(paste(lead, apply(alle, 1, paste, collapse = " ")), file.path(out_dir, "genotypes.ped"))
  snp <- sprintf("snp%04d", seq_len(m))
  chr_code <- ifelse(chr == 5, "X", as.character(chr))
  bp <- as.integer(round(cm * 1e6))                                    # integer, never 1e+05
  writeLines(paste(chr_code, snp, sprintf("%.4f", cm), bp), file.path(out_dir, "genotypes.map"))

  ## truth ------------------------------------------------------------------------
  truth <- data.frame(id = ped$id, gen = ped$gen, sex = ped$sex, sire = ped$sire, dam = ped$dam,
                      genotyped = seq_len(n) %in% gt, has_y1 = seq_len(n) %in% rec,
                      has_y2 = ped$id %in% pheno$id[pheno$y2 != "-999"],
                      tbv1 = round(a1, 6), tbv2 = round(a2, 6))
  utils::write.csv(truth, file.path(out_dir, "truth.csv"), row.names = FALSE)
  Gf <- G[founders, qtl]
  sh1 <- apply(Gf, 2, stats::var) * b1^2 / stats::var(a1[founders])
  sh2 <- apply(Gf, 2, stats::var) * b2^2 / stats::var(a2[founders])
  qt <- data.frame(snp = snp[qtl], index = qtl, chr = chr_code[qtl], chr_blupf90 = ifelse(chr[qtl] == 5, 23L, chr[qtl]),
                   cm = round(cm[qtl], 4), bp = bp[qtl], major = seq_along(qtl) <= 3,
                   freq_founders = round(colMeans(Gf) / 2, 4), effect1 = round(b1, 6), effect2 = round(b2, 6),
                   share1 = round(sh1, 4), share2 = round(sh2, 4))
  utils::write.csv(qt[order(qt$index), ], file.path(out_dir, "qtl.csv"), row.names = FALSE)

  ## parameters -------------------------------------------------------------------
  real <- function(sel) c(var_a1 = stats::var(a1[sel]), var_a2 = stats::var(a2[sel]), r_g = stats::cor(a1[sel], a2[sel]))
  rf <- real(founders); r4 <- real(ped$gen == 4)
  y1r <- as.numeric(pheno$y1); y2r <- as.numeric(pheno$y2); y2r[y2r == -999] <- NA
  par_lines <- c(
    "True parameters (founder base population)",
    sprintf("  additive variance: trait 1 %.2f, trait 2 %.2f; residual variance: %.2f, %.2f", va[1], va[2], ve[1], ve[2]),
    sprintf("  h2: trait 1 %.2f, trait 2 %.2f; residual correlation %.2f", va[1] / sum(va[1], ve[1]), va[2] / sum(va[2], ve[2]), r_e),
    "Realised in the simulated animals",
    sprintf("  founders:     var(a1) %.3f, var(a2) %.3f, genetic correlation %.3f", rf[1], rf[2], rf[3]),
    sprintf("  generation 4: var(a1) %.3f, var(a2) %.3f, genetic correlation %.3f", r4[1], r4[2], r4[3]),
    sprintf("  major QTL share of the founders' trait-1 variance: %s", paste(sprintf("%.3f", sh1[1:3]), collapse = ", ")),
    sprintf("  major QTL (SNP, PLINK chr, bp): %s", paste(sprintf("%s %s %d", snp[major], chr_code[major], bp[major]), collapse = "; ")),
    "Counts",
    sprintf("  animals %d (founders %d); with y1 %d, with y2 %d; genotyped %d; SNPs %d; QTL %d",
            n, sum(founders), length(rec), sum(!is.na(y2r)), length(gt), m, length(qtl)),
    sprintf("  missing genotype calls: %.2f%%", 100 * mean(miss)),
    sprintf("  mean y1 %.3f (sd %.3f), mean y2 %.3f (sd %.3f)", mean(y1r), stats::sd(y1r), mean(y2r, na.rm = TRUE), stats::sd(y2r, na.rm = TRUE)),
    sprintf("  seed %d", seed))
  writeLines(par_lines, file.path(out_dir, "parameters.txt"))
  invisible(par_lines)
}

if (sys.nframe() == 0L) cat(simulate_workflow_data("data"), sep = "\n")

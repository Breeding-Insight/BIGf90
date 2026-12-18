# Tests for write_par(): assembling RENUMF90 parameter (.par) files.
# write_par() returns the written lines invisibly, so we test the return value
# (and, in one case, the round-tripped file) instead of eyeballing text.

test_that("single-trait genomic model produces the expected .par lines", {
  tmp <- tempfile(fileext = ".par")
  res <- write_par(
    file     = tmp,
    datafile = "sealice_match.txt",
    traits   = 4,
    residual_variance = 0.157,
    effects  = list(mean   = list(col = 2, type = "cross", class = "numer"),
                    tank   = list(col = 3, type = "cross", class = "numer"),
                    animal = list(col = 1, type = "cross", class = "alpha")),
    random        = 1,
    pedigree_file = "sealice.ped",
    snp_file      = "sealice_match.geno",
    missing_value = -999,
    options = c("callrate 0.9", "saveGInverse")
  )

  expected <- c(
    "DATAFILE", "sealice_match.txt",
    "TRAITS", "4",
    "FIELDS_PASSED TO OUTPUT", "",
    "WEIGHT(S)", "",
    "RESIDUAL_VARIANCE", "0.157",
    "EFFECT #mean", "2 cross numer",
    "EFFECT #tank", "3 cross numer",
    "EFFECT #animal", "1 cross alpha",
    "RANDOM", "animal",
    "FILE", "sealice.ped",
    "FILE_POS", "1 2 3 0 0",
    "SNP_FILE", "sealice_match.geno",
    "OPTION missing -999",
    "OPTION callrate 0.9",
    "OPTION saveGInverse"
  )
  expect_identical(res, expected)             # returned lines
  expect_identical(readLines(tmp), expected)  # round-trips to disk
})

test_that("random matches by column, independent of the effect label", {
  res <- write_par(
    file = tempfile(fileext = ".par"), datafile = "d.txt", traits = 1,
    residual_variance = 1,
    effects = list(mu = list(col = 2, class = "numer"),
                   id = list(col = 1, class = "alpha")),   # label 'id', not 'animal'
    random = 1, pedigree_file = "ped.txt"
  )
  i <- match("EFFECT #id", res)               # the col-1 effect, whatever its label
  expect_identical(res[i + 1], "1 cross alpha")
  expect_identical(res[i + 2], "RANDOM")
  expect_identical(res[i + 3], "animal")
  expect_identical(res[match("FILE", res) + 1], "ped.txt")
})

test_that("a random effect not listed last is moved to the end (with a message)", {
  expect_message(
    res <- write_par(
      file = tempfile(fileext = ".par"), datafile = "d.txt", traits = 1,
      residual_variance = 1,
      effects = list(plant = list(col = 2, class = "numer"),   # random, listed FIRST
                     sky   = list(col = 3, class = "numer"),
                     fish  = list(col = 1, class = "alpha")),
      random = 2, pedigree_file = "ped.txt"
    ),
    "moving random effect"
  )
  expect_identical(res[grepl("^EFFECT", res)],
                   c("EFFECT #sky", "EFFECT #fish", "EFFECT #plant"))  # plant now last
  i <- match("EFFECT #plant", res)
  expect_identical(res[i + 1], "2 cross numer")
  expect_identical(res[i + 2], "RANDOM")      # RANDOM directly follows its effect
})

test_that("'pos' is an alias for 'col'", {
  a <- write_par(file = tempfile(fileext = ".par"), datafile = "d.txt", traits = 1,
                 residual_variance = 1,
                 effects = list(mu = list(pos = 2, class = "numer"),
                                id = list(pos = 1, class = "alpha")),
                 random = 1, pedigree_file = "ped.txt")
  b <- write_par(file = tempfile(fileext = ".par"), datafile = "d.txt", traits = 1,
                 residual_variance = 1,
                 effects = list(mu = list(col = 2, class = "numer"),
                                id = list(col = 1, class = "alpha")),
                 random = 1, pedigree_file = "ped.txt")
  expect_identical(a, b)
})

test_that("'comment' overrides the label on the EFFECT line", {
  res <- write_par(file = tempfile(fileext = ".par"), datafile = "d.txt", traits = 1,
                   residual_variance = 1,
                   effects = list(a = list(col = 1, class = "numer", comment = "my label")))
  expect_true("EFFECT #my label" %in% res)
})

test_that("multi-trait: matrix variances, per-trait columns, OPTIONAL and (CO)VARIANCES", {
  expect_warning(res <- write_par(
    file = tempfile(fileext = ".par"), datafile = "act.csv", traits = c(6, 7),
    residual_variance = matrix(c(1, 0.1, 0.1, 1), 2, 2),
    effects = list(cg     = list(col = 5, class = "alpha"),
                   animal = list(col = 1, class = "alpha")),
    random = 1, optional = "pe", pedigree_file = "p.ped",
    snp_file = "g.geno", covariances = matrix(c(1, 0.1, 0.1, 1), 2, 2),
    options = "cat 0 0"
  ), "covariances_pe")                                          # PE without a starting value (WP-3)
  expect_identical(res[match("TRAITS", res) + 1], "6 7")
  rv <- match("RESIDUAL_VARIANCE", res)
  expect_identical(res[c(rv + 1, rv + 2)], c("1 0.1", "0.1 1"))   # one matrix row per line
  expect_true("5 5 cross alpha" %in% res)                     # column repeated per trait
  expect_true("1 1 cross alpha" %in% res)
  expect_identical(res[match("RANDOM", res) + 1], "animal")
  expect_identical(res[match("OPTIONAL", res) + 1], "pe")
  cv <- match("(CO)VARIANCES", res)
  expect_identical(res[c(cv + 1, cv + 2)], c("1 0.1", "0.1 1"))
  expect_true("OPTION cat 0 0" %in% res)
})

test_that("fixed-effects-only model writes no RANDOM/FILE block", {
  res <- write_par(file = tempfile(fileext = ".par"), datafile = "d.txt", traits = 1,
                   residual_variance = 1,
                   effects = list(mu = list(col = 2, class = "numer")))
  expect_false(any(c("RANDOM", "FILE", "FILE_POS") %in% res))
})

test_that("informative errors on bad input", {
  expect_error(                                              # missing column
    write_par(file = tempfile(), datafile = "d", traits = 1, residual_variance = 1,
              effects = list(a = list(class = "numer"))),
    "data-file column"
  )
  expect_error(                                              # random matches nothing
    write_par(file = tempfile(), datafile = "d", traits = 1, residual_variance = 1,
              effects = list(a = list(col = 1, class = "numer")),
              random = 9, pedigree_file = "p"),
    "No effect matches"
  )
  expect_error(                                              # pedigree required with random
    write_par(file = tempfile(), datafile = "d", traits = 1, residual_variance = 1,
              effects = list(a = list(col = 1, class = "alpha")),
              random = 1),
    "pedigree_file"
  )
  expect_error(                                              # bad class
    write_par(file = tempfile(), datafile = "d", traits = 1, residual_variance = 1,
              effects = list(a = list(col = 1, class = "bogus"))),
    "'class'"
  )
})

test_that("refuses to overwrite an existing file unless overwrite = TRUE", {
  tmp <- tempfile(fileext = ".par")
  writeLines("x", tmp)                                       # file now exists
  expect_error(
    write_par(file = tmp, datafile = "d", traits = 1, residual_variance = 1,
              effects = list(a = list(col = 1, class = "numer"))),
    "already exists"
  )
  res <- write_par(file = tmp, datafile = "d", traits = 1, residual_variance = 1,
                   effects = list(a = list(col = 1, class = "numer")), overwrite = TRUE)
  expect_true("DATAFILE" %in% res)
})

test_that("ped_depth, inbreeding and PE / MPE (co)variances are written in the pedigree block (WP-1, WP-3)", {
  args <- list(file = tempfile(fileext = ".par"), datafile = "d.txt", traits = 3, residual_variance = 0.5,
               effects = list(cg = list(col = 2, class = "alpha"), animal = list(col = 1, class = "alpha")),
               random = 1, pedigree_file = "p.ped", covariances = 0.3)
  base <- do.call(write_par, args)
  expect_false(any(c("PED_DEPTH", "INBREEDING", "(CO)VARIANCES_PE") %in% base))   # default: renumf90's own
  res <- do.call(write_par, c(args, list(overwrite = TRUE, snp_file = "g.geno", ped_depth = 0, inbreeding = TRUE,
                                         optional = "pe mpe", covariances_pe = 0.15, covariances_mpe = 0.05)))
  blk <- res[match("FILE", res):length(res)]
  expect_identical(blk, c("FILE", "p.ped", "FILE_POS", "1 2 3 0 0", "SNP_FILE", "g.geno", "PED_DEPTH", "0",
                          "INBREEDING", "pedigree", "(CO)VARIANCES", "0.3", "(CO)VARIANCES_PE", "0.15",
                          "(CO)VARIANCES_MPE", "0.05"))
})

test_that("write_par checks the new arguments", {
  args <- list(file = tempfile(fileext = ".par"), datafile = "d.txt", traits = c(3, 4), residual_variance = matrix(c(1, 0.1, 0.1, 1), 2),
               effects = list(animal = list(col = 1, class = "alpha")), random = 1, pedigree_file = "p.ped")
  expect_error(do.call(write_par, c(args, list(ped_depth = -1))), "ped_depth")
  expect_error(do.call(write_par, c(args, list(ped_depth = 1.5))), "ped_depth")
  expect_error(do.call(write_par, c(args, list(covariances_pe = diag(2)))), "add \"pe\"")
  expect_error(do.call(write_par, c(args, list(optional = "pe", covariances_pe = 0.2))), "n_traits x n_traits")
  expect_warning(ok <- do.call(write_par, c(args, list(optional = "pe", covariances_pe = diag(2) * 0.2))),
                 "'covariances_pe' has a starting covariance of 0")
  i <- match("(CO)VARIANCES_PE", ok); expect_identical(ok[c(i + 1, i + 2)], c("0.2 0", "0 0.2"))
  expect_identical(do.call(write_par, c(args, list(overwrite = TRUE, inbreeding = "f.txt")))[
    match("INBREEDING", do.call(write_par, c(args, list(overwrite = TRUE, inbreeding = "f.txt")))) + 1], "f.txt")
})

test_that("starting (co)variances must be square, symmetric and positive definite; SNP_FILE needs the animal effect (WP-5, WP-6)", {
  d <- tempfile(); dir.create(d)
  base <- list(file = file.path(d, "m.par"), datafile = "p.txt", traits = c(3, 4),
               effects = list(cg = list(col = 2, type = "cross", class = "alpha"),
                              animal = list(col = 1, type = "cross", class = "alpha")),
               random = 1, pedigree_file = "ped.txt", overwrite = TRUE,
               residual_variance = matrix(c(1, 0.2, 0.2, 1), 2), covariances = matrix(c(0.3, 0.1, 0.1, 0.3), 2))
  go <- function(...) { a <- base; b <- list(...); a[names(b)] <- b; do.call(write_par, a) }
  expect_silent(go())
  expect_error(go(residual_variance = matrix(c(1, 0.2, 0.5, 1), 2)), "symmetric")
  expect_error(go(covariances = matrix(c(0.3, 0.4, 0.4, 0.3), 2)), "positive definite")
  expect_error(go(residual_variance = 1), "1 x 1")
  expect_error(go(residual_variance = c(1, 1)), "square matrix")
  # direct + maternal: 4 x 4 for 2 traits is fine (a multiple of n_traits)
  expect_warning(go(covariances = diag(c(0.3, 0.3, 0.1, 0.1))), "might not estimate")   # zero covariances: WP-7
  expect_error(go(covariances = diag(3)), "multiple of 2")
  expect_error(go(traits = 3, residual_variance = 1, covariances = 0.3, random = NULL, pedigree_file = NULL,
                  snp_file = "geno.txt"), "'snp_file' needs the animal effect")
})

test_that("a starting covariance of 0 gives a warning, never an error (WP-7)", {
  d <- tempfile(); dir.create(d)
  base <- list(file = file.path(d, "m.par"), datafile = "p.txt", traits = c(3, 4),
               effects = list(animal = list(col = 1, type = "cross", class = "alpha")),
               random = 1, pedigree_file = "ped.txt", overwrite = TRUE,
               residual_variance = matrix(c(0.5, 0.1, 0.1, 0.5), 2), covariances = matrix(c(0.5, 0.1, 0.1, 0.5), 2))
  go <- function(...) { a <- base; b <- list(...); a[names(b)] <- b; do.call(write_par, a) }
  expect_silent(go())
  expect_warning(res <- go(residual_variance = diag(c(0.5, 0.5))),
                 "'residual_variance' has a starting covariance of 0 \\(row 1, column 2\\).*might not estimate")
  expect_true(file.exists(base$file))                                     # the file is still written
  expect_warning(go(covariances = diag(c(0.5, 0.5))), "'covariances'")
  expect_silent(go(traits = 3, residual_variance = 0.7, covariances = 0.3))   # one trait: nothing to warn about
})

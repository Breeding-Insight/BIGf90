# Helpers that let run_cva() run end to end without the BLUPF90 programs.
#
# fake_bf90_execs() writes two small Rscript programs named like the real ones:
#   blupf90+   writes 'solutions' with an EBV per animal and trait taken from a truth file.
#              An animal whose trait-t record is observed in the data it reads gets a "trained"
#              EBV (0.9 u + 0.3 n); a masked or missing one gets a "predicted" EBV (0.5 u + 0.5 n).
#   predictf90 writes 'yhat_residual' (id, y*, yhat, residual), one line per data record in data
#              order, adjusting the missing code like a real phenotype, as predictf90 does.
# fake_cv_inputs() writes renf90.par / renf90.dat / renf90.fields / renf90.tables / renadd02.ped
# for a model 'traits + contemporary group (effect 1) + animal (effect 2)' and the truth file.

fake_bf90_execs <- function(dir) {
  common <- c(
    "#!/usr/bin/env Rscript",
    "a   <- commandArgs(TRUE); par <- readLines(a[1])",
    "val <- function(key) trimws(par[grep(key, par)[1] + 1])",
    "dat <- read.table(val('^DATAFILE'))",
    "ntr <- as.integer(val('NUMBER_OF_TRAITS'))",
    "miss <- as.numeric(Sys.getenv('FAKE_BF90_MISSING', '-999'))",
    "eh  <- grep('^EFFECTS:', par)[1]",                                # animal = effect 2: its column
    "idc <- as.integer(strsplit(trimws(par[eh + 2]), ' +')[[1]][1])")
  blup <- c(common,
    "tr  <- read.table(Sys.getenv('FAKE_BF90_TRUTH'), header = TRUE)",
    "sol <- ' trait/effect level  solution'",
    "for (t in seq_len(ntr)) {",
    "  own <- tr$id %in% unique(dat[[idc]][dat[[t]] != miss])",
    "  u <- tr[[paste0('u', t)]]; n <- tr[[paste0('n', t)]]",
    "  ebv <- ifelse(own, 0.9 * u + 0.3 * n, 0.5 * u + 0.5 * n)",
    "  sol <- c(sol, sprintf('%d 2 %d %.6f', t, tr$id, ebv))",
    "}",
    "writeLines(sol, 'solutions'); cat('fake blupf90+ done\\n')")
  pred <- c(common,
    "sol <- read.table('solutions', skip = 1)",
    "ys <- yh <- matrix(0, nrow(dat), ntr)",
    "for (t in seq_len(ntr)) {",
    "  y <- dat[[t]]; ys[, t] <- y - mean(y[y != miss])",
    "  s <- sol[sol$V1 == t & sol$V2 == 2, ]",
    "  yh[, t] <- s$V4[match(dat[[idc]], s$V3)]",
    "}",
    "res <- sapply(seq_len(ntr), function(t) dat[[t]]) - yh",
    "write.table(round(cbind(dat[[idc]], ys, yh, res), 6), 'yhat_residual', row.names = FALSE, col.names = FALSE)",
    "cat('fake predictf90 done\\n')")
  writeLines(blup, file.path(dir, "blupf90+"))
  writeLines(pred, file.path(dir, "predictf90"))
  Sys.chmod(file.path(dir, c("blupf90+", "predictf90")), "755")
  invisible(dir)
}

fake_cv_inputs <- function(dir, n_animals = 300, n_traits = 1, max_rec = 1, miss_trait2 = 0,
                           missing = -999, seed = 1, pe = FALSE, ped = TRUE, weight = FALSE) {
  # pe  = TRUE adds a permanent-environment effect (effect 3, a diagonal RANDOM_GROUP with an empty FILE)
  # ped = FALSE writes the animal RANDOM_GROUP without any FILE keyword and no pedigree file
  # weight = TRUE adds a weight column (all 1) after the traits, as renumf90 does for WEIGHT(S)
  set.seed(seed)
  u <- matrix(stats::rnorm(n_animals * n_traits), n_animals)
  n <- matrix(stats::rnorm(n_animals * n_traits), n_animals)
  truth <- data.frame(seq_len(n_animals), u, n)
  names(truth) <- c("id", paste0("u", seq_len(n_traits)), paste0("n", seq_len(n_traits)))
  nrec <- if (max_rec > 1) sample(seq_len(max_rec), n_animals, replace = TRUE) else rep(1L, n_animals)
  id <- rep(truth$id, nrec)
  cg <- sample(1:5, length(id), replace = TRUE)
  Y  <- sapply(seq_len(n_traits), function(t)
    round(10 + cg + truth[[paste0("u", t)]][id] + stats::rnorm(length(id)), 4))
  Y  <- matrix(Y, ncol = n_traits)
  if (n_traits >= 2 && miss_trait2 > 0) {
    gone <- sample(truth$id, round(miss_trait2 * n_animals))
    Y[id %in% gone, 2] <- missing
  }
  dat <- if (pe) cbind(Y, cg, id, id) else cbind(Y, cg, id)            # PE level = animal, one column after it
  if (weight) dat <- cbind(Y, 1, dat[, -seq_len(n_traits), drop = FALSE])
  writeLines(paste0(" ", apply(dat, 1, function(r) paste(as.character(r), collapse = " "))),
             file.path(dir, "renf90.dat"))
  vc  <- paste(rep(" 1.0", n_traits), collapse = "")
  pos <- function(k) paste(rep(n_traits + weight + k, n_traits), collapse = " ")
  animal_group <- c(" RANDOM_GROUP", "     2", " RANDOM_TYPE", if (ped) " add_animal" else " diagonal",
                    if (ped) c(" FILE", "renadd02.ped"), "(CO)VARIANCES", vc)
  pe_group <- if (pe) c(" RANDOM_GROUP", "     3", " RANDOM_TYPE", " diagonal", " FILE", " ", "(CO)VARIANCES", vc)
  par <- c("DATAFILE", " renf90.dat", "NUMBER_OF_TRAITS", paste0("           ", n_traits),
           "NUMBER_OF_EFFECTS", paste0("           ", if (pe) 3 else 2),
           "OBSERVATION(S)", paste(seq_len(n_traits), collapse = " "),
           "WEIGHT(S)", if (weight) paste0("           ", n_traits + 1) else "", "EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]",
           paste(pos(1), "5 cross"), paste(pos(2), n_animals, "cross"), if (pe) paste(pos(3), n_animals, "cross"),
           "RANDOM_RESIDUAL VALUES", vc, animal_group, pe_group, paste("OPTION missing", missing))
  writeLines(par, file.path(dir, "renf90.par"))
  writeLines("", file.path(dir, "renf90.fields")); writeLines("", file.path(dir, "renf90.tables"))
  if (ped) writeLines(sprintf("%d 0 0 3 0 0 0 0 0 %d", truth$id, truth$id), file.path(dir, "renadd02.ped"))
  utils::write.table(truth, file.path(dir, "truth.txt"), row.names = FALSE, quote = FALSE)
  invisible(list(truth = truth, data = as.data.frame(dat)))
}

# Write a gibbsf90+-style 'gibbs_samples' file: header, one descriptor line per parameter
# ("pos eff1 eff2 trt1 trt2"), then for each stored sample a "round n_params" line and a values line.
write_gibbs_samples <- function(path, desc, vals, rounds) {
  np  <- length(desc)
  out <- c(paste(1, np), desc)
  for (i in seq_len(nrow(vals)))
    out <- c(out, paste(rounds[i], np), paste(format(vals[i, ], digits = 8), collapse = " "))
  writeLines(out, path)
}

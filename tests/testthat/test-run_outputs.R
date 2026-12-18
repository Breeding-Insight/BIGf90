# Which files a wrapper reports and moves, and where they go (review findings PS-5, PS-6, PS-7,
# raised in a GitHub issue on run_postgs()). The BLUPF90 programs are small /bin/sh scripts. Every
# second run below starts right after the first, well inside the 2-second tolerance the time check
# used to have.

prog <- function(dir, name, body) {
  p <- file.path(dir, name); writeLines(c("#!/bin/sh", body), p); Sys.chmod(p, "755"); p
}

postgs_setup <- function() {
  skip_on_os("windows")
  root <- tempfile("postgs_"); ex <- file.path(root, "execs"); run <- file.path(root, "run")
  dir.create(ex, recursive = TRUE); dir.create(run)
  writeLines("OPTION SNP_file geno", file.path(run, "renf90.par"))
  writeLines(c("OPTION SNP_file geno", "OPTION windows_variance 10"), file.path(run, "renf90_win.par"))
  writeLines("1 1 0.5", file.path(run, "solutions"))
  prog(ex, "postGSf90", c(
    "read par",
    "echo \"postgs $par\"; echo '1 1 1 0.1' > snp_sol; echo x > chrsnp",
    "if grep -q windows_variance \"$par\"; then",
    "  echo '1 1 1 10 0.5' > windows_variance; echo '1 10' > windows_segments; echo v > chrsnpvar",
    "  echo g > Vft1e2.gnuplot; echo r > Vft1e2.R",
    "fi"))
  list(root = root, execs = ex, run = run)
}
win_files <- c("windows_variance", "windows_segments", "chrsnpvar", "Vft1e2.gnuplot", "Vft1e2.R")

test_that(".written_since counts new and rewritten files, not untouched ones", {
  d <- tempfile(); dir.create(d)
  writeLines("a", file.path(d, "old")); writeLines("b", file.path(d, "same"))
  Sys.setFileTime(file.path(d, c("old", "same")), Sys.time() - 1)    # from a run 1 s ago
  before <- .dir_state(d); start <- Sys.time()
  writeLines("c", file.path(d, "same"))                               # same size, rewritten
  writeLines("new", file.path(d, "new")); dir.create(file.path(d, "sub"))
  expect_setequal(.written_since(before, start, d), c("same", "new"))
})

test_that("run_postgs returns and moves every file postGSf90 wrote, windows_segments included (PS-5)", {
  f <- postgs_setup()
  p <- run_postgs(f$execs, input_files_dir = f$run, par_file = "renf90_win.par", verbose = FALSE)
  expect_true(all(c("snp_sol", "chrsnp", win_files, "run_postgs.log") %in% names(p)))
  out <- file.path(f$root, "out"); dir.create(out)
  p <- run_postgs(f$execs, input_files_dir = f$run, output_files_dir = out, par_file = "renf90_win.par",
                  verbose = FALSE)
  expect_identical(unname(p["windows_segments"]), file.path(normalizePath(out), "windows_segments"))
  expect_true(all(file.exists(file.path(out, win_files))))
  expect_false(any(file.exists(file.path(f$run, win_files))))        # nothing left behind
})

test_that("a run right after another does not report the earlier run's files, and deletes nothing (PS-6)", {
  f <- postgs_setup()
  run_postgs(f$execs, input_files_dir = f$run, par_file = "renf90_win.par", verbose = FALSE)
  utils::capture.output(
    expect_message(p <- run_postgs(f$execs, input_files_dir = f$run, par_file = "renf90.par", verbose = TRUE),
                   "windows_variance.* are from an earlier postGSf90 run"))
  expect_setequal(names(p), c("snp_sol", "chrsnp", "run_postgs.log"))
  expect_true(all(file.exists(file.path(f$run, win_files))))         # still there
})

test_that("a user's own .gnuplot file is neither returned nor moved (PS-3, PS-6)", {
  f <- postgs_setup()
  writeLines("plot x", file.path(f$run, "myplot.gnuplot"))
  out <- file.path(f$root, "out"); dir.create(out)
  p <- run_postgs(f$execs, input_files_dir = f$run, output_files_dir = out, verbose = FALSE)
  expect_false("myplot.gnuplot" %in% names(p))
  expect_true(file.exists(file.path(f$run, "myplot.gnuplot")))
})

test_that("a results folder that already holds a run gets a time-stamped sibling (PS-7)", {
  f <- postgs_setup()
  out <- file.path(f$root, "postgs_win10"); dir.create(out)
  p1 <- run_postgs(f$execs, input_files_dir = f$run, output_files_dir = out, par_file = "renf90_win.par",
                   verbose = FALSE)
  first <- tools::md5sum(list.files(out, full.names = TRUE))
  expect_message(p2 <- run_postgs(f$execs, input_files_dir = f$run, output_files_dir = out, verbose = FALSE),
                 "already holds results of an earlier run .* go to .*postgs_win10_[0-9]{8}-[0-9]{6}")
  d2 <- unique(dirname(p2))
  expect_match(basename(d2), "^postgs_win10_[0-9]{8}-[0-9]{6}(-[0-9]+)?$")
  expect_false(any(win_files %in% names(p2)))
  expect_identical(tools::md5sum(list.files(out, full.names = TRUE)), first)   # first run untouched
  p3 <- suppressMessages(run_postgs(f$execs, input_files_dir = f$run, output_files_dir = out, verbose = FALSE))
  expect_false(identical(unique(dirname(p3)), d2))                    # same second: suffixed, not shared
})

test_that("a missing results folder is created after the run, and not when the run fails (PS-7)", {
  f <- postgs_setup()
  old <- setwd(f$root); on.exit(setwd(old), add = TRUE)
  run_postgs(f$execs, input_files_dir = "run", output_files_dir = file.path("res", "a"), verbose = FALSE)
  expect_true(file.exists(file.path(f$root, "res", "a", "snp_sol")))  # relative to the caller's folder
  prog(f$execs, "postGSf90", c("read par", "exit 3"))
  expect_error(run_postgs(f$execs, input_files_dir = "run", output_files_dir = "never", verbose = FALSE),
               "exit status 3")
  expect_false(dir.exists(file.path(f$root, "never")))
})

test_that("the other wrappers report only what this run wrote (PS-6)", {
  skip_on_os("windows")
  ex <- tempfile(); dir.create(ex); d <- tempfile(); dir.create(d)
  writeLines("DATAFILE", file.path(d, "renf90.par"))
  writeLines("1 1 0", file.path(d, "geno.txt")); writeLines("x", file.path(d, "snp_pred"))
  write_gibbs_samples(file.path(d, "gibbs_samples"), c("1 2 2 1 1", "2 0 0 1 1"), matrix(0.5, 3, 2),
                      c(10, 20, 30))
  # each program writes its main output always and one optional output only when BF90_EXTRA is set
  extra <- function(f) sprintf("[ -n \"$BF90_EXTRA\" ] && echo x > %s; true", f)
  prog(ex, "blupf90+", c("echo x > solutions", extra("airemlf90.log")))
  prog(ex, "preGSf90", c("read par", "echo x > freqdata.count", extra("Gen_conflicts")))
  prog(ex, "postgibbsf90", c("read a; read b; read c; read e",
                             "echo ' Read  3  samples from round  10  to  30'",
                             "echo ' # samples after burn-in used =  3'",
                             "echo x > postmean", extra("postsd")))
  prog(ex, "predf90", c("echo x > SNP_predictions", extra("SNP_predictions_acc")))
  calls <- list(
    blup      = function() run_blup(ex, input_files_dir = d, verbose = FALSE),
    pregs     = function() run_pregs(ex, input_files_dir = d, verbose = FALSE),
    postgibbs = function() run_postgibbs(ex, input_files_dir = d, postgibbs_burn = 0, postgibbs_keep = 10,
                                         verbose = FALSE),
    predf     = function() run_predf(ex, snp_file = "geno.txt", input_files_dir = d, verbose = FALSE))
  extras <- c(blup = "airemlf90.log", pregs = "Gen_conflicts", postgibbs = "postsd", predf = "SNP_predictions_acc")
  for (w in names(calls)) {
    Sys.setenv(BF90_EXTRA = "1"); first <- calls[[w]]()
    Sys.unsetenv("BF90_EXTRA");    second <- calls[[w]]()
    expect_true(extras[[w]] %in% names(first), info = w)
    expect_false(extras[[w]] %in% names(second), info = w)
    expect_true(file.exists(file.path(d, extras[[w]])), info = w)     # left in place, not deleted
  }
})

test_that("run_gibbs reports only this run's files and uses a new folder for a second run (PS-6, PS-7)", {
  skip_on_os("windows")
  ex <- tempfile(); dir.create(ex); d <- tempfile(); dir.create(d)
  writeLines("DATAFILE", file.path(d, "renf90.par"))
  prog(ex, "gibbsf90+", c("read par; read n; read burn; read keep", "echo x > gibbs_samples",
                          "[ -n \"$BF90_EXTRA\" ] && echo x > final_solutions; true"))
  Sys.setenv(BF90_EXTRA = "1"); first <- run_gibbs(ex, input_files_dir = d, verbose = FALSE)
  Sys.unsetenv("BF90_EXTRA");    second <- run_gibbs(ex, input_files_dir = d, verbose = FALSE)
  expect_true("final_solutions" %in% names(first))
  expect_false("final_solutions" %in% names(second))
  out <- file.path(tempfile(), "chain")
  suppressWarnings(run_gibbs(ex, input_files_dir = d, output_files_dir = out, verbose = FALSE))
  expect_message(suppressWarnings(r <- run_gibbs(ex, input_files_dir = d, output_files_dir = out, verbose = FALSE)),
                 "already holds results")
  expect_match(basename(unique(dirname(r))), "^chain_[0-9]{8}-[0-9]{6}")
})

test_that("run_renum moves only the pedigree files it wrote in this run (PS-6)", {
  skip_on_os("windows")
  ex <- tempfile(); dir.create(ex); d <- tempfile(); dir.create(d)
  writeLines("a1 1 10", file.path(d, "pheno.txt"))
  writeLines(c("DATAFILE", "pheno.txt", "TRAITS", "3"), file.path(d, "model.par"))
  prog(ex, "renumf90", c("for f in renf90.par renf90.dat renf90.tables renf90.fields; do echo x > $f; done",
                         "[ -n \"$BF90_EXTRA\" ] && echo x > renadd02.ped; true"))
  Sys.setenv(BF90_EXTRA = "1")
  first <- suppressWarnings(run_renum(ex, raw_par_file = file.path(d, "model.par"), output_files_dir = d,
                                      verbose = FALSE))
  Sys.unsetenv("BF90_EXTRA")
  second <- suppressWarnings(run_renum(ex, raw_par_file = file.path(d, "model.par"), output_files_dir = d,
                                       verbose = FALSE))
  expect_true("renadd02.ped" %in% names(first))
  expect_false("renadd02.ped" %in% names(second))
})

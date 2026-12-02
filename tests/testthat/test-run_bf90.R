# Regression tests for the shared BLUPF90 runner (review finding U-1 and the stale-output findings
# RB-1, RG-5, PG-1, PR-1, PS-1, PF-1, PF-2). The "programs" are small /bin/sh scripts.

skip_no_sh <- function() skip_on_os("windows")

make_prog <- function(dir, name, body) {
  p <- file.path(dir, name)
  writeLines(c("#!/bin/sh", body), p)
  Sys.chmod(p, "755")
  p
}

in_dir <- function(dir, code) { old <- setwd(dir); on.exit(setwd(old), add = TRUE); force(code) }

test_that("a program that exits with an error stops, showing the end of its log", {
  skip_no_sh()
  d <- tempfile(); dir.create(d)
  p <- make_prog(d, "prog", c("echo 'reading parameter file'", "echo 'ERROR: effect 3 not found'", "exit 1"))
  in_dir(d, expect_error(.run_bf90(p, logfile = "run.log", expect = "solutions"),
                         "failed \\(exit status 1\\)[\\s\\S]*effect 3 not found", perl = TRUE))
})

test_that("a program that exits normally but writes nothing stops", {
  skip_no_sh()
  d <- tempfile(); dir.create(d)
  p <- make_prog(d, "prog", c("echo 'stop: not enough memory'", "exit 0"))     # Fortran STOP returns 0
  in_dir(d, expect_error(.run_bf90(p, logfile = "run.log", expect = "solutions"),
                         "did not write solutions in this run"))
})

test_that("an output left by an earlier run is not accepted as new", {
  skip_no_sh()
  d <- tempfile(); dir.create(d)
  in_dir(d, {
    writeLines("1 2 3 0.5", "solutions")
    Sys.setFileTime("solutions", Sys.time() - 3600)                            # stale, from an hour ago
    p <- make_prog(d, "prog", "exit 0")
    expect_error(.run_bf90(p, logfile = "run.log", expect = "solutions"), "did not write solutions")
  })
})

test_that("answers go through stdin, arguments are quoted and folders may contain spaces", {
  skip_no_sh()
  d <- file.path(tempfile(), "my folder"); dir.create(d, recursive = TRUE)
  p <- make_prog(d, "prog", c("read answer", "echo \"$answer|$1\" > solutions", "echo done"))
  in_dir(d, {
    .run_bf90(p, args = shQuote("my par.par"), stdin_lines = "first answer", logfile = "run.log",
              expect = "solutions")
    expect_identical(readLines("solutions"), "first answer|my par.par")
    expect_identical(readLines("run.log"), "done")
    .run_bf90(p, args = "x", stdin_lines = "again", logfile = "run.log", expect = "solutions")
    expect_identical(readLines("run.log"), "done")                             # log overwritten, not appended
  })
})

test_that("run_blup() no longer reuses an old solutions file when blupf90+ fails (RB-1)", {
  skip_no_sh()
  execs <- tempfile(); dir.create(execs)
  make_prog(execs, if (.Platform$OS.type == "windows") "blupf90+.exe" else "blupf90+",
            c("echo 'solving'", "echo 'not converged; stopping'", "exit 0"))
  run <- tempfile(); dir.create(run)
  in_dir(run, {
    writeLines("par", "renf90.par")
    writeLines(c(" trait/effect level  solution", "1 2 1 0.123"), "solutions")
    Sys.setFileTime("solutions", Sys.time() - 3600)
    expect_error(utils::capture.output(run_blup(execs)), "did not write solutions in this run")
  })
})

test_that("run_pregs() reports only files written in this run (PR-1, PR-2)", {
  skip_no_sh()
  execs <- tempfile(); dir.create(execs)
  make_prog(execs, "preGSf90", c("read par", "echo G > Gi", "echo clean > geno.txt_clean", "echo done"))
  run <- tempfile(); dir.create(run)
  in_dir(run, {
    writeLines("par", "renf90.par")
    writeLines("old", "GimA22i"); Sys.setFileTime("GimA22i", Sys.time() - 3600)           # earlier run
    writeLines("mine", "pheno_clean.txt"); Sys.setFileTime("pheno_clean.txt", Sys.time() - 3600)
  })
  out <- run_pregs(execs, input_files_dir = run, verbose = FALSE)
  expect_setequal(names(out), c("Gi", "geno.txt_clean", "run_pregs.log"))
})

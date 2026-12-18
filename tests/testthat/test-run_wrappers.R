# Input-validation tests for run_pregs() / run_postgs().
# These exercise the argument checks only (no BLUPf90 binaries are run), so they
# are safe on CI / CRAN.

test_that("a missing output folder is not an error, and is not created when the run cannot start (PS-7)", {
  nodir <- file.path(tempdir(), "does_not_exist_xyz123")
  expect_error(run_pregs(path_2_execs = tempdir(), output_files_dir = nodir),  "Executable not found")
  expect_error(run_postgs(path_2_execs = tempdir(), output_files_dir = nodir), "Executable not found")
  expect_false(dir.exists(nodir))
})

test_that("run_pregs / run_postgs stop when the executable is missing", {
  d <- tempfile(); dir.create(d)
  expect_error(run_pregs(path_2_execs = d, input_files_dir = d, output_files_dir = d),  "Executable not found")
  expect_error(run_postgs(path_2_execs = d, input_files_dir = d, output_files_dir = d), "Executable not found")
})

test_that("run_pregs / run_postgs stop when the parameter file is missing", {
  execs <- tempfile(); dir.create(execs)
  exe <- if (.Platform$OS.type == "windows") c("preGSf90.exe", "postGSf90.exe") else c("preGSf90", "postGSf90")
  file.create(file.path(execs, exe))                 # fake executables so the exec check passes
  d <- tempfile(); dir.create(d)                     # empty run dir: no renf90.par
  expect_error(run_pregs(path_2_execs = execs, input_files_dir = d, output_files_dir = d),  "Parameter file not found")
  expect_error(run_postgs(path_2_execs = execs, input_files_dir = d, output_files_dir = d), "Parameter file not found")
})

test_that("run_predf validates its arguments", {
  expect_error(run_predf(path_2_execs = tempdir(), output_files_dir = tempdir()), "Provide the genotype file")
  nodir <- file.path(tempdir(), "does_not_exist_xyz123")
  expect_error(run_predf(path_2_execs = tempdir(), output_files_dir = nodir, snp_file = "x.geno"), "Executable not found")
  expect_false(dir.exists(nodir))
  d <- tempfile(); dir.create(d)
  expect_error(run_predf(path_2_execs = d, input_files_dir = d, output_files_dir = d, snp_file = "x.geno"), "Executable not found")
  execs <- tempfile(); dir.create(execs)
  exe <- if (.Platform$OS.type == "windows") "predf90.exe" else "predf90"
  file.create(file.path(execs, exe))                 # fake executable so the exec check passes
  d2 <- tempfile(); dir.create(d2)
  expect_error(run_predf(path_2_execs = execs, input_files_dir = d2, output_files_dir = d2, snp_file = "missing.geno"),
               "Genotype file not found")
})

test_that("run_postgibbs confirms from the log how many samples postgibbsf90 used (PG-2)", {
  skip_on_os("windows")
  ex <- tempfile(); dir.create(ex); d <- tempfile(); dir.create(d)
  writeLines("DATAFILE", file.path(d, "renf90.par"))
  write_gibbs_samples(file.path(d, "gibbs_samples"), c("1 2 2 1 1", "2 0 0 1 1"), matrix(0.5, 3, 2),
                      c(5010, 5020, 5030))                       # stored every 10 rounds
  fake <- function(used) {
    p <- file.path(ex, "postgibbsf90")
    writeLines(c("#!/bin/sh", "read par; read burn; read every; read graph",
                 "echo ' Read       1500  samples from round        5010  to       20000'",
                 if (!is.na(used)) sprintf("echo ' # samples after burn-in used =       %d'", used),
                 "echo ' G matrix for effect =    2' > postmean"), p)
    Sys.chmod(p, "755")
  }
  fake(1400)
  expect_message(r <- run_postgibbs(ex, input_files_dir = d, postgibbs_burn = 100, postgibbs_keep = 10, verbose = TRUE),
                 "used 1400 of 1500 stored samples \\(rounds 5010 to 20000")
  expect_identical(attr(r, "samples")$used, 1400)
  fake(0)
  expect_error(suppressMessages(run_postgibbs(ex, input_files_dir = d, postgibbs_burn = 5000, postgibbs_keep = 10,
                                              verbose = FALSE)), "used no samples")
  fake(NA)
  expect_warning(run_postgibbs(ex, input_files_dir = d, postgibbs_burn = 1, postgibbs_keep = 20, verbose = FALSE),
                 "Could not read from run_postgibbs.log")
  # PG-3: postgibbsf90 stops unless the interval is the storage interval or a multiple of it
  expect_error(run_postgibbs(ex, input_files_dir = d, postgibbs_burn = 0, postgibbs_keep = 1, verbose = FALSE),
               "every 10 rounds .* use 10 to read every stored sample")
  expect_error(run_postgibbs(ex, input_files_dir = d, postgibbs_burn = -1, postgibbs_keep = 10, verbose = FALSE),
               "postgibbs_burn")
  unlink(file.path(d, "gibbs_samples"))
  expect_error(run_postgibbs(ex, input_files_dir = d, postgibbs_burn = 0, postgibbs_keep = 10, verbose = FALSE),
               "No gibbs_samples")
})

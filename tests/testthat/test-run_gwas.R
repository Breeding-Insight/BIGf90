# Regression tests for run_gwas() (review findings GW-1 and GW-2). The BLUPF90 programs are small
# /bin/sh scripts that log which parameter file they were given.

gwas_prog <- function(dir, name, body) {
  p <- file.path(dir, name); writeLines(c("#!/bin/sh", body), p); Sys.chmod(p, "755"); p
}

fake_gwas_setup <- function() {
  skip_on_os("windows")
  root <- tempfile("gwas_"); ex <- file.path(root, "execs"); inp <- file.path(root, "input")
  dir.create(ex, recursive = TRUE); dir.create(inp)
  writeLines(c("a1 1 10.2", "a2 2 -999", "a3 1 9.7"), file.path(inp, "data.txt"))
  writeLines(c("a1 0 0", "a2 0 0", "a3 a1 a2"), file.path(inp, "ped.txt"))
  writeLines(c("a1 0120", "a2 1121", "a3 2101"), file.path(inp, "geno.txt"))
  writeLines(c("SNP_ID CHR POS SNP_NAME", "1 1 100 s1", "2 1 200 s2", "3 2 100 s3", "4 2 200 s4"),
             file.path(inp, "geno.mapout"))
  writeLines(c("DATAFILE", "data.txt", "TRAITS", "3", "RESIDUAL_VARIANCE", "0.7", "EFFECT", "2 cross alpha",
               "EFFECT", "1 cross alpha", "RANDOM", "animal", "FILE", "ped.txt", "SNP_FILE", "geno.txt",
               "(CO)VARIANCES", "0.3", "OPTION map_file geno.mapout", "OPTION missing -999"),
             file.path(inp, "model.par"))
  gwas_prog(ex, "renumf90", c(
    "printf 'DATAFILE\\n renf90.dat\\nNUMBER_OF_TRAITS\\n 1\\nOPTION SNP_file geno.txt\\n' > renf90.par",
    "grep '^OPTION' \"$1\" >> renf90.par                              # renumf90 copies the OPTION lines",
    "echo '1 1 1' > renf90.dat; echo x > renf90.tables; echo x > renf90.fields; echo 'renum done'"))
  gwas_prog(ex, "preGSf90", c(
    "read par; echo \"$par\" >> calls.log",
    "cp geno.txt geno.txt_clean; cp geno.mapout geno.mapout_clean; echo 'pregs done'"))
  gwas_prog(ex, "blupf90+", c(
    "pv=no; grep -q snp_p_value \"$1\" && pv=yes; echo \"blup $(basename $1) pvalue=$pv\" >> calls.log",
    "echo 'trait/effect level solution' > solutions; echo 'blup done'"))
  gwas_prog(ex, "postGSf90", c(
    "read par; pv=no; grep -q snp_p_value \"$par\" && pv=yes; echo \"postgs $par pvalue=$pv\" >> calls.log",
    "v=0; [ $pv = yes ] && v=0.02",
    "for i in 1 2 3 4; do echo \"1 2 $i 1 $((i*100)) 0.1$i 1.$i 0.25 $v\"; done > snp_sol; echo 'postgs done'"))
  list(root = root, execs = ex, par = file.path(inp, "model.par"), out = file.path(root, "run"))
}

test_that("preGSf90 gets its own parameter file; renf90.par keeps OPTION missing (GW-2)", {
  f <- fake_gwas_setup()
  suppressMessages(run_gwas(f$execs, f$par, f$out, iterations = 1, verbose = FALSE))
  par <- readLines(file.path(f$out, "renf90.par"))
  expect_true(any(grepl("OPTION missing -999", par)))
  expect_false(any(grepl("saveCleanSNPs", par)))
  expect_true(any(grepl("saveCleanSNPs", readLines(file.path(f$out, "pregs.par")))))
  expect_equal(readLines(file.path(f$out, "calls.log"))[1], "pregs.par")
})

test_that("p-values come from iteration 1 only; later iterations run without snp_p_value (GW-1)", {
  f <- fake_gwas_setup()
  g <- suppressMessages(run_gwas(f$execs, f$par, f$out, iterations = 2, snp_pvalue = TRUE, verbose = FALSE))
  calls <- readLines(file.path(f$out, "calls.log"))
  expect_identical(calls[-1], c("blup blup_pvalue.par pvalue=yes", "postgs postgs_pvalue.par pvalue=yes",
                                "blup blup.par pvalue=no",        "postgs postgs.par pvalue=no"))
  expect_true(all(g$snp_pvalues$var_a_hat > 0))                # iteration 1 table, with p-value columns
  expect_true(all(g$snp_sol$var_a_hat == 0))                   # returned iteration 2: no p-values
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(suppressMessages(qq_plot(g)))                  # plots take the iteration-1 p-values
  expect_silent(suppressMessages(manhattan_plot(g, statistic = "pvalue")))
  expect_error(qq_plot(f$out), "snp_sol_iter1")                # snp_sol in the folder is iteration 2
  expect_silent(suppressMessages(qq_plot(f$out, snp_sol_file = "snp_sol_iter1")))
})

test_that("OPTION snp_p_value in the parameter file is treated as snp_pvalue = TRUE", {
  f <- fake_gwas_setup()
  cat("OPTION snp_p_value\n", file = f$par, append = TRUE)
  expect_message(run_gwas(f$execs, f$par, f$out, iterations = 2, verbose = TRUE), "treated as snp_pvalue = TRUE")
  calls <- readLines(file.path(f$out, "calls.log"))
  expect_identical(grep("pvalue=yes", calls, value = TRUE),
                   c("blup blup_pvalue.par pvalue=yes", "postgs postgs_pvalue.par pvalue=yes"))
})

test_that("SNP weights come from one trait/effect and must match the SNP count (GW-4)", {
  ss <- data.frame(trait = 1, effect = 2, snp = 1:4, chr = 1, pos = 1:4, snp_effect = 0.1, weight = c(1, 2, 3, 4))
  expect_equal(.gwas_weights(ss, 4), c(1, 2, 3, 4))
  two <- rbind(ss, transform(ss, trait = 2))                   # two traits: 8 rows for 4 SNPs
  expect_error(.gwas_weights(two, 4), "2 trait/effect combinations")
  expect_error(.gwas_weights(ss[1:3, ], 4), "3 SNP weights for 4 SNPs")
})

test_that("the weighting formula is written explicitly, files are rewritten whole, return_iteration is checked (GW-5 to GW-8)", {
  f <- fake_gwas_setup()
  # renumf90 writes a second token on the SNP_file line; the old parser kept both as the file name
  writeLines(sub("OPTION SNP_file geno.txt", "OPTION SNP_file geno.txt geno.txt_XrefID",
                 readLines(file.path(f$execs, "renumf90")), fixed = TRUE), file.path(f$execs, "renumf90"))
  g <- suppressMessages(run_gwas(f$execs, f$par, f$out, iterations = 2, verbose = FALSE))
  post <- readLines(file.path(f$out, "postgs.par"))
  expect_true("OPTION which_weight 1" %in% post)               # Wang et al. (2012), not the program default
  expect_identical(g$which_weight, 1)
  expect_true("OPTION SNP_file geno.txt_clean" %in% post)      # whole line, one token
  expect_true("OPTION map_file geno.mapout_clean" %in% post)
  expect_length(readLines(file.path(f$out, "w")), 4)
  # NULL leaves the formula to postGSf90
  g0 <- suppressMessages(run_gwas(f$execs, f$par, file.path(f$root, "run0"), iterations = 1,
                                  which_weight = NULL, verbose = FALSE))
  expect_false(any(grepl("which_weight", readLines(file.path(f$root, "run0", "postgs.par")))))
  expect_null(g0$which_weight)
  # GW-8: checked before anything runs
  expect_error(run_gwas(f$execs, f$par, file.path(f$root, "run3"), iterations = 2, return_iteration = 3),
               "from 1 to iterations")
  expect_false(dir.exists(file.path(f$root, "run3")))
})

test_that("the original map is kept when preGSf90 writes no cleaned map (GW-7)", {
  f <- fake_gwas_setup()
  writeLines(sub("; cp geno.mapout geno.mapout_clean", "", readLines(file.path(f$execs, "preGSf90")), fixed = TRUE),
             file.path(f$execs, "preGSf90"))
  suppressMessages(run_gwas(f$execs, f$par, f$out, iterations = 1, verbose = FALSE))
  expect_true("OPTION map_file geno.mapout" %in% readLines(file.path(f$out, "postgs.par")))
})

test_that("run_postgs stops when there are no solutions (PS-2)", {
  ex <- tempfile(); dir.create(ex); d <- tempfile(); dir.create(d)
  file.create(file.path(ex, if (.Platform$OS.type == "windows") "postGSf90.exe" else "postGSf90"))
  writeLines("DATAFILE", file.path(d, "renf90.par"))
  expect_error(run_postgs(ex, input_files_dir = d, verbose = FALSE), "No 'solutions' file")
})

test_that("run_gwas returns a windows file only when this call wrote it (PS-6)", {
  f <- fake_gwas_setup()
  gwas_prog(f$execs, "postGSf90", c(                 # writes windows_variance only when asked
    "read par",
    "for i in 1 2 3 4; do echo \"1 2 $i 1 $((i*100)) 0.1$i 1.$i 0.25 0\"; done > snp_sol",
    "grep -q windows_variance \"$par\" && echo '1 2 1 1 100 2 200 s1 s2 0.9' > windows_variance; echo done"))
  g1 <- suppressMessages(run_gwas(f$execs, f$par, f$out, iterations = 1, windows_snp = 2, verbose = FALSE))
  expect_false(is.null(g1$windows_variance))
  g2 <- suppressWarnings(suppressMessages(run_gwas(f$execs, f$par, f$out, iterations = 1, verbose = FALSE)))
  expect_null(g2$windows_variance)                    # the first call's file is still there, not returned
  expect_true(file.exists(file.path(f$out, "windows_variance_iter1")))
})

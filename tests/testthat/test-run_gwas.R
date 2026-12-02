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

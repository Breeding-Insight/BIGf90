## ---------------------------------------------------------------------------
## Running the BLUPF90 programs (review finding U-1)
## ---------------------------------------------------------------------------
# Every wrapper runs its program through .run_bf90(), which
#   * calls the program with system2(): the executable path is quoted, and arguments are quoted here,
#     so folders with spaces work on every system;
#   * sends answers to interactive prompts through a temporary stdin file (gibbsf90+, preGSf90, ...);
#   * writes stdout and stderr to 'logfile', overwritten on each run (same on Unix and Windows);
#   * stops if the exit status is not 0, and stops if any file in 'expect' was not (re)written
#     during this run. The second check matters because a Fortran STOP can end a failed run with
#     status 0; without it, an output left by an earlier run would be read as if it were new.
# It must be called from the run folder. It returns, invisibly, the names of the files the run wrote
# there (see .written_since()); the wrappers report and move only those.
#' @noRd
.run_bf90 <- function(exe, args = character(), stdin_lines = NULL, logfile, expect = character(),
                      hint = NULL) {
  if (!file.exists(exe)) stop("Executable not found: ", exe, call. = FALSE)
  before <- .dir_state(".")
  start  <- Sys.time()
  stdin_file <- ""
  if (!is.null(stdin_lines)) {
    stdin_file <- tempfile("bf90_stdin_")
    writeLines(as.character(stdin_lines), stdin_file)
    on.exit(unlink(stdin_file), add = TRUE)
  }
  status <- suppressWarnings(system2(exe, args = args, stdout = logfile, stderr = logfile, stdin = stdin_file))
  if (!identical(as.integer(status), 0L))
    stop(.bf90_failure(exe, logfile, sprintf("failed (exit status %s)", status), hint), call. = FALSE)
  written <- .written_since(before, start, ".")
  .check_written(expect, written, exe, logfile, hint)
  invisible(written)
}

## Which files did a run write? (review findings PS-5, PS-6)
# A file counts as written by the run if it is new, if its size or modification time changed, or if
# its modification time is at or after the run's start. No tolerance is needed: file systems round
# time stamps down, so a file from an earlier run never looks newer than the start. (The 2-second
# tolerance used before let a run within 2 s of the previous one report that run's files as its own.)
# The one case missed: a file rewritten with the same size inside the same tick of the file-system
# clock as its previous write; it is then left where it is, never reported as new.

# Name, size and modification time of the files (not folders, not hidden files) in 'dir'.
#' @noRd
.dir_state <- function(dir = ".") {
  f <- list.files(dir)
  info <- file.info(file.path(dir, f), extra_cols = FALSE)
  keep <- !is.na(info$isdir) & !info$isdir
  data.frame(name = f[keep], size = info$size[keep], mtime = as.numeric(info$mtime[keep]),
             stringsAsFactors = FALSE)
}

# Names of the files in 'dir' that the run starting at 'start' wrote; 'before' is .dir_state() taken
# just before the run.
#' @noRd
.written_since <- function(before, start, dir = ".") {
  now <- .dir_state(dir)
  i <- match(now$name, before$name)
  now$name[is.na(i) | now$size != before$size[i] | now$mtime != before$mtime[i] |
             now$mtime >= as.numeric(start)]
}

# Stop unless every file in 'files' is among those the run wrote.
#' @noRd
.check_written <- function(files, written, exe, logfile, hint = NULL) {
  stale <- setdiff(files, written)
  if (length(stale))
    stop(.bf90_failure(exe, logfile, paste0("did not write ", paste(stale, collapse = ", "), " in this run"), hint),
         call. = FALSE)
  invisible(TRUE)
}

## Where a wrapper's results go (review finding PS-7)
# output_files_dir is used as given when it is the run folder. Otherwise it is created when needed,
# and if it already holds results of an earlier run of the same wrapper (any file in 'marker'), the
# results go to a new folder '<output_files_dir>_<YYYYmmdd-HHMMSS>' instead, so a results folder only
# ever holds one run and nothing in it is overwritten. Returns the absolute path; the folder is made
# by .move_results(), after the program has run, so a failed run leaves no empty folder.
#' @noRd
.result_dir <- function(out, run_dir, marker, fun) {
  out <- .abs_path(out)
  if (identical(out, normalizePath(run_dir))) return(out)
  held <- marker[file.exists(file.path(out, marker))]
  if (dir.exists(out) && length(held)) {
    stamp <- paste0(out, "_", format(Sys.time(), "%Y%m%d-%H%M%S"))
    new <- stamp; k <- 1
    while (file.exists(new)) { k <- k + 1; new <- paste0(stamp, "-", k) }
    message(fun, "(): ", out, " already holds results of an earlier run (", paste(held, collapse = ", "),
            "); this run's results go to ", new, ".")
    out <- new
  }
  out
}

# Absolute path of a file or folder that may not exist yet.
#' @noRd
.abs_path <- function(p) {
  p <- path.expand(p)
  if (dir.exists(p) || file.exists(p)) return(normalizePath(p))
  parent <- dirname(p)
  if (identical(parent, p)) return(p)
  file.path(.abs_path(parent), basename(p))
}

# Move 'files' (names in run_dir) to 'out' unless that is the run folder; returns .out_paths().
#' @noRd
.move_results <- function(files, run_dir, out) {
  if (!identical(normalizePath(run_dir), out)) {
    if (length(files) && !dir.exists(out)) dir.create(out, recursive = TRUE)
    .move_file(file.path(run_dir, files), file.path(out, files))
  }
  .out_paths(out, files)
}

# Error message: program, what went wrong, where the log is, and its last lines.
#' @noRd
.bf90_failure <- function(exe, logfile, what, hint = NULL) {
  tail_lines <- if (file.exists(logfile)) {
    l <- readLines(logfile, warn = FALSE); l <- trimws(l[nzchar(trimws(l))]); utils::tail(l, 6)
  } else character(0)
  paste0(basename(exe), " ", what, ". Log: ", normalizePath(logfile, mustWork = FALSE),
         if (length(tail_lines)) paste0("\nLast lines of the log:\n  ", paste(tail_lines, collapse = "\n  ")) else "",
         if (!is.null(hint)) paste0("\n", hint) else "")
}

## ---------------------------------------------------------------------------
## Argument names and return values shared by the exported functions (review finding PK-5)
## ---------------------------------------------------------------------------

# The animal effect's number in the model is `animal_effect` everywhere. The 1.0 names
# (random_effect_col in run_cva and clean_ebvs, random_effect in calc_h2 and mcmc_diagnostics)
# still work with a warning; they will be removed in BIGf90 2.0.0.
#' @noRd
.deprecated_arg <- function(old_value, old_name, new_name = "animal_effect", fun) {
  warning(fun, "(): argument '", old_name, "' is deprecated; use '", new_name,
          "'. The old name will be removed in BIGf90 2.0.0.", call. = FALSE)
  old_value
}

# Named character vector of output paths (names = file names), the value returned invisibly by
# every wrapper around a BLUPF90 program.
#' @noRd
.out_paths <- function(dir, files) {
  files <- base::unique(files)
  p <- base::file.path(dir, files)
  base::names(p) <- files
  p
}

# Check a folder argument and return its absolute path.
#' @noRd
.check_dir <- function(dir, arg) {
  if (!base::dir.exists(dir))
    stop("Directory '", dir, "' (", arg, ") does not exist. Create it before running the function.", call. = FALSE)
  base::normalizePath(dir)
}

## ---------------------------------------------------------------------------
## Windows-safe file handling (review findings U-5, RR-5, RR-6)
## ---------------------------------------------------------------------------

# TRUE where `a` and `b` are the same existing file (also through a symbolic link).
#' @noRd
.same_file <- function(a, b) {
  base::file.exists(a) & base::file.exists(b) &
    base::normalizePath(a, mustWork = FALSE) == base::normalizePath(b, mustWork = FALSE)
}

# Make `to` point at `from`: a symbolic link where the system allows one, else a hard link
# (NTFS allows these without admin rights, same drive only), else a copy. Symbolic links need
# admin rights or Developer Mode on Windows, so a plain file.symlink() left the fold folders
# empty there. Stops when none of the three works. `linkers` exists so tests can make links fail.
#' @noRd
.link_or_copy <- function(from, to, linkers = list(base::file.symlink, base::file.link)) {
  base::stopifnot(base::length(from) == base::length(to))
  for (i in base::seq_along(from)) {
    f <- from[i]; t <- to[i]
    if (!base::file.exists(f)) stop("Cannot link ", f, ": the file does not exist.", call. = FALSE)
    f <- base::normalizePath(f)                                  # a relative link target would resolve from `to`
    if (.same_file(f, t)) next                                   # already there (earlier run, same folder)
    # remove an old link or copy first; file.copy() onto a link to `f` would truncate `f` itself
    if (base::file.exists(t) || base::nzchar(base::Sys.readlink(t))) base::unlink(t)
    ok <- FALSE
    for (lk in linkers) if (!ok) ok <- base::isTRUE(base::suppressWarnings(lk(f, t)))
    if (!ok) ok <- base::file.copy(f, t, overwrite = TRUE, copy.date = TRUE)
    if (!ok || !base::file.exists(t))
      stop("Could not link or copy ", f, " to ", t, call. = FALSE)
  }
  base::invisible(to)
}

# Move files: file.rename(), or copy + delete when the rename fails (another drive).
# `renamer` exists so tests can make the rename fail.
#' @noRd
.move_file <- function(from, to, renamer = base::file.rename) {
  base::stopifnot(base::length(from) == base::length(to))
  for (i in base::seq_along(from)) {
    f <- from[i]; t <- to[i]
    if (.same_file(f, t)) next                                   # output folder is the run folder
    if (base::isTRUE(base::suppressWarnings(renamer(f, t)))) next
    if (base::nzchar(base::Sys.readlink(t))) base::unlink(t)     # never copy through a link
    if (!(base::file.copy(f, t, overwrite = TRUE, copy.date = TRUE) && base::unlink(f) == 0))
      stop("Could not move ", f, " to ", t, call. = FALSE)
  }
  base::invisible(to)
}

#' 
#' @noRd
create_folds <- function(data, num_folds) {
  n <- base::nrow(data)
  fold_size <- n %/% num_folds
  folds <- base::vector("list", num_folds)
  for (i in 1:num_folds) {
    start_index <- (i - 1) * fold_size + 1
    end_index <- if (i == num_folds) n else i * fold_size
    folds[[i]] <- data[start_index:end_index, ]
  }
  return(folds)
}

# Assign ANIMALS (not records) to num_folds folds for cross-validation.
# Every animal lands in exactly one fold, so all of its records are masked together and it is
# validated once per run; fold sizes differ by at most one animal. Duplicated IDs are dropped.
# Returns a list of num_folds vectors of animal IDs (same type as 'ids').
#' @noRd
animal_folds <- function(ids, num_folds) {
  ids <- base::unique(ids[!base::is.na(ids)])
  if(base::length(num_folds) != 1 || num_folds < 2)
    stop("'num_folds' must be a single number >= 2.")
  if(base::length(ids) < num_folds)
    stop("Only ", base::length(ids), " eligible animal(s) for ", num_folds, " folds.")
  ids <- ids[base::sample.int(base::length(ids))]                       # shuffle animals
  base::unname(base::split(ids, base::rep_len(base::seq_len(num_folds), base::length(ids))))
}

# File names written under the FILE keyword of a renf90.par (pedigree or other relationship files),
# one per random group that uses a file. Diagonal random effects (e.g. permanent environment) have an
# empty FILE line and are skipped, as is a keyword that follows FILE directly. Returns the unique
# names in order of appearance, or character(0).
#' @noRd
par_random_files <- function(par_lines) {
  i <- base::grep("^\\s*FILE\\s*$", par_lines)                          # the keyword itself, not DATAFILE / FILE_POS
  i <- i[i < base::length(par_lines)]
  f <- base::trimws(par_lines[i + 1])
  keyword <- base::grepl("^(\\(CO\\)VARIANCES|RANDOM_|OPTION|EFFECT|#)", f)
  base::unique(f[base::nzchar(f) & !keyword])
}

# Function to mutate phenotypes to missing value for given folds
mutate_folds <- function(phenos, folds, num_folds, missing_value_code, id_col) {
  base::lapply(1:num_folds, function(i) {
    phenos %>%
      dplyr::mutate(V2 = base::ifelse(phenos[[id_col]] %in% base::unlist(folds[[i]]), missing_value_code, V2))  # id_col = position of id column; unlist -> compare IDs, not a data.frame
  })
}

# Create cross-validation datasets
create_cv_datasets <- function(run, fold, data_frame, dir_path, renf90, renf90_ped_name, input_files_dir, reuse_files) {
  file_name <- base::sprintf("renf90_run%d_fold%d.dat", run, fold)
  utils::write.table(data_frame, file = file_name, sep = " ", row.names = FALSE, col.names = FALSE, quote = FALSE)
  
  if (!base::file.exists(dir_path)) {
    base::dir.create(dir_path, recursive = TRUE)
  }
  .move_file(file_name, base::file.path(dir_path, file_name))
  
  # the fold's own data file replaces the value of DATAFILE (U-6: the whole value line, not a regex)
  modified_content <- .par_set_keyword_value(renf90, "DATAFILE", file_name)
  base::writeLines(modified_content, base::file.path(dir_path, base::sprintf("renf90_run%d_fold%d.par", run, fold)))
  
  # Link the shared files into the fold folder (copied where links are not allowed, U-5)
  shared <- c(renf90_ped_name,                                           # none for models without a FILE
              base::file.path(input_files_dir, c("renf90.fields", "renf90.tables")))
  inb <- base::file.path(input_files_dir, "renf90.inb")
  if (base::file.exists(inb)) shared <- c(shared, inb)                   # renf90.inb is optional
  # Genomic: the pre-built G-inverse (Gi) + cleaned SNPs, so every fold reuses them
  shared <- c(shared, reuse_files)
  .link_or_copy(shared, base::file.path(dir_path, base::basename(shared)))
}


## ---------------------------------------------------------------------------
## Package hooks
## ---------------------------------------------------------------------------

# Register the NSE column names used across the package so R CMD check does not
# flag them as undefined global variables.
utils::globalVariables(c("V1", "V2", "V3", "V4", "trait.effect"))

.onAttach <- function(libname, pkgname){
  # The BIGf90 reference comes from inst/CITATION, so its version and year follow DESCRIPTION
  # (read here directly, which also works under devtools::load_all()).
  fallback <- function(...) paste0("BIGf90: R package version ", utils::packageVersion(pkgname),
                                   ", https://github.com/Breeding-Insight/BIGf90")
  ref <- tryCatch({
    meta <- as.list(read.dcf(system.file("DESCRIPTION", package = pkgname))[1, ])
    format(utils::readCitationFile(system.file("CITATION", package = pkgname), meta = meta), style = "text")
  }, error = fallback, warning = fallback)
  msg <- paste0("\nBIGf90 is a wrapper package for BLUPf90 family of programs, please use the following citations:\n\n",
 "BIGf90 Reference: \n",
  paste(ref, collapse = "\n"), "\n\n",
  "BLUPF90 Reference: \n",
  "Misztal, I., S. Tsuruta, D.A.L. Lourenco, I. Aguilar, A. Legarra, and Z. Vitezica. 2014.\n",
  "Manual for BLUPF90 family of programs: http://nce.ads.uga.edu/wiki/lib/exe/fetch.php?media=blupf90_all2.pdf \n\n",
  "The BLUPF90 programs are free for research, but their use should be acknowledged in publications. For commercial use,
please contact Ignacy Misztal (ignacy@uga.edu) or Daniela Lourenco (danilino@uga.edu). Provide your name, company, and purpose of use in the email."
               )

  packageStartupMessage(msg)
}


## ---------------------------------------------------------------------------
## Internal helpers for the GWAS readers and plot functions
## ---------------------------------------------------------------------------

# Canonical postGSf90 snp_sol column names (see BLUPF90 manual, POSTGSF90 outputs).
.snp_sol_names <- c("trait", "effect", "snp", "chr", "pos", "snp_effect",
                    "weight", "variance_explained", "var_a_hat")

# Name (the first columns of) a snp_sol data frame with the canonical names.
.name_snp_sol <- function(d) {
  k <- min(ncol(d), length(.snp_sol_names))
  names(d)[seq_len(k)] <- .snp_sol_names[seq_len(k)]
  d
}

# Resolve x to a single file path: a directory -> file.path(x, fname); a file -> x.
.resolve_path <- function(x, fname) {
  if(!is.character(x) || length(x) != 1)
    stop("Provide a directory or a file path (a single character string).")
  if(dir.exists(x)) file.path(x, fname) else x
}

# Read a postGSf90 'snp_sol' file, tolerating the optional header line that newer
# postGSf90 versions write. Detection: if the first token of line 1 is not numeric
# it is treated as a header and skipped.
.read_snp_sol <- function(path) {
  if(!file.exists(path)) stop("snp_sol file not found: ", path)
  first_tok  <- strsplit(trimws(readLines(path, n = 1)), "\\s+")[[1]][1]
  has_header <- is.na(suppressWarnings(as.numeric(first_tok)))
  d <- utils::read.table(path, header = FALSE, skip = if(has_header) 1L else 0L,
                         stringsAsFactors = FALSE)
  .name_snp_sol(d)
}

# Read a postGSf90 'windows_variance' file and derive, per window, the chromosome
# and the midpoint position. Columns (manual): 6 = start "Chr_Position",
# 7 = end "Chr_Position", last = variance explained.
.read_windows <- function(path) {
  if(!file.exists(path)) stop("windows_variance file not found: ", path)
  w <- utils::read.table(path, header = FALSE, stringsAsFactors = FALSE, fill = TRUE)
  sp <- strsplit(as.character(w[[6]]), "_")
  ep <- strsplit(as.character(w[[7]]), "_")
  head_num <- function(z) suppressWarnings(as.numeric(z[1]))            # chromosome
  tail_num <- function(z) suppressWarnings(as.numeric(z[length(z)]))    # position
  data.frame(chr = vapply(sp, head_num, numeric(1)),
             pos = (vapply(sp, tail_num, numeric(1)) + vapply(ep, tail_num, numeric(1))) / 2,
             variance_explained = suppressWarnings(as.numeric(w[[ncol(w)]])),
             stringsAsFactors = FALSE)
}

# Per-SNP chi-square(1) statistic for exact ssGWAS: a^2 / var(a) (Aguilar et al. 2019).
# Needs OPTION snp_p_value in the run (otherwise var_a_hat is zero).
.snp_chisq <- function(d) {
  if(is.null(d$var_a_hat) || all(d$var_a_hat == 0, na.rm = TRUE))
    stop("No p-values available (snp_sol column 'var_a_hat' is absent or all zero). ",
         "Re-run run_gwas(..., snp_pvalue = TRUE) to add OPTION snp_p_value. With iterations > 1 the ",
         "p-values are in iteration 1: pass the run_gwas() result or snp_sol_file = \"snp_sol_iter1\".")
  d$snp_effect^2 / d$var_a_hat
}

# Genomic inflation factor (Devlin & Roeder 1999): median observed chi-square over
# the null median, qchisq(0.5, 1) = 0.4549.
.lambda_gc <- function(chisq)
  stats::median(chisq, na.rm = TRUE) / stats::qchisq(0.5, df = 1)

# Benjamini-Hochberg FDR p-value threshold: the largest p(i) with p(i) <= (i/m) q.
# Returns NA if no test passes at level q.
.fdr_threshold <- function(p, q = 0.05) {
  p <- sort(p[is.finite(p)]); m <- length(p)
  if(m == 0) return(NA_real_)
  pass <- which(p <= (seq_len(m) / m) * q)
  if(length(pass)) p[max(pass)] else NA_real_
}

## ---------------------------------------------------------------------------
## renf90.par structure
## ---------------------------------------------------------------------------

# Keyword blocks of a parameter file (review findings RR-2, CV-9, CV-10, GW-6). A block is a line that
# holds only the keyword (spaces and a trailing "# comment" allowed) followed by its value line, as in
# "DATAFILE" / " renf90.dat". The keyword is not matched inside comments or other lines.
#' @noRd
.par_keyword_lines <- function(par_lines, keyword) {
  base::grep(base::paste0("^\\s*", keyword, "\\s*(#.*)?$"), par_lines, ignore.case = TRUE)
}

# Value line of the first block 'keyword' (trimmed), or NULL. With unique = TRUE a second block is an error.
#' @noRd
.par_keyword_value <- function(par_lines, keyword, unique = FALSE, file = "the parameter file") {
  i <- .par_keyword_lines(par_lines, keyword)
  i <- i[i < base::length(par_lines)]
  if (!base::length(i)) return(NULL)
  if (unique && base::length(i) > 1)
    stop(keyword, " appears ", base::length(i), " times in ", file, " (lines ", base::paste(i, collapse = ", "),
         "); keep one.", call. = FALSE)
  v <- base::trimws(par_lines[i[1] + 1])
  base::structure(v, line = i[1] + 1)
}

# Replace the value line of every block 'keyword'.
#' @noRd
.par_set_keyword_value <- function(par_lines, keyword, value) {
  i <- .par_keyword_lines(par_lines, keyword)
  i <- i[i < base::length(par_lines)]
  par_lines[i + 1] <- base::paste0(" ", value)
  par_lines
}

# "OPTION <name> <value> ..." lines of a renf90.par, comments excluded.
#' @noRd
.par_option_lines <- function(par_lines, name) {
  base::grep(base::paste0("^\\s*OPTION\\s+", name, "(\\s|$)"), par_lines, ignore.case = TRUE)
}

# First argument of OPTION 'name' (e.g. the genotype file of OPTION SNP_file), or NULL. Only the token
# right after the option name is taken, so "OPTION SNP_file geno.txt geno.txt_XrefID" gives geno.txt and
# trailing spaces do not give "".
#' @noRd
.par_option_value <- function(par_lines, name) {
  i <- .par_option_lines(par_lines, name)
  if (!base::length(i)) return(NULL)
  tok <- base::strsplit(base::trimws(par_lines[i[1]]), "\\s+")[[1]]
  if (base::length(tok) < 3) return(NULL)
  tok[3]
}

# Rewrite every OPTION 'name' line as "OPTION name value" (the whole line, so a folder or a second
# argument in the old line cannot survive).
#' @noRd
.par_set_option <- function(par_lines, name, value) {
  i <- .par_option_lines(par_lines, name)
  canonical <- base::sub("^\\s*OPTION\\s+(\\S+).*$", "\\1", par_lines[i])
  par_lines[i] <- base::paste("OPTION", canonical, value)
  par_lines
}

# A file named in a parameter file, resolved against the folder of that file unless it is absolute.
#' @noRd
.resolve_in <- function(dir, f) {
  if (base::grepl("^(/|~|[A-Za-z]:[/\\\\]|\\\\\\\\)", f)) base::path.expand(f) else base::file.path(dir, f)
}

# Effect numbers listed under every RANDOM_GROUP of a renf90.par (CV-8, RP-1).
.par_random_effects <- function(par_lines) {
  rg <- grep("^\\s*RANDOM_GROUP\\s*$", par_lines)
  e  <- suppressWarnings(as.integer(unlist(strsplit(trimws(par_lines[rg + 1]), "\\s+"))))
  unique(e[!is.na(e)])
}

# Column of effect 'effect' in renf90.dat, read from the line of that effect under
# "EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT" (one position per trait,
# then the number of levels and the type): its first non-zero position (CV-3). renf90.dat can
# hold weights, nested covariables or random-regression covariables before the effects, so the
# column is not always number of traits + effect number.
.par_effect_column <- function(par_lines, effect) {
  nt <- suppressWarnings(as.integer(trimws(par_lines[grep("^\\s*NUMBER_OF_TRAITS", par_lines)[1] + 1])))
  ne <- suppressWarnings(as.integer(trimws(par_lines[grep("^\\s*NUMBER_OF_EFFECTS", par_lines)[1] + 1])))
  h  <- grep("^\\s*EFFECTS:", par_lines)[1]
  if(is.na(nt) || is.na(ne) || is.na(h))
    stop("Could not read NUMBER_OF_TRAITS, NUMBER_OF_EFFECTS or the EFFECTS: block of renf90.par.")
  if(effect < 1 || effect > ne) stop("Effect ", effect, " is not in renf90.par (", ne, " effects).")
  x <- suppressWarnings(as.integer(strsplit(trimws(par_lines[h + effect]), "\\s+")[[1]][seq_len(nt)]))
  x <- x[!is.na(x) & x > 0]
  if(!length(x)) stop("Could not read the data-file column of effect ", effect, " from renf90.par.")
  x[1]
}

# File named under FILE in the RANDOM_GROUP that contains 'effect' (e.g. renadd02.ped for the animal
# effect), or NULL when that group has no file.
.par_group_file <- function(par_lines, effect) {
  rg <- grep("^\\s*RANDOM_GROUP\\s*$", par_lines)
  for(k in seq_along(rg)) {
    eff <- suppressWarnings(as.integer(strsplit(trimws(par_lines[rg[k] + 1]), "\\s+")[[1]]))
    if(!effect %in% eff) next
    end <- if(k < length(rg)) rg[k + 1] - 1 else length(par_lines)
    fl  <- grep("^\\s*FILE\\s*$", par_lines[rg[k]:end]) + rg[k] - 1
    f   <- if(length(fl)) trimws(par_lines[fl[1] + 1]) else ""
    return(if(nzchar(f)) f else NULL)
  }
  NULL
}

# Renumbered level -> original ID of the animal effect, plus inbreeding F where renf90.inb has it
# (CE-1). The map comes from the animal's renumbered pedigree (renaddXX.ped: column 1 = renumbered
# ID, column 10 = original ID), named under FILE in its RANDOM_GROUP of renf90.par (or the only
# renadd*.ped in the folder). renf90.inb (original ID, F, renumbered ID) supplies F, and the IDs only
# when no renumbered pedigree is found. Returns a data frame: level, ID, F (NA when unknown).
.renum_id_map <- function(effect, dir = ".") {
  ped <- NULL
  if(file.exists(file.path(dir, "renf90.par"))) ped <- .par_group_file(readLines(file.path(dir, "renf90.par")), effect)
  if(is.null(ped) || !file.exists(file.path(dir, ped))) {
    cand <- list.files(dir, pattern = "^renadd[0-9]+\\.ped$")
    ped  <- if(length(cand) == 1) cand else NULL
  }
  inb <- file.path(dir, "renf90.inb")
  f_tab <- if(file.exists(inb)) {
    m <- utils::read.table(inb, header = FALSE, colClasses = "character", fill = TRUE)
    data.frame(ID = m[[1]], F = suppressWarnings(as.numeric(m[[2]])), level = suppressWarnings(as.integer(m[[3]])),
               stringsAsFactors = FALSE)
  } else NULL
  if(!is.null(ped)) {
    p <- utils::read.table(file.path(dir, ped), header = FALSE, colClasses = "character", fill = TRUE)
    if(ncol(p) < 10) stop("The renumbered pedigree ", ped, " has fewer than 10 columns; cannot read original IDs.")
    map <- data.frame(level = as.integer(p[[1]]), ID = p[[10]], stringsAsFactors = FALSE)
    map$F <- if(is.null(f_tab)) NA_real_ else f_tab$F[match(map$level, f_tab$level)]
    return(map)
  }
  if(!is.null(f_tab)) return(f_tab[, c("level", "ID", "F")])
  stop("Cannot map renumbered IDs to original IDs: no renumbered pedigree (renaddXX.ped) or renf90.inb in ",
       normalizePath(dir), ".")
}

## ---------------------------------------------------------------------------
## (Co)variance components and heritability (shared by calc_h2, mcmc_diagnostics
## and run_cva; review findings CH-1, CH-2, CH-5, MD-3, U-7, U-8)
## ---------------------------------------------------------------------------

# Parameter descriptors of a gibbsf90+ 'gibbs_samples' file: one row per (co)variance
# parameter, in file order, giving the two effects (0 = residual) and the two traits it
# refers to. Header layout: line 1 = "<code> <n_params> ..."; then n_params lines
# "pos eff1 eff2 trt1 trt2".
.read_gibbs_desc <- function(path) {
  if(!file.exists(path)) stop("Gibbs sample file not found: ", path)
  hdr <- suppressWarnings(as.integer(strsplit(trimws(readLines(path, n = 1)), "\\s+")[[1]]))
  np  <- hdr[2]
  if(is.na(np) || np < 1) stop("Could not read the parameter count from ", path, ".")
  d <- readLines(path, n = 1 + np)[-1]
  m <- do.call(rbind, lapply(strsplit(trimws(d), "\\s+"),
                             function(x) suppressWarnings(as.integer(x))[1:5]))
  if(length(d) != np || anyNA(m))
    stop("Could not read the parameter descriptors (pos eff1 eff2 trt1 trt2) from ", path, ".")
  data.frame(eff1 = m[, 2], eff2 = m[, 3], trt1 = m[, 4], trt2 = m[, 5])
}

# Column names for (co)variance parameters, from their descriptors. With one trait the
# names are the same as in earlier versions (var_eff<k>, cov_<k>_<l>, residual_var). With
# several traits each name carries its traits (var_eff2_t1, cov_eff2_t1_t2, cov_2_3_t1_t2,
# residual_var_t2, residual_cov_t1_t2), so a between-trait covariance is never named as a
# variance (U-7).
.vc_names <- function(desc) {
  multi <- any(c(desc$trt1, desc$trt2) != 1)
  tt <- function(...) if(multi) paste0("_t", c(...), collapse = "") else ""
  nm <- vapply(seq_len(nrow(desc)), function(i) {
    e1 <- desc$eff1[i]; e2 <- desc$eff2[i]; t1 <- desc$trt1[i]; t2 <- desc$trt2[i]
    if(e1 == 0 && e2 == 0) {
      if(t1 == t2) paste0("residual_var", tt(t1)) else paste0("residual_cov_t", t1, "_t", t2)
    } else if(e1 == e2) {
      if(t1 == t2) paste0("var_eff", e1, tt(t1)) else paste0("cov_eff", e1, "_t", t1, "_t", t2)
    } else paste0("cov_", e1, "_", e2, tt(t1, t2))
  }, character(1))
  make.unique(nm)
}

# Indices of the parameters to keep when a symmetric element is stored twice:
# (eff1, trt1, eff2, trt2) and (eff2, trt2, eff1, trt1) are the same (co)variance.
.vc_unique <- function(desc) {
  a <- paste(desc$eff1, desc$trt1); b <- paste(desc$eff2, desc$trt2)
  which(!duplicated(ifelse(a <= b, paste(a, b, sep = "|"), paste(b, a, sep = "|"))))
}

# Heritability of every trait from (co)variance components and their descriptors.
# 'vals' has one row per Gibbs sample (or one row of posterior means or prior values)
# and one column per descriptor row. For trait t:
#   sigma2_a = variance of 'random_effect' for trait t
#   sigma2_p = variances of every random effect and of the residual for trait t
#              + cov_weight x covariances between different random effects of trait t
# Covariances between traits never enter (CH-5, MD-3). With cov_weight = 1 this is
# Willham's (1972) phenotypic variance of a direct-maternal model,
# sigma2_a + sigma2_m + sigma_am + sigma2_e: an animal and its dam are related by 1/2 and
# the direct-maternal covariance enters twice (CH-1). Returns matrices with one row per row
# of 'vals' and one column per trait: h2, sigma_a, sigma_e, sigma_p.
.h2_from_vc <- function(vals, desc, random_effect, cov_weight = 1) {
  vals <- as.matrix(vals)
  if(ncol(vals) != nrow(desc))
    stop("Found ", ncol(vals), " (co)variance values but ", nrow(desc), " parameter descriptors.")
  if(!is.numeric(cov_weight) || length(cov_weight) != 1 || !is.finite(cov_weight))
    stop("'cov_weight' must be a single number.")
  keep <- .vc_unique(desc)
  vals <- vals[, keep, drop = FALSE]; desc <- desc[keep, , drop = FALSE]
  traits <- sort(unique(c(desc$trt1, desc$trt2)))
  res <- list(h2 = NULL, sigma_a = NULL, sigma_e = NULL, sigma_p = NULL)
  for(t in traits) {
    in_t   <- desc$trt1 == t & desc$trt2 == t
    is_var <- in_t & desc$eff1 == desc$eff2
    is_cov <- in_t & desc$eff1 != desc$eff2 & desc$eff1 > 0 & desc$eff2 > 0
    gen    <- which(is_var & desc$eff1 == random_effect)
    resid  <- which(is_var & desc$eff1 == 0)
    if(length(gen) == 0)
      stop("No variance for effect ", random_effect,
           if(length(traits) > 1) paste0(" and trait ", t) else "",
           ". Check 'random_effect' (the effect number of the animal effect).")
    s_p <- rowSums(vals[, is_var, drop = FALSE]) + cov_weight * rowSums(vals[, is_cov, drop = FALSE])
    res$sigma_a <- cbind(res$sigma_a, vals[, gen[1]])
    res$sigma_e <- cbind(res$sigma_e, if(length(resid)) vals[, resid[1]] else NA_real_)
    res$sigma_p <- cbind(res$sigma_p, s_p)
    res$h2      <- cbind(res$h2, vals[, gen[1]] / s_p)
  }
  lapply(res, function(m) { m <- as.matrix(m); dimnames(m) <- list(NULL, paste0("trait", traits)); m })
}

# 95% highest posterior density interval, computed as coda::HPDinterval() does.
.hpd <- function(x, prob = 0.95) {
  x <- sort(x[is.finite(x)]); n <- length(x)
  if(n < 2) return(c(NA_real_, NA_real_))
  gap <- max(1, min(n - 1, round(n * prob)))
  i <- which.min(x[seq_len(n - gap) + gap] - x[seq_len(n - gap)])
  c(x[i], x[i + gap])
}

# Descriptors and values of (co)variance matrices printed as square blocks
# (postgibbsf90 'postmean', renf90.par). 'blocks' is a list of list(effects = effect
# numbers, 0 for the residual; values = the matrix, row by row). Within a block BLUPF90
# orders the matrix by effect, then by trait within effect, so element i is effect
# effects[(i - 1) %/% nt + 1] and trait (i - 1) %% nt + 1, with nt = size / number of
# effects. Returns the upper triangle as one row of values plus descriptors.
.vc_from_blocks <- function(blocks, where) {
  desc <- list(); vals <- numeric(0)
  for(b in blocks) {
    k  <- round(sqrt(length(b$values)))
    ne <- length(b$effects)
    if(k < 1 || k * k != length(b$values) || k %% ne != 0)
      stop("Unexpected (co)variance matrix for effect(s) ", paste(b$effects, collapse = " "),
           " in ", where, ": ", length(b$values), " values.")
    nt <- k %/% ne
    M  <- matrix(b$values, k, k, byrow = TRUE)
    for(i in seq_len(k)) for(j in i:k) {
      desc[[length(desc) + 1]] <- c(b$effects[(i - 1) %/% nt + 1], b$effects[(j - 1) %/% nt + 1],
                                    (i - 1) %% nt + 1, (j - 1) %% nt + 1)
      vals <- c(vals, M[i, j])
    }
  }
  if(!length(desc)) stop("No (co)variance components found in ", where, ".")
  desc <- as.data.frame(do.call(rbind, desc))
  names(desc) <- c("eff1", "eff2", "trt1", "trt2")
  list(values = matrix(vals, nrow = 1, dimnames = list(NULL, .vc_names(desc))), desc = desc)
}

# Posterior means from a postgibbsf90 'postmean' file: blocks headed
# "G matrix for effect = <effect number(s)>" and "R matrix", each followed by its square
# matrix. postgibbsf90 names a group of correlated effects by its FIRST effect only: a
# direct-maternal group (effects 2 and 3) is printed as "G matrix for effect = 2" followed by
# a 2 x 2 matrix. So the number of traits is taken from the R matrix, and when a G matrix is
# larger than (effects in its header) x (traits), the group's effects are taken from the
# RANDOM_GROUP lines of renf90.par in the same folder (CH-1, CH-2).
.read_postmean_vc <- function(path, par_file = file.path(dirname(path), "renf90.par")) {
  if(!file.exists(path)) stop("Posterior-mean file not found: ", path)
  blocks <- list(); cur <- 0L
  for(ln in readLines(path)) {
    if(grepl("G matrix for effect", ln)) {
      eff <- suppressWarnings(as.integer(strsplit(trimws(sub(".*=", "", ln)), "\\s+")[[1]]))
      if(!length(eff) || anyNA(eff)) stop("Could not read the effect number(s) in '", trimws(ln), "' in ", path, ".")
      blocks[[length(blocks) + 1]] <- list(effects = eff, values = numeric(0)); cur <- length(blocks)
    } else if(grepl("R matrix", ln, ignore.case = TRUE)) {
      blocks[[length(blocks) + 1]] <- list(effects = 0L, values = numeric(0)); cur <- length(blocks)
    } else if(cur > 0) {
      v <- suppressWarnings(as.numeric(strsplit(trimws(ln), "\\s+")[[1]]))
      blocks[[cur]]$values <- c(blocks[[cur]]$values, v[!is.na(v)])
    }
  }
  if(!length(blocks))
    stop("Could not parse any variance components from ", path,
         " (it may be empty if postgibbsf90 failed). Set from_postmean = FALSE to read the Gibbs samples.")
  is_r <- vapply(blocks, function(b) identical(b$effects, 0L), logical(1))
  if(sum(is_r) != 1) stop("Expected one 'R matrix' block in ", path, ".")
  nt <- round(sqrt(length(blocks[[which(is_r)]]$values)))
  groups <- NULL
  if(file.exists(par_file)) {
    pl <- readLines(par_file)
    groups <- lapply(grep("^\\s*RANDOM_GROUP\\s*$", pl), function(i)
      suppressWarnings(as.integer(strsplit(trimws(pl[i + 1]), "\\s+")[[1]])))
  }
  for(i in which(!is_r)) {
    b <- blocks[[i]]; k <- round(sqrt(length(b$values)))
    if(k == length(b$effects) * nt) next
    g <- Filter(function(x) length(x) && !anyNA(x) && x[1] == b$effects[1] && length(x) * nt == k, groups)
    if(length(g) != 1)
      stop("The G matrix for effect ", paste(b$effects, collapse = " "), " in ", path, " is ", k, " x ", k,
           ", which does not fit ", nt, " trait(s), and ",
           if(is.null(groups)) paste0("renf90.par was not found next to it (", par_file, ")")
           else "no RANDOM_GROUP in renf90.par starts with that effect",
           ", so its effects are unknown. Use from_postmean = FALSE to read the Gibbs samples.")
    blocks[[i]]$effects <- g[[1]]
  }
  .vc_from_blocks(blocks, path)
}

# Starting (co)variances in a renf90.par: the (CO)VARIANCES of every RANDOM_GROUP and the
# RANDOM_RESIDUAL VALUES.
.read_par_vc <- function(par_lines) {
  num_after <- function(i) {
    v <- numeric(0); j <- i + 1
    while(j <= length(par_lines)) {
      x <- suppressWarnings(as.numeric(strsplit(trimws(par_lines[j]), "\\s+")[[1]]))
      if(!length(x) || anyNA(x)) break
      v <- c(v, x); j <- j + 1
    }
    v
  }
  rg  <- grep("^\\s*RANDOM_GROUP\\s*$", par_lines)
  cv  <- grep("^\\s*\\(CO\\)VARIANCES\\s*$", par_lines)
  res <- grep("^\\s*RANDOM_RESIDUAL", par_lines)
  if(!length(res)) stop("No RANDOM_RESIDUAL in renf90.par.")
  blocks <- lapply(rg, function(i) {
    eff <- suppressWarnings(as.integer(strsplit(trimws(par_lines[i + 1]), "\\s+")[[1]]))
    ci  <- cv[cv > i][1]
    if(anyNA(eff) || is.na(ci)) stop("Could not read RANDOM_GROUP at line ", i, " of renf90.par.")
    list(effects = eff, values = num_after(ci))
  })
  .vc_from_blocks(c(blocks, list(list(effects = 0L, values = num_after(res[1])))), "renf90.par")
}

# Read a gibbsf90+ 'gibbs_samples' file into a matrix of (co)variance-component
# samples. Layout: line 1 = "<code> <n_params> ..."; the next n_params lines are
# descriptors "pos eff1 eff2 trt1 trt2"; then per stored sample a PAIR of lines
# (a "round n_params" line followed by the n_params values). Returns the value
# matrix (columns named from the descriptors, see .vc_names), the round numbers, and the
# descriptors (data frame eff1, eff2, trt1, trt2).
.read_gibbs_matrix <- function(path) {
  desc  <- .read_gibbs_desc(path)
  np    <- nrow(desc)
  lines <- readLines(path)
  body  <- lines[-(1:(1 + np))]
  if(length(body) < 2) stop("Gibbs sample file '", path, "' has no samples.")
  round_lines <- body[seq(1, length(body), by = 2)]
  val_lines   <- body[seq(2, length(body), by = 2)]
  n <- min(length(round_lines), length(val_lines))
  rounds <- suppressWarnings(as.integer(sub("\\s.*", "", trimws(round_lines[seq_len(n)]))))
  vals <- do.call(rbind, lapply(strsplit(trimws(val_lines[seq_len(n)]), "\\s+"),
                                function(x) suppressWarnings(as.numeric(x))[seq_len(np)]))
  colnames(vals) <- .vc_names(desc)
  ok <- stats::complete.cases(vals) & is.finite(rounds)
  list(values = vals[ok, , drop = FALSE], rounds = rounds[ok], desc = desc)
}

# Read a postgibbsf90 'postgibbs_samples' file (tabular: sample#, iteration#,
# n_params, then the n_params (co)variance components) into a value matrix + rounds.
# The file has no labels; its columns are the parameters of gibbs_samples in the same
# order, so they are named from that file's descriptors when it is in the same folder
# (U-8). Without it the columns are var_1, var_2, ... and desc is NULL.
.read_postgibbs_matrix <- function(path, gibbs_samples = file.path(dirname(path), "gibbs_samples")) {
  if(!file.exists(path)) stop("postgibbs_samples file not found: ", path)
  if(length(readLines(path, n = 1)) == 0)
    stop("postgibbs_samples is empty at ", path,
         " (postgibbsf90 may have failed; use source = \"gibbs\").")
  tab <- utils::read.table(path, header = FALSE)
  np  <- suppressWarnings(as.integer(tab[1, 3]))
  if(is.na(np) || np < 1 || ncol(tab) < 3 + np)
    stop("Unexpected postgibbs_samples layout in ", path, " (use source = \"gibbs\").")
  vc   <- as.matrix(tab[, 4:(3 + np), drop = FALSE])
  desc <- if(file.exists(gibbs_samples)) tryCatch(.read_gibbs_desc(gibbs_samples), error = function(e) NULL)
  if(!is.null(desc) && nrow(desc) != np) desc <- NULL
  colnames(vc) <- if(is.null(desc)) paste0("var_", seq_len(np)) else .vc_names(desc)
  list(values = vc, rounds = tab[[2]], desc = desc)
}

# Build the named list of Manhattan reference-line heights from 'threshold'.
# Numeric values are drawn as-is (variance or p-value scale); the character options
# "bonferroni" / "fdr" / "meff" are computed on the -log10(p) scale and only valid
# for the per-SNP p-value plot. Returns a named list (name -> y height).
.manhattan_lines <- function(threshold, d, pv_mode, alpha, meff) {
  if(is.null(threshold)) return(list())
  if(isTRUE(threshold)) threshold <- "bonferroni"
  out <- list()
  if(is.numeric(threshold)){
    for(v in threshold) out[[sprintf("y = %.3g", v)]] <- v
    return(out)
  }
  if(is.character(threshold)){
    if(!pv_mode)
      stop("Named thresholds (\"bonferroni\"/\"fdr\"/\"meff\") apply only to statistic = ",
           "\"pvalue\", by = \"snp\". For a variance plot pass a numeric cutoff.")
    m <- nrow(d)
    for(t in tolower(threshold)){
      if(t == "bonferroni")      out[["Bonferroni"]]      <- -log10(alpha / m)
      else if(t == "meff"){
        if(is.null(meff)) stop("threshold = \"meff\" needs the effective number of tests via meff = .")
        out[["Meff Bonferroni"]] <- -log10(alpha / meff)
      } else if(t == "fdr"){
        pf <- .fdr_threshold(d$p, alpha)
        if(is.finite(pf)) out[["FDR (BH)"]] <- -log10(pf)
        else message("No SNP passes FDR at q = ", alpha, "; FDR line omitted.")
      } else stop("Unknown threshold: ", t)
    }
    return(out)
  }
  stop("'threshold' must be NULL, a number, or a character vector of ",
       "\"bonferroni\" / \"fdr\" / \"meff\".")
}

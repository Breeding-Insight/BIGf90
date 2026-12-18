#' Run a single-step GWAS (ssGBLUP / wssGBLUP) workflow
#'
#' Orchestrates a genome-wide association analysis with the BLUPf90 programs, using
#' weighted single-step GBLUP (wssGBLUP). It chains the individual wrappers:
#' \code{\link{run_renum}} renumbers the model, \code{\link{run_pregs}} does the genomic
#' QC and saves the cleaned SNPs, then the SNP effects are estimated iteratively --
#' \code{\link{run_blup}} solves the (weighted) genomic evaluation and
#' \code{\link{run_postgs}} back-solves the SNP effects and their weights, which are fed
#' back in for the next iteration. With \code{iterations = 1} all SNP weights are 1, i.e.
#' plain ssGBLUP; with more iterations the weights become SNP-specific (wssGBLUP). This
#' follows Wang et al. (2012), whose weight \eqn{w_i = 2 p_i (1 - p_i) \hat{a}_i^2} is set explicitly
#' (\code{which_weight = 1}), so results do not change if postGSf90's default changes. The weights
#' are iterated for one trait and one genomic effect; a model with more stops when
#' \code{iterations > 1}.
#'
#' The model is defined by the parameter file you pass -- build it with
#' \code{\link{write_par}}, including a \code{SNP_file}, a \code{map_file} (needed for
#' 1-Mb windows and Manhattan plots) and the variance components (estimate them first,
#' e.g. with \code{\link{run_gibbs}}).
#'
#' @param path_2_execs folder with the BLUPf90 executables (renumf90, preGSf90, blupf90+, postGSf90). In quotes "".
#' @param raw_par_file the raw model parameter file (as fed to renumf90); its directory
#'   should also hold the data, pedigree, genotype and map files. In quotes "".
#' @param output_files_dir directory to run in and store all outputs (created if needed).
#' @param iterations number of wssGBLUP iterations. 1 = ssGBLUP (equal weights);
#'   2 (default) reproduces the second-iteration weights used by Vallejo et al. (2024).
#' @param windows_mbp optional window size in Mb (OPTION windows_variance_mbp); needs a
#'   map_file. NULL to skip. postGSf90 writes the share of genetic variance explained by each
#'   window to windows_variance; the windows it lists do not overlap (with postGSf90 1.78 they
#'   also need not cover every SNP), and \code{\link{manhattan_plot}(by = "window")} draws one
#'   point per listed window.
#' @param windows_snp optional window size in number of adjacent SNPs
#'   (OPTION windows_variance); use when no map is available. NULL to skip.
#' @param which_weight postGSf90 OPTION which_weight, the formula for the SNP weights fed back
#'   into G. 1 (default): \eqn{w = 2p(1-p)\hat{a}^2} (Wang et al. 2012). 2: \eqn{\hat{a}^2}.
#'   "nonlinearA" (optionally with its constant, e.g. "nonlinearA 1.05"): VanRaden (2008).
#'   NULL writes no option and leaves the formula to the postGSf90 version in use.
#' @param snp_pvalue logical (default FALSE); if TRUE add OPTION snp_p_value to the
#'   blupf90+ and postGSf90 steps of the FIRST iteration so exact-GWAS p-values are
#'   produced (snp_sol column var_a_hat), enabling p-value Manhattan and QQ plots. Slower
#'   and memory-heavy. The p-values always come from iteration 1 (ssGBLUP, equal SNP
#'   weights), the model the chi-square test of Aguilar et al. (2019) is derived for. In
#'   later iterations G is weighted by SNP effects estimated from the same data, so the
#'   test statistic no longer has that null distribution and its p-values are not
#'   calibrated. They are returned in \code{snp_pvalues} and kept in snp_sol_iter1.
#' @param return_iteration which iteration's SNP solutions to return, a whole number from 1 to
#'   \code{iterations}. NULL = last.
#' @param verbose logical; if TRUE prints progress and the program logs.
#'
#' @return (invisibly) a list with: \code{snp_sol} (the returned iteration's SNP-solution
#'   table as a named data frame), \code{snp_pvalues} (with \code{snp_pvalue = TRUE}, the
#'   iteration-1 table that carries the p-value columns; NULL otherwise),
#'   \code{windows_variance} (path to that iteration's
#'   window-variance file if this call wrote one, NULL otherwise; a file left in the folder
#'   by an earlier call is not returned), \code{iterations}, \code{return_iteration},
#'   \code{which_weight} (the value written, or NULL) and \code{run_dir}. \code{\link{manhattan_plot}} and \code{\link{qq_plot}} take their
#'   p-values from \code{snp_pvalues} when given this list. Each iteration also leaves snp_sol_iterN / windows_variance_iterN in
#'   the run directory.
#' @references Wang H et al. (2012) Genet Res 94:73-83. Vallejo RL et al. (2024)
#'   Aquaculture 586:740819. Aguilar I et al. (2019) Genet Sel Evol 51:28 (p-values in
#'   ssGBLUP). VanRaden PM (2008) J Dairy Sci 91:4414-4423. Misztal I et al. (2015) BLUPF90 family
#'   of programs; postGSf90 readme, https://nce.ads.uga.edu/wiki/doku.php?id=readme.pregsf90.
#' @examples
#' \dontrun{
#' run_gwas(path_2_execs     = "/path/to/bf90_execs/",
#'          raw_par_file     = "gwas_model.par",
#'          output_files_dir = "gwas_run",
#'          iterations = 2, windows_mbp = 1)
#' }
#'
#' @export
run_gwas <- function(path_2_execs,
                     raw_par_file,
                     output_files_dir,
                     iterations = 2,
                     windows_mbp = NULL,
                     windows_snp = NULL,
                     which_weight = 1,
                     snp_pvalue = FALSE,
                     return_iteration = NULL,
                     verbose = TRUE) {

  if(missing(raw_par_file)) stop("Provide the model parameter file in 'raw_par_file'.")
  raw_par_file <- normalizePath(raw_par_file)
  if(!file.exists(raw_par_file)) stop("Parameter file not found: ", raw_par_file)
  if(length(iterations) != 1 || !is.finite(iterations) || iterations < 1 || iterations != round(iterations))
    stop("'iterations' must be a whole number >= 1.")
  if(!is.null(return_iteration) &&                                                   # GW-8
     (length(return_iteration) != 1 || !is.finite(return_iteration) || return_iteration != round(return_iteration) ||
      return_iteration < 1 || return_iteration > iterations))
    stop("'return_iteration' must be a whole number from 1 to iterations (", iterations, ").")
  input_dir <- dirname(raw_par_file)
  if(!dir.exists(output_files_dir)) dir.create(output_files_dir, recursive = TRUE)
  output_files_dir <- normalizePath(output_files_dir)

  say     <- function(...) if(verbose) base::message(...)
  add_opt <- function(lines, opt) if(any(grepl(opt, lines, fixed = TRUE))) lines else c(lines, paste("OPTION", opt))

  ## 1. renumf90 --------------------------------------------------------------
  say("run_gwas [renum]: renumbering ...")
  run_renum(path_2_execs, raw_par_file = raw_par_file, output_files_dir = output_files_dir, verbose = FALSE)
  inb <- file.path(input_dir, "renf90.inb")
  if(file.exists(inb)) .move_file(inb, file.path(output_files_dir, "renf90.inb"))

  par_path  <- file.path(output_files_dir, "renf90.par")
  par_lines <- readLines(par_path)

  # bring the SNP map into the run dir (renumf90 does not copy it)
  map_opt  <- .par_option_value(par_lines, "map_file")
  map_name <- if(!is.null(map_opt)) basename(map_opt) else NULL
  if(!is.null(map_name) && !file.exists(file.path(output_files_dir, map_name)) && file.exists(file.path(input_dir, map_name)))
    file.copy(file.path(input_dir, map_name), file.path(output_files_dir, map_name))

  if(!snp_pvalue && any(grepl("^\\s*OPTION\\s+snp_p_value", par_lines))) {
    snp_pvalue <- TRUE                                                             # asked for in the .par itself
    say("run_gwas: OPTION snp_p_value is in the parameter file; treated as snp_pvalue = TRUE.")
  }
  snp_opt <- .par_option_value(par_lines, "SNP_file")                              # token after OPTION SNP_file (GW-6)
  if(is.null(snp_opt)) stop("No OPTION SNP_file in renf90.par - run_gwas needs a genomic model.")
  snp_base  <- basename(snp_opt)
  clean_snp <- paste0(snp_base, "_clean")

  cur <- getwd(); on.exit(setwd(cur), add = TRUE)
  setwd(output_files_dir)

  ## 2. preGSf90: QC + cleaned SNP set ---------------------------------------
  # Written to its own file (GW-2): overwriting renf90.par dropped OPTION missing from it, so a later
  # run_blup() or run_cva() in this folder read the missing code (e.g. -999) as a phenotype.
  say("run_gwas [preGS]: genotype QC ...")
  pre_par <- add_opt(par_lines, "saveCleanSNPs")
  pre_par <- pre_par[!grepl("OPTION[[:space:]]+missing", pre_par, ignore.case = TRUE)]  # preGSf90 rejects OPTION missing
  writeLines(pre_par, "pregs.par")
  pre <- run_pregs(path_2_execs, input_files_dir = output_files_dir, output_files_dir = output_files_dir,
                   par_file = "pregs.par", verbose = FALSE)
  if(!(clean_snp %in% names(pre))) stop("preGSf90 did not produce the cleaned SNP file '", clean_snp,   # written in this run (U-1)
                                   "'. Check run_pregs.log in ", output_files_dir)

  # number of clean SNPs = length of the genotype string on the first line
  first <- strsplit(trimws(readLines(clean_snp, n = 1)), "\\s+")[[1]]
  nsnp  <- nchar(first[length(first)])

  ## build the per-iteration parameter files (cleaned SNPs, weighted G) -------
  base_par <- .par_set_option(par_lines, "SNP_file", clean_snp)                     # point at cleaned SNPs (whole line)
  if(!is.null(map_name)) {                                                         # and the matching cleaned map, if
    map_clean <- paste0(map_name, "_clean")                                        # this preGSf90 wrote one (GW-7)
    base_par <- .par_set_option(base_par, "map_file", if(file.exists(map_clean)) map_clean else map_name)
    if(!file.exists(map_clean)) say("run_gwas: preGSf90 wrote no ", map_clean, "; postGSf90 reads ", map_name, ".")
  }
  base_par <- gsub("saveCleanSNPs", "no_quality_control", base_par, fixed = TRUE)
  base_par <- add_opt(base_par, "no_quality_control")
  base_par <- c(base_par, "OPTION weightedG w")
  blup_par <- add_opt(base_par, "saveGInverse")                                    # blup: build+save weighted G-inverse
  blup_par <- blup_par[!grepl("snp_p_value", blup_par, fixed = TRUE)]

  postgs_par <- add_opt(base_par, "readGInverse")                                  # postGS: reuse the G-inverse
  postgs_par <- postgs_par[!grepl("OPTION[[:space:]]+missing", postgs_par, ignore.case = TRUE)]  # postGSf90 rejects OPTION missing
  postgs_par <- postgs_par[!grepl("snp_p_value", postgs_par, fixed = TRUE)]
  if(!is.null(windows_mbp))  postgs_par <- c(postgs_par, paste("OPTION windows_variance_mbp", windows_mbp))
  if(!is.null(windows_snp))  postgs_par <- c(postgs_par, paste("OPTION windows_variance", windows_snp))
  if(!is.null(which_weight)) {                                                     # explicit formula (GW-5)
    postgs_par <- postgs_par[!grepl("^\\s*OPTION\\s+which_weight", postgs_par, ignore.case = TRUE)]
    postgs_par <- c(postgs_par, paste("OPTION which_weight", which_weight))
  }
  writeLines(blup_par, "blup.par"); writeLines(postgs_par, "postgs.par")
  # p-values (GW-1): only in iteration 1, where G is unweighted, the model the chi-square(1) test of
  # Aguilar et al. (2019) is derived for. Later iterations weight G by SNP effects estimated from the
  # same data, so the statistic no longer has that null distribution (on simulated data with 10 QTL
  # their p-values were more conservative than iteration 1's: no QTL detected instead of 2).
  if(snp_pvalue) {
    writeLines(add_opt(blup_par, "snp_p_value"), "blup_pvalue.par")               # store MME-inverse elements
    writeLines(add_opt(postgs_par, "snp_p_value"), "postgs_pvalue.par")           # p-values from them
    if(iterations > 1)
      say("run_gwas: SNP p-values are computed in iteration 1 only (unweighted ssGBLUP); see ?run_gwas.")
  }

  ## 3. wssGBLUP iterations ---------------------------------------------------
  writeLines(as.character(rep(1, nsnp)), "w")                                      # iteration 1: equal weights (ssGBLUP)
  snp_sol_iters <- vector("list", iterations)
  wrote_windows <- logical(iterations)          # which iterations wrote a windows file in THIS call (PS-6)
  for(i in seq_len(iterations)){
    say(sprintf("run_gwas [iter %d/%d]: blupf90+ + postGSf90 ...", i, iterations))
    pv <- snp_pvalue && i == 1
    run_blup(path_2_execs, par_file = if(pv) "blup_pvalue.par" else "blup.par", verbose = verbose)
    pg <- run_postgs(path_2_execs, input_files_dir = output_files_dir, output_files_dir = output_files_dir,
                     par_file = if(pv) "postgs_pvalue.par" else "postgs.par", verbose = FALSE)
    if(!file.exists("snp_sol")) stop("postGSf90 did not produce 'snp_sol' at iteration ", i,
                                     ". Check run_postgs.log in ", output_files_dir)
    ss <- .read_snp_sol("snp_sol")                                                # header-tolerant: keeps weights numeric
    file.copy("snp_sol", sprintf("snp_sol_iter%d", i), overwrite = TRUE)
    if("windows_variance" %in% names(pg)) {   # written by this iteration, not left by an earlier call
      file.copy("windows_variance", sprintf("windows_variance_iter%d", i), overwrite = TRUE)
      wrote_windows[i] <- TRUE
    }
    snp_sol_iters[[i]] <- ss
    if(i < iterations) writeLines(as.character(.gwas_weights(ss, nsnp)), "w")      # new weights, one per SNP (GW-4)
  }

  ## return -------------------------------------------------------------------
  ri <- if(is.null(return_iteration)) iterations else return_iteration
  snp_sol <- snp_sol_iters[[ri]]                                                  # already named by .read_snp_sol()
  wv <- file.path(output_files_dir, sprintf("windows_variance_iter%d", ri))
  say("run_gwas: done. ", iterations, " iteration(s); returning iteration ", ri, " (",
      nrow(snp_sol), " SNPs).")
  invisible(list(snp_sol          = snp_sol,
                 snp_pvalues      = if(snp_pvalue) snp_sol_iters[[1]] else NULL,
                 windows_variance = if(wrote_windows[ri]) wv else NULL,
                 iterations       = iterations,
                 return_iteration = ri,
                 which_weight     = which_weight,
                 run_dir          = output_files_dir))
}

# SNP weights for the next wssGBLUP iteration: the weight column of snp_sol, which must hold one trait
# and one genomic effect and one row per SNP in the cleaned genotype file (review finding GW-4). With
# more than one trait or effect, all rows used to be written, so 'w' had more lines than SNPs.
#' @noRd
.gwas_weights <- function(ss, nsnp) {
  te <- unique(ss[, intersect(c("trait", "effect"), names(ss)), drop = FALSE])
  if (nrow(te) > 1)
    stop("snp_sol holds ", nrow(te), " trait/effect combinations; run_gwas() iterates SNP weights for one ",
         "trait and one genomic effect. Use iterations = 1, or a single-trait model.", call. = FALSE)
  w <- if ("weight" %in% names(ss)) ss$weight else ss[[7]]
  if (length(w) != nsnp || anyNA(w))
    stop("postGSf90 wrote ", length(w), " SNP weights for ", nsnp, " SNPs in the cleaned genotype file.",
         call. = FALSE)
  w
}

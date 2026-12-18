#' Run postGSf90
#'
#' This function runs postGSf90 to extract SNP effects after a genomic evaluation.
#'
#' postGSf90 is the genomic post-processor: within the single-step GBLUP framework it
#' back-solves the SNP effects from the GEBVs (ssGWAS), and can compute the variance
#' explained by SNP windows, SNP weights (for a weighted G) and, with the relevant
#' OPTIONs, p-values and Manhattan plots. It is run AFTER a genomic \code{\link{run_blup}}
#' in the same directory, so the \code{solutions} file, the cleaned genotypes and the
#' genomic setup from \code{\link{run_pregs}} are available. The parameter file should
#' carry a \code{map_file} (for SNP positions / Manhattan plots) and the desired
#' postGSf90 OPTIONs (e.g. \code{windows_variance}, \code{Manhattan_plot}).
#'
#' postGSf90 writes its results into \code{input_files_dir}. The function compares that
#' folder before and after the run and returns (and moves to \code{output_files_dir}) every
#' file the run wrote, whatever its name: \code{snp_sol}, \code{windows_variance},
#' \code{windows_segments}, \code{chrsnp_pval}, the plot scripts, and so on. Outputs of an
#' earlier postGSf90 run that this run did not rewrite are not returned. Nothing is deleted:
#' when the results stay in \code{input_files_dir} (the default), such files remain there, and
#' with \code{verbose = TRUE} a message names them. To keep runs apart, give each run its
#' own \code{output_files_dir}.
#'
#' @param path_2_execs path to a folder that holds the postGSf90 executable. This field should be in quotes "".
#' @param input_files_dir directory with renf90.par, the solutions file and the genomic files. Defaults to ".".
#' @param output_files_dir directory to store the results. Defaults to \code{input_files_dir}.
#'   A different folder is created if it does not exist. If it already holds the results of
#'   an earlier run (\code{run_postgs.log} or \code{snp_sol}), this run's results go to a
#'   new folder named \code{<output_files_dir>_<YYYYmmdd-HHMMSS>} instead, and a message
#'   says so; the returned paths point to it.
#' @param par_file name of the parameter file to run (may be a postGSf90-specific par
#'   with map_file and the postGS OPTIONs). Defaults to "renf90.par".
#' @param verbose logical; if TRUE prints the command and the log.
#'
#' @return (invisibly) a named character vector of the files this run wrote (including
#'   \code{run_postgs.log}), e.g. \code{snp_sol}, \code{windows_variance},
#'   \code{windows_segments}, \code{snp_pred} and any Manhattan-plot files. Names are the
#'   file names; values are the full paths.
#' @examples
#' \dontrun{
#' run_postgs(path_2_execs    = "/path/to/bf90_execs/",
#'            input_files_dir = "renumbered")
#' # one folder per run: windows of 10 SNPs
#' run_postgs(path_2_execs     = "/path/to/bf90_execs/",
#'            input_files_dir  = "renumbered",
#'            par_file         = "renf90_win10.par",
#'            output_files_dir = "postgs_win10")
#' }
#'
#' @export
run_postgs <- function(path_2_execs,
                       input_files_dir = ".",
                       output_files_dir = input_files_dir,
                       par_file = "renf90.par",
                       verbose = TRUE) {

  path_2_execs <- normalizePath(path_2_execs)
  cur_dir <- getwd()
  on.exit(setwd(cur_dir), add = TRUE)   # restore working dir even on error

  # OS-specific executable name
  postgs <- if (.Platform$OS.type == "windows") "postGSf90.exe" else "postGSf90"
  postgs_exec <- file.path(path_2_execs, postgs)
  if (!file.exists(postgs_exec)) stop("Executable not found at: ", postgs_exec)
  if (!file.exists(file.path(input_files_dir, par_file)))
    stop("Parameter file not found: ", file.path(input_files_dir, par_file))
  if (!file.exists(file.path(input_files_dir, "solutions")))                # an error, not a warning (PS-2)
    stop("No 'solutions' file in ", input_files_dir,
         "; postGSf90 needs the solutions from a prior genomic run_blup() in the same folder.")

  input_files_dir  <- normalizePath(input_files_dir)
  output_files_dir <- .result_dir(output_files_dir, input_files_dir, c("run_postgs.log", "snp_sol"), "run_postgs")

  # postGSf90 reads the parameter-file name from standard input; stop if it fails or does not write a
  # new 'snp_sol' (review findings U-1, PS-1; also stops run_gwas() reusing an earlier iteration, GW-3)
  if(verbose) cat("Running", postgs_exec, "with parameter file", par_file, "\n")
  setwd(input_files_dir)
  written <- .run_bf90(postgs_exec, stdin_lines = par_file, logfile = "run_postgs.log", expect = "snp_sol")

  # Results: every file this run wrote, whatever its name (windows_segments, chrsnp_pval, plot
  # scripts, ...). Outputs of an earlier run that this one did not rewrite are neither returned nor
  # moved (review findings PS-5, PS-6); in the run folder they stay where they are, so say which.
  if(verbose && identical(output_files_dir, input_files_dir)) {
    earlier <- setdiff(.postgs_outputs("."), written)
    if(length(earlier))
      message("run_postgs(): ", paste(earlier, collapse = ", "), " in ", input_files_dir,
              " are from an earlier postGSf90 run, not this one; use a separate output_files_dir to keep runs apart.")
  }
  paths <- .move_results(written, input_files_dir, output_files_dir)

  if(verbose){
    logp <- file.path(output_files_dir, "run_postgs.log")
    if(file.exists(logp)){ cat("Log file content:\n"); cat(readLines(logp), sep = "\n") }
  }
  invisible(paths)
}

# postGSf90 output files present in 'dir' (names it writes with its OPTIONs; used only to tell the
# user which files in the run folder come from an earlier run).
#' @noRd
.postgs_outputs <- function(dir = ".") {
  known <- c("snp_sol", "chrsnp", "chrsnpvar", "chrsnp_pval", "windows_variance", "windows_segment",
             "windows_segments", "snp_pred", "snp_var")          # not sum2pq: preGSf90 writes it too
  f <- list.files(dir)
  f[f %in% known | grepl("^[SVP]ft[0-9]+e[0-9]+\\.(R|gnuplot)$", f) | grepl("^snp_var_", f)]
}

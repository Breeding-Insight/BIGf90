#' Run blupf90+
#'
#' This function runs blupf90+ using a pre-processed parameter file called renf90.par.
#'
#' This function runs blupf90+ in \code{input_files_dir} on a parameter file (renf90.par by
#' default, as written by \code{\link{run_renum}}). A log file called run_blup.log is also produced.
#' The outputs blupf90+ writes in this run (solutions, the log, and with genomic or REML options
#' files such as GimA22i, sum2pq or airemlf90.log) are moved to \code{output_files_dir} when it
#' differs from \code{input_files_dir}.
#'
#' @param path_2_execs path to a folder that holds the blupf90+ executable. This field should be in quotes "".
#' @param par_file name of the parameter file to run, in \code{input_files_dir}. Defaults to "renf90.par".
#' @param input_files_dir folder with the renumbered files (renf90.par, renf90.dat, ...), where
#'   blupf90+ runs. Defaults to the current folder.
#' @param output_files_dir folder for the outputs. Defaults to \code{input_files_dir}.
#'   A different folder is created if it does not exist. If it already holds the results of
#'   an earlier run (\code{run_blup.log} or \code{solutions}), this run's results go to a
#'   new folder named \code{<output_files_dir>_<YYYYmmdd-HHMMSS>} instead, and a message
#'   says so; the returned paths point to it.
#' @param verbose logical; if TRUE (default) prints the log.
#'
#' @return (invisibly) a named character vector of the output files written in this run (names
#'   are file names, values full paths), as returned by the other wrappers. The solutions file
#'   is \code{"solutions"}.
#' @examples
#' \dontrun{
#' run_blup(path_2_execs = "/path/to/bf90_execs/")
#' out <- run_blup("/path/to/bf90_execs/", input_files_dir = "renumbered")
#' out["solutions"]
#' }
#'
#' @export
run_blup <- function(path_2_execs, par_file = "renf90.par", input_files_dir = ".",
                     output_files_dir = input_files_dir, verbose = TRUE) {
  #Assign .exe or not based on OS
  if (.Platform$OS.type == "unix") {
    blup = "blupf90+"
  } else if (.Platform$OS.type == "windows") {
    blup = "blupf90+.exe"
  }

  # Check if executable exists
  blup_exec <- file.path(path_2_execs, blup)
  if (!file.exists(blup_exec)) {
    stop("Executable not found at: ", blup_exec)
  }
  blup_exec <- normalizePath(blup_exec)                      # still valid after moving into input_files_dir
  input_files_dir  <- .check_dir(input_files_dir, "input_files_dir")
  if (!file.exists(file.path(input_files_dir, par_file))) {
    stop("Parameter file not found: ", file.path(input_files_dir, par_file))
  }
  output_files_dir <- .result_dir(output_files_dir, input_files_dir, c("run_blup.log", "solutions"), "run_blup")

  cur_dir <- getwd()
  on.exit(setwd(cur_dir), add = TRUE)
  setwd(input_files_dir)

  # Run blupf90+; stop if it fails or does not write a new 'solutions' file (review findings U-1, RB-1)
  written <- .run_bf90(blup_exec, args = shQuote(par_file), logfile = "run_blup.log", expect = "solutions")

  # Outputs of this run (PK-5, PS-6): solutions and log, plus what genomic / REML options write
  candidates <- c("solutions", "run_blup.log", "airemlf90.log", "remlf90.log", "blupf90.log",
                  "sum2pq", "freqdata.count", "freqdata.count.after.clean", "Gen_call_rate",
                  "Gen_conflicts", "Gen_conflicts_all", "GimA22i", "Gi", "fspak90.ord", "fort.99")
  produced <- intersect(candidates, written)
  paths <- .move_results(produced, input_files_dir, output_files_dir)

  # Capture and print the log file content
  if (verbose) {
    logp <- file.path(output_files_dir, "run_blup.log")
    if (file.exists(logp)) {
      cat("Log file content:\n")
      cat(readLines(logp), sep = "\n")
    } else {
      cat("Log file not created.\n")
    }
  }
  invisible(paths)
}

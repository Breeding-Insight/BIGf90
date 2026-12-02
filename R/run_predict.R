#' Run predictf90
#'
#' This function runs predictf90.
#'
#' This function runs predictf90 in \code{input_files_dir} (the current folder by default), on renf90.par and the solutions of
#' \code{\link{run_blup}}, to calculate adjusted phenotypes. Run \code{\link{run_renum}} and
#' \code{\link{run_blup}} first. predictf90 writes \code{yhat_residual}: one line per record
#' with the animal ID, the adjusted phenotype y* per trait, the predicted value and the
#' residual. y* is the phenotype minus every effect that is not listed in predictf90's
#' \code{OPTION include_effects}. renumf90 does not write that option, so this function adds
#' it (argument \code{include_effects}) to a copy of renf90.par, \code{renf90_predict.par},
#' and runs predictf90 on the copy; renf90.par itself is not changed. A log file called
#' run_predict.log is also produced.
#'
#' @param path_2_execs path to a folder that holds the predictf90 executable. This field should be in quotes "".
#' @param input_files_dir folder with renf90.par, renf90.dat and the solutions, where predictf90
#'   runs. Defaults to the current folder.
#' @param output_files_dir folder for yhat_residual and the log. Defaults to \code{input_files_dir}.
#' @param verbose logical; if TRUE (default) prints the log.
#' @param include_effects effects kept in y*. "random" (default) keeps every random effect
#'   listed under a RANDOM_GROUP in renf90.par (animal, permanent environment, maternal, ...),
#'   so y* is the phenotype corrected for the fixed effects only, as used by
#'   \code{\link{run_cva}}. A vector of effect numbers keeps exactly those effects. NULL adds
#'   nothing and runs predictf90 on renf90.par as it is. When renf90.par already has an
#'   \code{OPTION include_effects} line and this argument is not given, that line is used.
#'
#' @return (invisibly) a named character vector of the output files written in this run
#'   (yhat_residual, run_predict.log and renf90_predict.par; names are file names, values full
#'   paths), as returned by the other wrappers. Its attribute \code{"include_effects"} holds the
#'   effect numbers kept in y* (NULL when \code{include_effects = NULL}).
#' @references predictf90 readme: https://nce.ads.uga.edu/wiki/doku.php?id=readme.predictf90
#' @examples
#' \dontrun{
#' run_predict(path_2_execs = "/path/to/bf90_execs/")                         # y* corrected for fixed effects
#' run_predict(path_2_execs = "/path/to/bf90_execs/", include_effects = 2)    # keep only effect 2
#' }
#'
#' @export
run_predict <- function(path_2_execs, include_effects = "random", input_files_dir = ".",
                        output_files_dir = input_files_dir, verbose = TRUE) {

  #Assign .exe or not based on OS
  if (.Platform$OS.type == "unix") {
    predict = "predictf90"
  } else if (.Platform$OS.type == "windows") {
    predict = "predictf90.exe"
  }

  # Check if executable exists
  predict_exec <- file.path(path_2_execs, predict)
  if (!file.exists(predict_exec)) {
    stop("Executable not found at: ", predict_exec)
  }
  predict_exec <- normalizePath(predict_exec)                # still valid after moving into input_files_dir
  input_files_dir  <- .check_dir(input_files_dir, "input_files_dir")
  output_files_dir <- .check_dir(output_files_dir, "output_files_dir")
  if (!file.exists(file.path(input_files_dir, "renf90.par"))) {
    stop("Parameter file not found: ", file.path(input_files_dir, "renf90.par"))
  }
  cur_dir <- getwd()
  on.exit(setwd(cur_dir), add = TRUE)
  setwd(input_files_dir)

  # Effects kept in y* (RP-1): predictf90 only adjusts the phenotype as intended with OPTION include_effects,
  # which renumf90 never writes. It goes into a copy of renf90.par so the renumbered file stays as it is.
  par      <- readLines("renf90.par")
  has_opt  <- grepl("^\\s*OPTION\\s+include_effects", par)
  par_file <- "renf90.par"
  kept     <- NULL
  if (any(has_opt) && missing(include_effects)) {
    kept <- suppressWarnings(as.integer(strsplit(trimws(sub(".*include_effects", "", par[has_opt][1])), "\\s+")[[1]]))
    message("run_predict: using the OPTION include_effects already in renf90.par (", paste(kept, collapse = " "), ").")
  } else if (!is.null(include_effects)) {
    kept <- if (identical(include_effects, "random")) .par_random_effects(par) else as.integer(include_effects)
    if (!length(kept) || anyNA(kept))
      stop("No effects to keep: renf90.par has no RANDOM_GROUP, or 'include_effects' is not a vector of effect numbers.")
    writeLines(c(par[!has_opt], paste("OPTION include_effects", paste(kept, collapse = " "))), "renf90_predict.par")
    par_file <- "renf90_predict.par"
    message("run_predict: y* keeps effect(s) ", paste(kept, collapse = " "),
            " (OPTION include_effects in renf90_predict.par); all other effects are subtracted.")
  }

  # Run predictf90; stop if it fails or does not write a new 'yhat_residual' (review finding U-1)
  .run_bf90(predict_exec, args = par_file, logfile = "run_predict.log",
            expect = "yhat_residual")
  produced <- c("yhat_residual", "run_predict.log",
                if (par_file != "renf90.par") par_file)       # the copy this call wrote
  if (output_files_dir != input_files_dir)
    .move_file(produced, file.path(output_files_dir, produced))

  # Capture and print the log file content
  if (verbose) {
    logp <- file.path(output_files_dir, "run_predict.log")
    if (file.exists(logp)) {
      cat("Log file content:\n")
      cat(readLines(logp), sep = "\n")
    } else {
      cat("Log file not created.\n")
    }
  }
  out <- .out_paths(output_files_dir, produced)
  attr(out, "include_effects") <- kept
  invisible(out)
}

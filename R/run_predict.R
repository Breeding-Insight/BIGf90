#' Run predictf90
#'
#' This function runs predict90.
#'
#' This function runs predictf90 using a pre-processed parameter file called renf90.par to calculate adjusted phenotypes.
#' predictf90 needs OPTION include_effects (BLUPF90 manual): y_star is the phenotype adjusted for every effect not in
#' the list and y_hat is the sum of the listed effects. The function writes renf90_predict.par (renf90.par plus that
#' OPTION) and runs predictf90 on it.
#' This function is written to use a renf90.par file and a solutions file. Therefore run_renum and run_blup should be ran before using this function.
#' The output files are be the standard output files produced by predictf90. A log file called run_predict.log is also produced.
#'
#' @param path_2_execs path to a folder that holds the predictf90 executable. This field should be in quotes "".
#' @param input_files_dir directory with renf90.par and the solutions file from run_blup. predictf90 runs in this
#'   directory and writes its outputs there.
#' @param include_effects effect number(s) written as OPTION include_effects, usually the animal effect (e.g. 3).
#'   NULL uses the OPTION include_effects already in renf90.par.
#' @param verbose logical; if TRUE prints the log file content.
#'
#' @return No return value, called for side effects: runs predictf90, producing the yhat_residual file (adjusted phenotypes and residuals) and the run_predict.log log file in \code{input_files_dir}.
#' @examples
#' \dontrun{
#' run_predict(path_2_execs = "/path/to/bf90_execs/",
#'             input_files_dir = "renumbered",
#'             include_effects = 3)
#' }
#'
#' @export
run_predict <- function(path_2_execs, input_files_dir, include_effects = NULL, verbose = TRUE) {

  #Assign .exe or not based on OS
  if (.Platform$OS.type == "unix") {
    predict = "predictf90"
  } else if (.Platform$OS.type == "windows") {
    predict = "predictf90.exe"
  }

  # Check if executable exists
  if (!file.exists(file.path(path_2_execs, predict))) {
    stop("Executable not found at: ", file.path(path_2_execs, predict))
  }
  if (!dir.exists(input_files_dir)) {
    stop("Directory ", input_files_dir, " does not exist.")
  }
  if (!file.exists(file.path(input_files_dir, "renf90.par"))) {
    stop("Parameter file not found: ", file.path(input_files_dir, "renf90.par"))
  }
  path_2_execs    <- normalizePath(path_2_execs)
  input_files_dir <- normalizePath(input_files_dir)

  cur_dir <- getwd()
  on.exit(setwd(cur_dir), add = TRUE)   # restore working dir even on error
  setwd(input_files_dir)

  # predictf90 needs OPTION include_effects: write it to a copy of renf90.par
  predict_par <- readLines("renf90.par")
  has_opt <- grepl("^[[:space:]]*OPTION[[:space:]]+include_effects", predict_par)
  if (!is.null(include_effects)) {
    predict_par <- c(predict_par[!has_opt], paste("OPTION include_effects", paste(include_effects, collapse = " ")))
  } else if (!any(has_opt)) {
    stop("predictf90 needs OPTION include_effects: set include_effects (usually the animal effect number) ",
         "or add the OPTION to renf90.par.")
  }
  writeLines(predict_par, "renf90_predict.par")

  # Construct the command
  command_predict <- paste0(file.path(path_2_execs, predict), " renf90_predict.par")

  # Run the command and log the output
  output <- execute_command(command = command_predict, logfile = "run_predict.log", outputs = "yhat_residual")

  # Capture and print the log file content
  if (verbose) {
    if (file.exists("run_predict.log")) {
      cat("Log file content:\n")
      cat(readLines("run_predict.log"), sep = "\n")
    } else {
      cat("Log file not created.\n")
    }
  }

  invisible(NULL)
}

#' Run predictf90
#'
#' This function runs predict90.
#'
#' This function runs predictf90 using a pre-processed parameter file called renf90.par to calculate adjusted phenotypes.
#' This function is written to use a renf90.par file and a solutions file. Therefore run_renum and run_blup should be ran before using this function.
#' The output files are be the standard output files produced by predictf90. A log file called run_predict.log is also produced.
#'
#' @param path_2_execs path to a folder that holds the renumf90 executable. This field should be in quotes "".
#'
#' @return No return value, called for side effects: runs predictf90, producing the yhat_residual file (adjusted phenotypes and residuals) and the run_predict.log log file.
#' @examples
#' \dontrun{
#' run_predict(path_2_execs = "/path/to/bf90_execs/")
#' }
#'
#' @export
run_predict <- function(path_2_execs) {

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
  if (!file.exists("renf90.par")) {
    stop("Parameter file not found: renf90.par")
  }

  # Run predictf90; stop if it fails or does not write a new 'yhat_residual' (review finding U-1)
  .run_bf90(file.path(path_2_execs, predict), args = "renf90.par", logfile = "run_predict.log",
            expect = "yhat_residual")

  # Capture and print the log file content
  if (file.exists("run_predict.log")) {
    cat("Log file content:\n")
    cat(readLines("run_predict.log"), sep = "\n")
  } else {
    cat("Log file not created.\n")
  }
}

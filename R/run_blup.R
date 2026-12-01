#' Run blupf90+
#'
#' This function runs blupf90+ using a pre-processed parameter file called renf90.par.
#'
#' This function runs blupf90+ using a parameter file named renf90.par.
#' Since this function depends only on the renf90.par parameter file, the only inputs needed from the user are a path where the blupf90+ executable is located and the directory that holds renf90.par. A log file called run_blup.log is also produced.
#'
#' @param path_2_execs path to a folder that holds the blupf90+ executable. This field should be in quotes "".
#' @param input_files_dir directory with the parameter file and the renumbered files produced by run_renum. blupf90+ runs in this directory and writes its outputs there.
#' @param par_file name of the parameter file in \code{input_files_dir} to run. Defaults to "renf90.par".
#' @param verbose logical; if TRUE prints the log file content.
#'
#' @return No return value, called for side effects: runs blupf90+ using the parameter file, producing the solutions file and the run_blup.log log file in \code{input_files_dir}.
#' @examples
#' \dontrun{
#' run_blup(path_2_execs = "/path/to/bf90_execs/",
#'          input_files_dir = "renumbered")
#' }
#'
#' @export
run_blup <- function(path_2_execs, input_files_dir, par_file = "renf90.par", verbose = TRUE) {
  #Assign .exe or not based on OS
  if (.Platform$OS.type == "unix") {
    blup = "blupf90+"
  } else if (.Platform$OS.type == "windows") {
    blup = "blupf90+.exe"
  }

  # Check if executable exists
  if (!file.exists(file.path(path_2_execs, blup))) {
    stop("Executable not found at: ", file.path(path_2_execs, blup))
  }
  if (!dir.exists(input_files_dir)) {
    stop("Directory ", input_files_dir, " does not exist.")
  }
  if (!file.exists(file.path(input_files_dir, par_file))) {
    stop("Parameter file not found: ", file.path(input_files_dir, par_file))
  }
  path_2_execs    <- normalizePath(path_2_execs)
  input_files_dir <- normalizePath(input_files_dir)

  cur_dir <- getwd()
  on.exit(setwd(cur_dir), add = TRUE)   # restore working dir even on error
  setwd(input_files_dir)

  # Run the command (stops if blupf90+ fails or writes no new solutions)
  output <- execute_command(command = paste0(file.path(path_2_execs, blup), " ", par_file), logfile = "run_blup.log",
                            outputs = "solutions")

  # Capture and print the log file content
  if (verbose) {
    if (file.exists("run_blup.log")) {
      cat("Log file content:\n")
      cat(readLines("run_blup.log"), sep = "\n")
    } else {
      cat("Log file not created.\n")
    }
  }

  invisible(NULL)
}

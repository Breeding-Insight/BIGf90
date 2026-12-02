#' Clean ebvs
#'
#' This function formats BLUP solutions.
#'
#' This function cleans and formats the raw solutions file produced by blupf90+ (or gibbsf90+) by keeping the
#' solutions of the random (animal) effect (the ebvs) and matching the renumf90-processed ID back to the
#' original ID for each individual. For a single-trait model it writes two columns, ID and EBV. For a
#' multi-trait model (\code{multivariate} > 1) it keeps the trait dimension and writes one EBV column per
#' trait (ID, EBV_1, EBV_2, ...).
#'
#' Original IDs come from the animal's renumbered pedigree (renaddXX.ped, named under FILE in the animal's
#' RANDOM_GROUP of renf90.par; column 1 renumbered ID, column 10 original ID), so renf90.inb is not
#' required; it is used for the IDs only when no renumbered pedigree is found.
#'
#' When the solutions file has standard errors (blupf90+ with \code{OPTION sol se}, or the posterior SD in
#' gibbsf90+'s final_solutions), SE and reliability columns are added. Reliability is
#' \eqn{1 - SE^2 / ((1 + F) \sigma^2_a)}, truncated to the range 0 to 1, where F is the animal's inbreeding from
#' renf90.inb (0 when that file is missing) and \eqn{\sigma^2_a} the additive variance of the trait: from
#' \code{sigma_a} when given, otherwise the value in renf90.par. renf90.par holds the variances the
#' solutions were computed with in a BLUP run with fixed variances; if the variances were estimated in the
#' same run (e.g. AI-REML in blupf90+), pass the estimate as \code{sigma_a}.
#'
#' @param animal_effect the effect number of the animal effect (the number used under RANDOM_GROUP in
#'   renf90.par, not a data-file column). Called \code{random_effect_col} before 1.1.0.
#' @param solutions_output_name name for the output file, written in \code{output_files_dir} (an absolute
#'   path is used as is). This field should be in quotes "".
#' @param multivariate number of traits in the model. Default 1 gives the single-trait output (ID, EBV). A value
#'   greater than 1 keeps every trait and writes one EBV column per trait (ID, EBV_1, ...); it is also checked
#'   against the number of traits actually present in the solutions file.
#' @param trait_names optional character vector of names for the per-trait EBV columns (multi-trait only),
#'   in trait order. Defaults to EBV_1, EBV_2, ...
#' @param sigma_a optional additive variance(s) for reliabilities, one per trait. NULL takes them from
#'   renf90.par.
#' @param input_files_dir folder with the solutions file, renf90.par and the renumbered pedigree (and
#'   renf90.inb). Defaults to the current folder.
#' @param output_files_dir folder for the output file. Defaults to \code{input_files_dir}.
#' @param solutions_file name of the solutions file in \code{input_files_dir}. Defaults to "solutions"
#'   (blupf90+); use "final_solutions" for gibbsf90+ with OPTION solution mean.
#' @param random_effect_col deprecated name of \code{animal_effect}; still accepted with a warning, and
#'   removed in BIGf90 2.0.0.
#' @return (invisibly) the data frame written: ID and EBV(s), plus SE and REL columns (SE_<trait>, REL_<trait>
#'   for multi-trait) when the solutions have standard errors. Its attribute \code{"file"} is the path of the
#'   space-separated output file.
#' @references Reliability from prediction error variance: Henderson CR (1975) Biometrics 31:423-447.
#' @import dplyr
#' @examples
#' \dontrun{
#' clean_ebvs(3, "my_clean_ebvs")                    # single trait -> ID, EBV (+ SE, REL with OPTION sol se)
#' clean_ebvs(3, "my_clean_ebvs", multivariate = 3)  # 3 traits    -> ID, EBV_1, EBV_2, EBV_3
#' e <- clean_ebvs(animal_effect = 3, "ebvs.txt", input_files_dir = "renumbered",
#'                 output_files_dir = "results")
#' attr(e, "file")
#' }
#'
#' @export
clean_ebvs <- function(animal_effect, solutions_output_name, multivariate = 1, trait_names = NULL,
                       sigma_a = NULL, input_files_dir = ".", output_files_dir = input_files_dir,
                       solutions_file = "solutions", random_effect_col = NULL) {

  if (!is.null(random_effect_col)) {                         # 1.0 name (PK-5)
    if (!missing(animal_effect)) {
      # clean_ebvs(random_effect_col = 3, "out.txt"): the file name lands in animal_effect
      if (missing(solutions_output_name) && is.character(animal_effect)) solutions_output_name <- animal_effect
      else stop("Give 'animal_effect' only; 'random_effect_col' is its deprecated name.")
    }
    animal_effect <- .deprecated_arg(random_effect_col, "random_effect_col", fun = "clean_ebvs")
  }
  if (missing(animal_effect)) stop("Provide the effect number of the animal effect in 'animal_effect'.")
  if (missing(solutions_output_name)) stop("Provide the output file name in 'solutions_output_name'.")
  input_files_dir  <- .check_dir(input_files_dir, "input_files_dir")
  output_files_dir <- .check_dir(output_files_dir, "output_files_dir")
  sol_path <- file.path(input_files_dir, solutions_file)
  out_path <- if (grepl("^(/|~|[A-Za-z]:|\\\\)", solutions_output_name)) path.expand(solutions_output_name)
              else file.path(output_files_dir, solutions_output_name)

  # Check if necessary files exist
  if (!file.exists(sol_path)) {
    stop("Solutions file not found: ", sol_path)
  }

  # Read in the solutions file positionally (skip the header line): 1 trait, 2 effect, 3 level (renumbered id),
  # 4 solution, 5 standard error when present (OPTION sol se; posterior SD in gibbsf90+'s final_solutions).
  sols <- tryCatch({
    s <- utils::read.table(sol_path, header = FALSE, skip = 1)
    colnames(s)[1:4] <- c("trait", "effect", "level", "solution")
    if (ncol(s) >= 5) colnames(s)[5] <- "se"
    s[s$effect == animal_effect, intersect(c("trait", "level", "solution", "se"), colnames(s)), drop = FALSE]
  }, error = function(e) {
    stop("Error reading solutions file: ", e$message)
  })
  if (nrow(sols) == 0) stop("No solutions found for effect ", animal_effect, " in ", sol_path,
                            ". Check animal_effect against RANDOM_GROUP in renf90.par.")

  # Renumbered level -> original ID (and inbreeding F) from the renumbered pedigree; renf90.inb as fallback (CE-1)
  ids <- .renum_id_map(animal_effect, dir = input_files_dir)
  traits <- base::sort(base::unique(sols$trait))

  # Reliability = 1 - SE^2 / ((1 + F) sigma2_a) when the solutions carry standard errors (CE-3)
  has_se <- "se" %in% colnames(sols)
  if (has_se) {
    if (is.null(sigma_a)) {
      sigma_a <- tryCatch({
        vc <- .read_par_vc(readLines(file.path(input_files_dir, "renf90.par")))
        vapply(traits, function(t) {
          i <- which(vc$desc$eff1 == animal_effect & vc$desc$eff2 == animal_effect &
                     vc$desc$trt1 == t & vc$desc$trt2 == t)
          if (length(i)) vc$values[1, i[1]] else NA_real_
        }, numeric(1))
      }, error = function(e) rep(NA_real_, length(traits)))
      src <- "renf90.par"
    } else src <- "sigma_a"
    if (length(sigma_a) == 1 && length(traits) > 1) sigma_a <- rep(sigma_a, length(traits))
    if (length(sigma_a) != length(traits)) stop("'sigma_a' needs one value per trait (", length(traits), ").")
    if (anyNA(sigma_a)) message("clean_ebvs: no additive variance found in renf90.par; REL set to NA (give sigma_a).")
    else message("clean_ebvs: reliability = 1 - SE^2 / ((1 + F) sigma2_a), sigma2_a = ",
                 paste(signif(sigma_a, 4), collapse = ", "), " (from ", src, ")",
                 if (all(is.na(ids$F))) "; renf90.inb not found, so F = 0" else "", ".")
    f <- ids$F; f[is.na(f)] <- 0
  }
  per_trait <- function(k) {
    s <- sols[sols$trait == traits[k], , drop = FALSE]
    m <- match(ids$level, s$level)
    out <- data.frame(EBV = s$solution[m])
    if (has_se) {
      out$SE  <- s$se[m]
      out$REL <- pmin(1, pmax(0, 1 - out$SE^2 / ((1 + f) * sigma_a[k])))
    }
    out
  }

  # Join ids and solutions
  final_output <- tryCatch({
    if (multivariate == 1) {                                           # single trait -> ID + EBV (+ SE, REL)
      base::cbind(ids["ID"], per_trait(1))
    } else {                                                           # multi-trait -> ID + EBV (+ SE, REL) per trait
      if (length(traits) != multivariate)
        warning("multivariate = ", multivariate, " but ", length(traits), " trait(s) found in the solutions file.")
      if (is.null(trait_names)) trait_names <- base::paste0("EBV_", traits)
      sfx <- sub("^EBV_", "", trait_names)
      out <- ids["ID"]
      for (k in base::seq_along(traits)) {
        e <- per_trait(k)
        names(e) <- c(trait_names[k], if (has_se) paste0(c("SE_", "REL_"), sfx[k]))
        out <- base::cbind(out, e)
      }
      out
    }
  }, error = function(e) {
    stop("Error joining IDs and solutions: ", e$message)
  })

  # Write output
  tryCatch({
    utils::write.table(final_output, out_path, row.names = FALSE, quote = FALSE)
    message("clean_ebvs: wrote ", out_path)
  }, error = function(e) {
    stop("Error writing output file: ", e$message)
  })

  attr(final_output, "file") <- normalizePath(out_path)
  invisible(final_output)
}

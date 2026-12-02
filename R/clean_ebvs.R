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
#' \eqn{1 - SE^2 / ((1 + F) \sigma^2_a)}, truncated to [0, 1], where F is the animal's inbreeding from
#' renf90.inb (0 when that file is missing) and \eqn{\sigma^2_a} the additive variance of the trait: from
#' \code{sigma_a} when given, otherwise the value in renf90.par. renf90.par holds the variances the
#' solutions were computed with in a BLUP run with fixed variances; if the variances were estimated in the
#' same run (e.g. AI-REML in blupf90+), pass the estimate as \code{sigma_a}.
#'
#' @param random_effect_col the effect number of the animal effect (the number used under RANDOM_GROUP in
#'   renf90.par, not a data-file column).
#' @param solutions_output_name name for the output file.  This field should be in quotes "".
#' @param multivariate number of traits in the model. Default 1 gives the single-trait output (ID, EBV). A value
#'   greater than 1 keeps every trait and writes one EBV column per trait (ID, EBV_1, ...); it is also checked
#'   against the number of traits actually present in the solutions file.
#' @param trait_names optional character vector of names for the per-trait EBV columns (multi-trait only),
#'   in trait order. Defaults to EBV_1, EBV_2, ...
#' @param sigma_a optional additive variance(s) for reliabilities, one per trait. NULL takes them from
#'   renf90.par.
#' @return (invisibly) the data frame written: ID and EBV(s), plus SE and REL columns (SE_<trait>, REL_<trait>
#'   for multi-trait) when the solutions have standard errors. The file is space-separated.
#' @references Reliability from prediction error variance: Henderson CR (1975) Biometrics 31:423-447.
#' @import dplyr
#' @examples
#' \dontrun{
#' clean_ebvs(3, "my_clean_ebvs")                    # single trait -> ID, EBV (+ SE, REL with OPTION sol se)
#' clean_ebvs(3, "my_clean_ebvs", multivariate = 3)  # 3 traits    -> ID, EBV_1, EBV_2, EBV_3
#' }
#'
#' @export
clean_ebvs <- function(random_effect_col, solutions_output_name, multivariate = 1, trait_names = NULL,
                       sigma_a = NULL) {

  # Check if necessary files exist
  if (!file.exists("solutions")) {
    stop("Solutions file not found: solutions")
  }

  # Read in the solutions file positionally (skip the header line): 1 trait, 2 effect, 3 level (renumbered id),
  # 4 solution, 5 standard error when present (OPTION sol se; posterior SD in gibbsf90+'s final_solutions).
  sols <- tryCatch({
    s <- utils::read.table("solutions", header = FALSE, skip = 1)
    colnames(s)[1:4] <- c("trait", "effect", "level", "solution")
    if (ncol(s) >= 5) colnames(s)[5] <- "se"
    s[s$effect == random_effect_col, intersect(c("trait", "level", "solution", "se"), colnames(s)), drop = FALSE]
  }, error = function(e) {
    stop("Error reading solutions file: ", e$message)
  })
  if (nrow(sols) == 0) stop("No solutions found for effect ", random_effect_col,
                            ". Check random_effect_col against RANDOM_GROUP in renf90.par.")

  # Renumbered level -> original ID (and inbreeding F) from the renumbered pedigree; renf90.inb as fallback (CE-1)
  ids <- .renum_id_map(random_effect_col)
  traits <- base::sort(base::unique(sols$trait))

  # Reliability = 1 - SE^2 / ((1 + F) sigma2_a) when the solutions carry standard errors (CE-3)
  has_se <- "se" %in% colnames(sols)
  if (has_se) {
    if (is.null(sigma_a)) {
      sigma_a <- tryCatch({
        vc <- .read_par_vc(readLines("renf90.par"))
        vapply(traits, function(t) {
          i <- which(vc$desc$eff1 == random_effect_col & vc$desc$eff2 == random_effect_col &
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
    utils::write.table(final_output, solutions_output_name, row.names = FALSE, quote = FALSE)
    cat("Output written to:", solutions_output_name, "\n")
  }, error = function(e) {
    stop("Error writing output file: ", e$message)
  })

  invisible(final_output)
}

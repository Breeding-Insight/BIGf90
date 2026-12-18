#' Write a RENUMF90 parameter (.par) file
#'
#' This function writes the raw parameter (.par) file to be used with RENUMf90.
#'
#' This function assembles the raw parameter file that you feed to \code{\link{run_renum}}
#' , NOT the renf90.par file that RENUMF90 produces. 
#' It is built from the standard RENUMF90 blocks in order:
#' DATAFILE, TRAITS, FIELDS_PASSED TO OUTPUT, WEIGHT(S), RESIDUAL_VARIANCE, the EFFECT
#' blocks, the random-effect block, an optional SNP_FILE, an optional (CO)VARIANCES block
#' and any OPTION lines.
#'
#' Effects are supplied as a named list. Each list name is the effect's label, written as the
#' "#..." comment on its EFFECT line (a per-effect \code{comment} overrides it). Inside each
#' element give the data-file column with
#' \code{col} (\code{pos} is accepted as an alias), the \code{type} ("cross" or "cov") and, for
#' cross-classified effects, the \code{class} ("numer" or "alpha"). For multi-trait models \code{col}
#' may be a vector with one column per trait; a single value is repeated across traits (so two
#' traits give, e.g., \code{2 2 cross alpha}).
#'
#' Mark the random effect with \code{random}, giving its column number (e.g. \code{random = 1})
#' or its label. Because RENUMF90 requires RANDOM to directly follow its effect, the random effect
#' is always written last (it is moved to the end automatically, with a message, if you list it
#' earlier). RANDOM (with \code{random_type}) and an optional OPTIONAL line (e.g.
#' \code{optional = "pe"} for a permanent-environment / repeatability term) belong to that effect
#' block; they are followed by the separate pedigree block FILE / FILE_POS, then optional
#' SNP_FILE, PED_DEPTH and INBREEDING lines and the (CO)VARIANCES, (CO)VARIANCES_PE and
#' (CO)VARIANCES_MPE blocks. The order of OPTION lines is irrelevant to RENUMF90.
#'
#' Pedigree depth: unless \code{ped_depth} is given, nothing is written and RENUMF90 uses its
#' default, which keeps only 3 generations of ancestors above the animals with records (and
#' genotypes). Set \code{ped_depth = 0} to keep the whole pedigree.
#'
#' @param file path/name of the .par file to create. This field should be in quotes "".
#' @param datafile name of the data file written under DATAFILE. This field should be in quotes "".
#' @param traits column position(s) of the trait(s). For multi-trait give a vector, e.g. c(6, 7).
#' @param effects named list of effects, in model order. Each list name is the effect's label
#'   (written as "EFFECT #name"). Inside each
#'   element supply \code{col} (the effect's data-file column; \code{pos} is an alias, and a vector
#'   gives one column per trait), \code{type} ("cross"/"cov") and, for cross effects, \code{class}
#'   ("numer"/"alpha"). An optional \code{comment} overrides the "#..." label.
#' @param random which effect is the random effect, given as its column number (e.g.
#'   \code{random = 1}) or its label. Matching is by \code{col}, so the effect's "#..." label can
#'   be anything you like. This effect is written last (RENUMF90 requires RANDOM to follow it),
#'   with RANDOM immediately after it. Leave NULL for a fixed-effects-only model.
#' @param random_effect deprecated alias for \code{random} (name-based); use \code{random}.
#' @param pedigree_file pedigree file written under FILE. Required when a random effect is set.
#' @param pedigree_pos integer vector written under FILE_POS (animal, sire, dam, then two 0s).
#'   Defaults to c(1, 2, 3, 0, 0).
#' @param random_type keyword written under RANDOM. Defaults to "animal".
#' @param optional keyword(s) written under an OPTIONAL line after RANDOM (e.g. "pe" for a
#'   permanent-environment / repeatability term). NULL to omit.
#' @param residual_variance starting residual (co)variance written under RESIDUAL_VARIANCE. A
#'   scalar for one trait, or an n_traits x n_traits matrix for multi-trait (one row per line). It
#'   must be symmetric and positive definite. A covariance that starts at 0 might not be estimated by
#'   the BLUPF90 programs, so a 0 off the diagonal gives a warning (in any of the matrices).
#' @param covariances starting (co)variance for the random effect, written under (CO)VARIANCES.
#'   Scalar or square matrix (n_traits rows, or a multiple of it for correlated effects such as
#'   direct + maternal), symmetric and positive definite; a covariance of 0 gives a warning (see
#'   \code{residual_variance}). NULL to omit.
#' @param covariances_pe starting (co)variance of the permanent-environment effect, written under
#'   (CO)VARIANCES_PE (scalar, or an n_traits x n_traits matrix). Needs \code{optional} to include
#'   "pe". Without it RENUMF90 chooses the PE starting value itself, and in BLUP with fixed variances
#'   that value enters the EBVs, so a warning is given.
#' @param covariances_mpe as \code{covariances_pe}, for the maternal permanent-environment effect
#'   (\code{optional} including "mpe"), written under (CO)VARIANCES_MPE.
#' @param ped_depth number of generations of ancestors RENUMF90 keeps, written under PED_DEPTH.
#'   0 keeps the whole pedigree. NULL (default) writes nothing, so RENUMF90's default of 3
#'   generations applies.
#' @param inbreeding written under INBREEDING: TRUE or "pedigree" asks RENUMF90 to compute
#'   inbreeding from the pedigree (for the inbreeding-adjusted A-inverse); a file name supplies
#'   inbreeding coefficients. NULL (default) writes nothing; recent RENUMF90 versions compute
#'   inbreeding by default (they write renf90.inb).
#' @param snp_file genotype file written under SNP_FILE (inside the random-effect block, so
#'   \code{random} must be set). Leave NULL for a pedigree-only model.
#' @param missing_value value written as "OPTION missing <value>". Leave NULL to omit.
#' @param options character vector of extra OPTION lines given WITHOUT the leading "OPTION "
#'   (e.g. c("callrate 0.9", "cat 0 0")).
#' @param fields_passed column position(s) written under FIELDS_PASSED TO OUTPUT (NULL = blank).
#' @param weights column position written under WEIGHT(S) (NULL = blank).
#' @param overwrite logical; if FALSE (default) the function stops when \code{file} already exists.
#'
#' @return (invisibly) the character vector of lines written to \code{file}.
#' @examples
#' \dontrun{
#' # two-trait repeatability model: animal + permanent environment, genomic
#' write_par(file     = "act.par",
#'           datafile = "act_act_auc.csv",
#'           traits   = c(6, 7),
#'           residual_variance = matrix(c(1, 0.1, 0.1, 1), 2),   # non-zero covariance
#'           effects  = list(lact_group         = list(col = 2, class = "alpha"),
#'                           breed_group        = list(col = 3, class = "alpha"),
#'                           DIM_group          = list(col = 4, class = "alpha"),
#'                           contemporary_group = list(col = 5, class = "alpha"),
#'                           animal             = list(col = 1, class = "alpha")),
#'           random        = 1,          # the animal effect is column 1 (label can be anything)
#'           optional      = "pe",
#'           covariances_pe = matrix(c(0.2, 0.02, 0.02, 0.2), 2),  # PE starting (co)variances
#'           ped_depth     = 0,              # keep the whole pedigree
#'           pedigree_file = "ponderosa.ped",
#'           snp_file      = "ponderosa_bulls.geno",
#'           covariances   = matrix(c(1, 0.1, 0.1, 1), 2, 2),
#'           options       = "cat 0 0")
#' }
#'
#' @export
write_par <- function(file = NULL,
                      datafile = NULL,
                      traits = NULL,
                      effects = NULL,
                      random = NULL,
                      random_effect = NULL,
                      pedigree_file = NULL,
                      pedigree_pos = c(1, 2, 3, 0, 0),
                      random_type = "animal",
                      optional = NULL,
                      residual_variance = NULL,
                      covariances = NULL,
                      covariances_pe = NULL,
                      covariances_mpe = NULL,
                      ped_depth = NULL,
                      inbreeding = NULL,
                      snp_file = NULL,
                      missing_value = NULL,
                      options = NULL,
                      fields_passed = NULL,
                      weights = NULL,
                      overwrite = FALSE) {

  # Checks
  if(is.null(file))              stop("Define the output .par file name in 'file'.")
  if(is.null(datafile))          stop("Define the data file name in 'datafile'.")
  if(is.null(traits))            stop("Define the trait column position(s) in 'traits'.")
  if(is.null(residual_variance)) stop("Define a starting value in 'residual_variance'.")
  if(is.null(effects) || !is.list(effects) || length(effects) == 0)
    stop("'effects' must be a non-empty named list (see ?write_par).")
  if(is.null(names(effects)) || any(names(effects) == ""))
    stop("Every element of 'effects' must be named; the names are used as the effect labels.")
  rnd <- if(!is.null(random)) random else random_effect      # random effect: its col number or its label
  if(!is.null(rnd) && is.null(pedigree_file))
    stop("'pedigree_file' is required when a random effect is set (see 'random').")
  if(!overwrite && file.exists(file))
    stop(paste("File", file, "already exists. Set overwrite = TRUE to replace it."))

  n_traits <- length(traits)

  # Pedigree depth, inbreeding and permanent-environment starting values (WP-1, WP-3)
  if(!is.null(ped_depth) && (length(ped_depth) != 1 || is.na(suppressWarnings(as.integer(ped_depth))) ||
                             as.integer(ped_depth) < 0 || ped_depth != as.integer(ped_depth)))
    stop("'ped_depth' must be a whole number >= 0 (0 keeps the whole pedigree).")
  if(isTRUE(inbreeding)) inbreeding <- "pedigree"
  if(isFALSE(inbreeding)) inbreeding <- NULL
  if(!is.null(inbreeding) && (!is.character(inbreeding) || length(inbreeding) != 1))
    stop("'inbreeding' must be TRUE, \"pedigree\" or the name of a file with inbreeding coefficients.")
  opt_words <- if(is.null(optional)) character(0) else unlist(strsplit(paste(optional, collapse = " "), "\\s+"))
  if(!is.null(covariances_pe) && !"pe" %in% opt_words)
    stop("'covariances_pe' needs a permanent-environment effect: add \"pe\" to 'optional'.")
  if(!is.null(covariances_mpe) && !"mpe" %in% opt_words)
    stop("'covariances_mpe' needs a maternal permanent-environment effect: add \"mpe\" to 'optional'.")
  if("pe" %in% opt_words && is.null(covariances_pe))
    warning("optional includes \"pe\" but 'covariances_pe' is not set, so RENUMF90 chooses the PE starting ",
            "value; in BLUP with fixed variances that value enters the EBVs.", call. = FALSE)
  if("mpe" %in% opt_words && is.null(covariances_mpe))
    warning("optional includes \"mpe\" but 'covariances_mpe' is not set, so RENUMF90 chooses its starting value.",
            call. = FALSE)
  for(v in list(list("covariances_pe", covariances_pe), list("covariances_mpe", covariances_mpe))) {
    x <- v[[2]]
    if(!is.null(x) && !(length(x) == 1 && n_traits == 1) && !(is.matrix(x) && all(dim(x) == n_traits)))
      stop("'", v[[1]], "' must be a number (one trait) or an n_traits x n_traits matrix.")
  }

  # Starting (co)variances must be usable before RENUMF90 and the solvers see them (WP-5): the residual and
  # PE matrices are n_traits x n_traits, the random-effect matrix a multiple of that (correlated effects,
  # e.g. direct + maternal), and every one symmetric and positive definite.
  check_vc <- function(x, name, multiple = FALSE) {
    if(is.null(x)) return(invisible())
    m <- if(is.matrix(x)) x else if(length(x) == 1) matrix(x) else
      stop("'", name, "' must be a number (one trait) or a square matrix, one row per line of the .par.")
    if(!is.numeric(m) || anyNA(m)) stop("'", name, "' must be numeric, without NA.")
    k <- nrow(m)
    ok_dim <- ncol(m) == k && (if(multiple) k %% n_traits == 0 else k == n_traits)
    if(!ok_dim)
      stop("'", name, "' is ", nrow(m), " x ", ncol(m), "; it must be ",
           if(multiple) paste0("square with a multiple of ", n_traits, " rows") else paste(n_traits, "x", n_traits),
           " for ", n_traits, " trait(s).")
    if(!isSymmetric(unname(m), tol = 1e-8)) stop("'", name, "' must be symmetric.")
    if(min(eigen(m, symmetric = TRUE, only.values = TRUE)$values) <= 0)
      stop("'", name, "' must be positive definite (all variances > 0, correlations inside (-1, 1)).")
    # WP-7: a covariance that starts at 0 might not be estimated (in a two-trait run, gibbsf90+ 3.19
    # sampled no covariance when every one started at 0). It can be meant, so this is only a warning.
    off <- which(m == 0 & row(m) < col(m), arr.ind = TRUE)
    if(nrow(off))
      warning("'", name, "' has a starting covariance of 0 (",
              paste(utils::head(sprintf("row %d, column %d", off[, 1], off[, 2]), 3), collapse = "; "),
              if(nrow(off) > 3) paste0("; ", nrow(off) - 3, " more") else "",
              "). The BLUPF90 programs might not estimate a covariance that starts at 0; give it a small ",
              "non-zero value if it should be estimated.", call. = FALSE)
    invisible()
  }
  check_vc(residual_variance, "residual_variance")
  check_vc(covariances, "covariances", multiple = TRUE)
  check_vc(covariances_pe, "covariances_pe")
  check_vc(covariances_mpe, "covariances_mpe")
  if(!is.null(snp_file) && is.null(rnd))                                                       # WP-6
    stop("'snp_file' needs the animal effect set with 'random': SNP_FILE belongs to its block.")

  ## Format a scalar/vector/matrix (co)variance as one line per matrix row
  var_lines <- function(x) {
    if(is.matrix(x)) apply(x, 1, function(r) paste(r, collapse = " ")) else paste(x, collapse = " ")
  }

  ## Format one EFFECT definition line: one column per trait, then cross/cov [class]
  effect_line <- function(e, cols, nm) {
    type <- if(is.null(e[["type"]])) "cross" else e[["type"]]
    if(!type %in% c("cross", "cov")) stop(paste0("Effect '", nm, "': 'type' must be 'cross' or 'cov'."))
    posdef <- paste(cols, collapse = " ")
    if(type == "cov") return(paste(posdef, "cov"))
    cls <- if(is.null(e[["class"]])) "numer" else e[["class"]]
    if(!cls %in% c("numer", "alpha")) stop(paste0("Effect '", nm, "': 'class' must be 'numer' or 'alpha'."))
    paste(posdef, "cross", cls)
  }

  # Assemble the file, block by block, in RENUMF90 order
  lines <- c("DATAFILE", datafile,
             "TRAITS",   paste(traits, collapse = " "),
             "FIELDS_PASSED TO OUTPUT", if(is.null(fields_passed)) "" else paste(fields_passed, collapse = " "),
             "WEIGHT(S)",              if(is.null(weights))       "" else paste(weights, collapse = " "),
             "RESIDUAL_VARIANCE",      var_lines(residual_variance))

  # Resolve each effect's data-file column(s) and find the random effect. 'col' (or 'pos' alias)
  # may be a vector, one column per trait; a single value is repeated across traits.
  cols   <- list()
  rnd_nm <- NULL
  for(nm in names(effects)) {
    e   <- base::as.list(effects[[nm]])
    col <- if(!is.null(e[["col"]])) e[["col"]] else e[["pos"]]                  # data-file column ('pos' = alias)
    if(is.null(col))
      stop(paste0("Effect '", nm, "': supply its data-file column with col = (e.g. col = 1)."))
    col <- suppressWarnings(as.integer(col))
    if(any(is.na(col)) || any(col < 1))
      stop(paste0("Effect '", nm, "': 'col' must be a positive integer (one per trait)."))
    if(length(col) == 1 && n_traits > 1) col <- rep(col, n_traits)             # same column across traits
    if(length(col) != n_traits)
      stop(paste0("Effect '", nm, "': give one column (recycled) or one per trait (", n_traits, ")."))
    cols[[nm]] <- col
    # match by col number (label-independent) or by name (alias); keep the first match
    if(!is.null(rnd) && is.null(rnd_nm) &&
       ((is.numeric(rnd) && rnd %in% col) || identical(as.character(rnd), nm))) rnd_nm <- nm
  }
  if(!is.null(rnd) && is.null(rnd_nm))
    stop(paste0("No effect matches 'random' = ", rnd,
                ". Give the col number (or label) of the random effect."))

  # RENUMF90 requires RANDOM to directly follow its effect, so the random effect is written last.
  ord <- names(effects)
  if(!is.null(rnd_nm)) {
    if(ord[length(ord)] != rnd_nm)
      message("write_par: moving random effect '", rnd_nm, "' to the end (RANDOM must follow it).")
    ord <- c(setdiff(ord, rnd_nm), rnd_nm)
  }

  # EFFECT blocks in order; RANDOM (+ OPTIONAL) belong to the random effect, then the separate
  # pedigree block FILE / FILE_POS, then SNP_FILE and (CO)VARIANCES.
  snp_done <- FALSE
  for(nm in ord) {
    e      <- base::as.list(effects[[nm]])
    cmt    <- if(is.null(e[["comment"]])) nm else e[["comment"]]                # "#..." label (defaults to the name)
    header <- if(is.na(cmt) || !nzchar(cmt)) "EFFECT" else paste0("EFFECT #", cmt)
    lines  <- c(lines, header, effect_line(e, cols[[nm]], nm))

    if(identical(nm, rnd_nm)) {
      lines <- c(lines, "RANDOM", random_type)                                 # RANDOM (+ OPTIONAL): part of the effect block
      if(!is.null(optional)) lines <- c(lines, "OPTIONAL", paste(optional, collapse = " "))
      lines <- c(lines, "FILE", pedigree_file, "FILE_POS", paste(pedigree_pos, collapse = " "))  # separate pedigree block
      if(!is.null(snp_file))    { lines <- c(lines, "SNP_FILE", snp_file); snp_done <- TRUE }
      if(!is.null(ped_depth))     lines <- c(lines, "PED_DEPTH", as.integer(ped_depth))
      if(!is.null(inbreeding))    lines <- c(lines, "INBREEDING", inbreeding)
      if(!is.null(covariances))   lines <- c(lines, "(CO)VARIANCES", var_lines(covariances))
      if(!is.null(covariances_pe))  lines <- c(lines, "(CO)VARIANCES_PE", var_lines(covariances_pe))
      if(!is.null(covariances_mpe)) lines <- c(lines, "(CO)VARIANCES_MPE", var_lines(covariances_mpe))
    }
  }

  # SNP_FILE for a genomic model with no random pedigree effect (rare)
  if(!is.null(snp_file) && !snp_done) lines <- c(lines, "SNP_FILE", snp_file)

  # OPTION lines (order is irrelevant to RENUMF90)
  if(!is.null(missing_value)) lines <- c(lines, paste("OPTION missing", missing_value))
  if(!is.null(options))       lines <- c(lines, paste("OPTION", options))

  base::writeLines(lines, con = file)
  invisible(lines)
}

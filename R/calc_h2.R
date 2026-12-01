#' Estimate heritability from Gibbs variance components
#'
#' Computes narrow-sense heritability from a Gibbs variance component run. By default it
#' reads the posterior-mean variance components from postgibbsf90's \code{postmean} file
#' (\code{\link{run_postgibbs}}). If \code{from_postmean = FALSE} it instead reads the
#' raw variance-component samples written by gibbsf90+ (\code{gibbs_samples},
#' \code{\link{run_gibbs}}) and returns the posterior mean of the per-sample heritability
#' -- which also avoids postgibbsf90's convergence-diagnostic step, that can crash on some
#' chains and leave \code{postmean} empty. Heritability is \eqn{h^2 = \sigma^2_a /
#' \sigma^2_p}, with \eqn{\sigma^2_a} the additive genetic variance of the animal effect
#' and \eqn{\sigma^2_p} the sum of all (co)variance components of the trait: every random
#' effect and the residual, with a covariance between correlated effects of that trait
#' (e.g. direct-maternal) counted once, as in the BLUPF90 maternal-model example;
#' covariances between traits are not included. For multi-trait models choose the trait
#' with \code{trait}. The postmean route handles uncorrelated random effects only; for
#' correlated effects (e.g. direct-maternal) use \code{from_postmean = FALSE}.
#'
#' @param random_effect the effect number of the additive (animal) genetic effect (the
#'   same number used for random_effect_col elsewhere).
#' @param input_files_dir directory holding the postmean / gibbs_samples file. Defaults to ".".
#' @param from_postmean logical (default TRUE); if TRUE read postgibbsf90's posterior
#'   means (postmean), if FALSE read the gibbsf90+ samples (gibbs_samples) directly.
#' @param postmean_file name of the posterior-mean file. Defaults to "postmean".
#' @param samples_file name of the Gibbs sample file. Defaults to "gibbs_samples".
#' @param trait trait number for multi-trait models. Defaults to 1.
#' @param verbose logical; if TRUE prints the variance components and h2.
#'
#' @return (invisibly) a list with \code{h2}, \code{h2_sd} (posterior SD of h2, only when
#'   reading samples; NA otherwise), \code{sigma_a}, \code{sigma_e}, \code{sigma_p},
#'   \code{n_samples} and \code{trait}.
#' @examples
#' \dontrun{
#' # after run_gibbs(...) and run_postgibbs(...):
#' h <- calc_h2(random_effect = 3, input_files_dir = "renumbered")           # from postmean
#' h <- calc_h2(random_effect = 3, input_files_dir = "renumbered",
#'              from_postmean = FALSE)                                        # from the samples
#' }
#'
#' @export
calc_h2 <- function(random_effect,
                    input_files_dir = ".",
                    from_postmean = TRUE,
                    postmean_file = "postmean",
                    samples_file = "gibbs_samples",
                    trait = 1,
                    verbose = TRUE) {

  if(missing(random_effect))
    stop("Provide the effect number of the animal (genetic) effect in 'random_effect'.")

  if(from_postmean){
    ## ---- posterior means from postgibbsf90 'postmean' -----------------------
    f <- file.path(input_files_dir, postmean_file)
    if(!file.exists(f))
      stop("Posterior-mean file not found: ", f,
           " (run run_postgibbs() first, or set from_postmean = FALSE to read the Gibbs samples).")
    lines <- readLines(f)
    vars <- list(); dims <- integer(0); cur <- NA_character_
    for(ln in lines){
      if(grepl("G matrix for effect", ln)){
        cur <- paste0("effect_", trimws(sub(".*=", "", ln))); vars[[cur]] <- numeric(0)
      } else if(grepl("R matrix", ln, ignore.case = TRUE)){
        cur <- "residual"; vars[[cur]] <- numeric(0)
      } else if(!is.na(cur)){
        v <- suppressWarnings(as.numeric(strsplit(trimws(ln), "\\s+")[[1]])); v <- v[!is.na(v)]
        if(length(v) && is.na(dims[cur])) dims[cur] <- length(v)                   # matrix order = values in its first row
        if(length(v)) vars[[cur]] <- c(vars[[cur]], v)
      }
    }
    if(length(vars) == 0)
      stop("Could not parse any variance components from ", f,
           " (it may be empty if postgibbsf90 failed). Set from_postmean = FALSE to read the Gibbs samples.")
    nt <- if("residual" %in% names(dims)) dims[["residual"]] else min(dims)         # R matrix: traits x traits
    if(trait < 1 || trait > nt)
      stop("'trait' must be between 1 and ", nt, " (the number of traits in ", f, ").")
    if(any(dims != nt))
      stop("Correlated random effects (e.g. direct-maternal) in ", f, ": ",
           paste(names(dims)[dims != nt], collapse = ", "),
           ". Set from_postmean = FALSE to compute h2 from the Gibbs samples.")
    gen_key <- paste0("effect_", random_effect)
    if(is.null(vars[[gen_key]]))
      stop("No 'G matrix for effect = ", random_effect, "' in ", f, ". Found: ",
           paste(names(vars), collapse = ", "), ".")
    vt      <- vapply(vars, function(x) x[(trait - 1) * nt + trait], numeric(1))  # [trait, trait] element of each matrix
    sigma_a <- unname(vt[gen_key])
    sigma_e <- if("residual" %in% names(vt)) unname(vt["residual"]) else NA_real_
    sigma_p <- sum(vt)
    out <- list(h2 = sigma_a / sigma_p, h2_sd = NA_real_, sigma_a = sigma_a,
                sigma_e = sigma_e, sigma_p = sigma_p, n_samples = NA_integer_)

  } else {
    ## ---- posterior-mean h2 from gibbsf90+ 'gibbs_samples' -------------------
    f <- file.path(input_files_dir, samples_file)
    if(!file.exists(f)) stop("Gibbs sample file not found: ", f, " (run run_gibbs() first).")
    g    <- .read_gibbs_matrix(f)                                               # samples + descriptors (eff1 eff2 trt1 trt2)
    vals <- g$values; d <- g$desc
    if(nrow(vals) == 0 || ncol(vals) != nrow(d))
      stop("Could not parse the variance-component samples from ", f, ".")
    in_t    <- !is.na(d$eff1) & d$trt1 == trait & d$trt2 == trait                 # (co)variances of this trait only
    gen_col <- which(in_t & d$eff1 == random_effect & d$eff2 == random_effect)
    res_col <- which(in_t & d$eff1 == 0)
    if(length(gen_col) == 0)
      stop("No variance parameter for effect ", random_effect, " (trait ", trait, ") in ", f, ".")
    gen_col <- gen_col[1]
    sigma_p_s <- rowSums(vals[, in_t, drop = FALSE]); h2_s <- vals[, gen_col] / sigma_p_s
    out <- list(h2 = mean(h2_s), h2_sd = stats::sd(h2_s), sigma_a = mean(vals[, gen_col]),
                sigma_e = if(length(res_col)) mean(vals[, res_col[1]]) else NA_real_,
                sigma_p = mean(sigma_p_s), n_samples = nrow(vals))
  }
  out$trait <- trait

  if(verbose){
    src <- if(from_postmean) "postmean (posterior means)" else sprintf("%d Gibbs samples", out$n_samples)
    cat(sprintf("Variance components (trait %d) from %s:\n", trait, src))
    cat(sprintf("  sigma_a (effect %s) = %g\n", random_effect, out$sigma_a))
    cat(sprintf("  sigma_e             = %g\n", out$sigma_e))
    cat(sprintf("  sigma_p             = %g\n", out$sigma_p))
    if(is.na(out$h2_sd)) cat(sprintf("h2 = %g\n", out$h2))
    else                 cat(sprintf("h2 = %g  (posterior SD %g)\n", out$h2, out$h2_sd))
  }
  invisible(out)
}

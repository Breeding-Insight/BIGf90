#' Estimate heritability from Gibbs variance components
#'
#' Computes narrow-sense heritability from a Gibbs variance component run. By default it
#' reads the posterior-mean variance components from postgibbsf90's \code{postmean} file
#' (\code{\link{run_postgibbs}}). If \code{from_postmean = FALSE} it instead reads the
#' raw variance-component samples written by gibbsf90+ (\code{gibbs_samples},
#' \code{\link{run_gibbs}}) and returns the posterior mean of the per-sample heritability
#' -- which also avoids postgibbsf90's convergence-diagnostic step, that can crash on some
#' chains and leave \code{postmean} empty.
#'
#' Heritability is \eqn{h^2 = \sigma^2_a / \sigma^2_p}, with \eqn{\sigma^2_a} the additive
#' genetic variance of the animal effect. The phenotypic variance \eqn{\sigma^2_p} of a trait
#' is the sum of the variances of every random effect and of the residual for that trait,
#' plus \code{cov_weight} times the covariances between different random effects of that
#' trait. Covariances between traits never enter. With the default \code{cov_weight = 1} this
#' is Willham's (1972) phenotypic variance of a direct-maternal model,
#' \eqn{\sigma^2_a + \sigma^2_m + \sigma_{am} + \sigma^2_e}; in models without correlated
#' random effects (for example animal + permanent environment) there are no such
#' covariances. Both sources (postmean and samples) use the same calculation, and so does
#' \code{\link{mcmc_diagnostics}}. Multiple-trait models give one heritability per trait.
#'
#' @param animal_effect the effect number of the additive (animal) genetic effect: the number
#'   under RANDOM_GROUP in renf90.par, as in \code{\link{run_cva}} and \code{\link{clean_ebvs}}.
#'   Called \code{random_effect} before 1.1.0.
#' @param input_files_dir directory holding the postmean / gibbs_samples file. Defaults to ".".
#' @param from_postmean logical (default TRUE); if TRUE read postgibbsf90's posterior
#'   means (postmean), if FALSE read the gibbsf90+ samples (gibbs_samples) directly.
#' @param postmean_file name of the posterior-mean file. Defaults to "postmean".
#' @param samples_file name of the Gibbs sample file. Defaults to "gibbs_samples".
#' @param cov_weight weight of the covariances between different random effects of a trait
#'   in \eqn{\sigma^2_p}. Default 1 (Willham 1972, direct-maternal models: the animal and its
#'   dam are related by 1/2 and the covariance enters twice). Set it to 2 if the correlated
#'   effects of a record belong to the same animal, or to 0 to leave covariances out.
#' @param verbose logical; if TRUE prints the variance components and h2.
#' @param random_effect deprecated name of \code{animal_effect}; still accepted with a warning, and
#'   removed in BIGf90 2.0.0.
#'
#' @return (invisibly) a list with \code{h2}, \code{h2_sd} (posterior SD of h2),
#'   \code{h2_median}, \code{h2_hpd_low} and \code{h2_hpd_high} (95% highest posterior
#'   density interval) -- these four only when reading samples, NA otherwise --
#'   \code{sigma_a}, \code{sigma_e}, \code{sigma_p} and \code{n_samples}. For a
#'   multiple-trait model each element except \code{n_samples} is a vector named
#'   \code{trait1}, \code{trait2}, ...
#' @references Willham RL (1972) The role of maternal effects in animal breeding: III.
#'   Biometrical aspects of maternal effects in animals. J Anim Sci 35:1288-1293.
#' @examples
#' \dontrun{
#' # after run_gibbs(...) and run_postgibbs(...):
#' h <- calc_h2(animal_effect = 3, input_files_dir = "renumbered")           # from postmean
#' h <- calc_h2(animal_effect = 3, input_files_dir = "renumbered",
#'              from_postmean = FALSE)                                        # from the samples
#' }
#'
#' @export
calc_h2 <- function(animal_effect,
                    input_files_dir = ".",
                    from_postmean = TRUE,
                    postmean_file = "postmean",
                    samples_file = "gibbs_samples",
                    cov_weight = 1,
                    verbose = TRUE,
                    random_effect = NULL) {

  if(!is.null(random_effect)){                               # 1.0 name (PK-5)
    if(!missing(animal_effect)){
      # calc_h2(random_effect = 3, "dir"): the folder lands in animal_effect
      if(missing(input_files_dir) && is.character(animal_effect)) input_files_dir <- animal_effect
      else stop("Give 'animal_effect' only; 'random_effect' is its deprecated name.")
    }
    animal_effect <- .deprecated_arg(random_effect, "random_effect", fun = "calc_h2")
  }
  if(missing(animal_effect))
    stop("Provide the effect number of the animal (genetic) effect in 'animal_effect'.")
  one <- function(x) if(length(x) == 1) unname(x) else x      # single trait: plain numbers, as before

  if(from_postmean){
    ## ---- posterior means from postgibbsf90 'postmean' -----------------------
    f <- file.path(input_files_dir, postmean_file)
    if(!file.exists(f))
      stop("Posterior-mean file not found: ", f,
           " (run run_postgibbs() first, or set from_postmean = FALSE to read the Gibbs samples).")
    vc <- .read_postmean_vc(f)
    h  <- .h2_from_vc(vc$values, vc$desc, animal_effect, cov_weight)
    na <- one(h$h2[1, ] * NA_real_)
    out <- list(h2 = one(h$h2[1, ]), h2_sd = na, h2_median = na, h2_hpd_low = na, h2_hpd_high = na,
                sigma_a = one(h$sigma_a[1, ]), sigma_e = one(h$sigma_e[1, ]),
                sigma_p = one(h$sigma_p[1, ]), n_samples = NA_integer_)

  } else {
    ## ---- posterior-mean h2 from gibbsf90+ 'gibbs_samples' -------------------
    f <- file.path(input_files_dir, samples_file)
    if(!file.exists(f)) stop("Gibbs sample file not found: ", f, " (run run_gibbs() first).")
    g <- .read_gibbs_matrix(f)
    if(nrow(g$values) == 0) stop("Could not parse the variance-component samples from ", f, ".")
    h   <- .h2_from_vc(g$values, g$desc, animal_effect, cov_weight)
    hpd <- apply(h$h2, 2, .hpd)
    out <- list(h2 = one(colMeans(h$h2)), h2_sd = one(apply(h$h2, 2, stats::sd)),
                h2_median = one(apply(h$h2, 2, stats::median)),
                h2_hpd_low = one(hpd[1, ]), h2_hpd_high = one(hpd[2, ]),
                sigma_a = one(colMeans(h$sigma_a)), sigma_e = one(colMeans(h$sigma_e)),
                sigma_p = one(colMeans(h$sigma_p)), n_samples = nrow(g$values))
  }

  if(verbose){
    src <- if(from_postmean) "postmean (posterior means)" else sprintf("%d Gibbs samples", out$n_samples)
    cat(sprintf("Variance components from %s:\n", src))
    nt <- length(out$h2)
    for(t in seq_len(nt)) {
      if(nt > 1) cat(sprintf("Trait %d:\n", t))
      cat(sprintf("  sigma_a (effect %s) = %g\n", animal_effect, out$sigma_a[t]))
      cat(sprintf("  sigma_e             = %g\n", out$sigma_e[t]))
      cat(sprintf("  sigma_p             = %g\n", out$sigma_p[t]))
      if(is.na(out$h2_sd[t])) cat(sprintf("h2 = %g\n", out$h2[t]))
      else cat(sprintf("h2 = %g  (posterior SD %g, median %g, 95%% HPD %g to %g)\n", out$h2[t],
                       out$h2_sd[t], out$h2_median[t], out$h2_hpd_low[t], out$h2_hpd_high[t]))
    }
  }
  invisible(out)
}

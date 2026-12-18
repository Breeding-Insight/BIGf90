#' MCMC convergence diagnostics for a Gibbs variance-component run
#'
#' Runs post-Gibbs diagnostics on the MCMC samples from \code{\link{run_gibbs}} /
#' \code{\link{run_postgibbs}} using the \pkg{coda} package. It returns a
#' per-parameter convergence table, an overall pass/fail flag, a ready-to-use set
#' of re-run settings for \code{\link{run_gibbs}}, and the heritability posterior
#' with a 95% HPD interval.
#'
#' It builds a \code{coda} mcmc object from the sampled (co)variance components
#' (and, when the genetic effect is identified via animal_effect, the derived
#' heritability, computed as in \code{\link{calc_h2}}: one per trait, with covariances
#' between traits left out of the phenotypic variance). Parameters are named from the
#' descriptors in \code{gibbs_samples}: \code{var_eff<k>}, \code{cov_<k>_<l>} and
#' \code{residual_var}, with a trait suffix (\code{_t1}, \code{_t1_t2}) in multiple-trait
#' models. For each parameter it reports the posterior mean, SD and median,
#' the 95% HPD interval, the effective sample size (ESS), the Geweke z, the
#' Raftery-Lewis dependence factor (computed on the stored samples, so it does not depend on the
#' storage interval) and the Heidelberger-Welch stationarity and half-width tests, and a
#' \code{status} of "converged", "borderline" or "failed". A parameter is "converged" when its ESS is
#' at least 100, its dependence factor below 5 and its Geweke |z| below the two-sided 5% limit
#' Bonferroni-corrected for the number of parameters (2.39 for 3 parameters, 2.58 for 5), and "failed"
#' when |z| exceeds the corrected 0.1% limit, the dependence factor exceeds 5 or the ESS is below 50.
#' The Heidelberger-Welch results are reported but do not enter the status. Only one chain is used,
#' so between-chain diagnostics such as R-hat are not available. A \code{warning} is emitted if any parameter has not
#' converged. It also returns suggested \code{run_gibbs()} settings: burn-in and length from the
#' Raftery-Lewis diagnostic and the effective sample size (in sampler rounds), and a storage interval
#' from the lag at which the autocorrelation drops below 0.1; and the heritability
#' posterior with a 95% HPD interval.
#'
#' By default it reads gibbsf90+'s \code{gibbs_samples} (available even when
#' postgibbsf90's diagnostic step fails and leaves \code{postgibbs_samples} empty);
#' set \code{source = "postgibbs"} to read \code{postgibbs_samples} instead. A
#' multi-page PDF (trace/density, autocorrelation, Geweke, normal-QQ and, with more than one
#' parameter, cross-correlation) is written to \code{output_files_dir}; the normal-QQ plots are also
#' drawn on the active device in an interactive session or a knitted document.
#'
#' @param input_files_dir directory holding the sample file. Defaults to ".".
#' @param animal_effect the effect number of the additive (animal) genetic effect (the number
#'   under RANDOM_GROUP in renf90.par), used to label the genetic variance and derive
#'   heritability. NULL skips the labelling / heritability (diagnostics still run on the raw
#'   components). Called \code{random_effect} before 1.1.0.
#' @param source which sample file to read: "gibbs" (default, gibbsf90+
#'   \code{gibbs_samples}) or "postgibbs" (postgibbsf90 \code{postgibbs_samples}).
#' @param genetic_col for \code{source = "postgibbs"} only, and only when gibbs_samples is not
#'   in \code{input_files_dir}: which column is the genetic variance (default 1). With
#'   gibbs_samples present the columns are labelled from its parameter descriptors.
#' @param cov_weight weight of the covariances between different random effects of a trait
#'   in the phenotypic variance used for heritability; default 1 (Willham 1972). See
#'   \code{\link{calc_h2}}, which uses the same calculation.
#' @param output_files_dir directory for the PDF and text outputs. NULL uses
#'   \code{input_files_dir}. Created if it does not exist; files of an earlier run there are
#'   overwritten. Called \code{output_dir} before 1.1.0.
#' @param separate_plots logical (default FALSE); if TRUE, also write each diagnostic set
#'   (trace/density, autocorrelation, Geweke, normal-QQ) to its own file, in addition to the
#'   combined \code{mcmc_diagnostics.pdf}, for publication or other single-panel use.
#' @param plot_format file type for the per-set files when \code{separate_plots = TRUE}:
#'   "pdf" (default, vector) or "png" (300 dpi). The combined PDF is always a PDF.
#' @param verbose logical; if TRUE prints the verdict, suggested settings and paths.
#' @param random_effect,output_dir deprecated names of \code{animal_effect} and
#'   \code{output_files_dir}; still accepted with a warning, and removed in BIGf90 2.0.0.
#'
#' @return (invisibly) a list with: \code{table} (the per-parameter data frame:
#'   mean, sd, median, hpd_low, hpd_high, ess, geweke_z, raftery_I, heidel_stationarity,
#'   heidel_halfwidth, status),
#'   \code{converged} (overall logical), \code{suggested} (a list of run_gibbs
#'   gibbs_iter / gibbs_burn / gibbs_keep, or NULL), \code{heritability} (mean,
#'   median, 95% HPD, MCSE, SD; or NULL; for a multiple-trait model a list of these,
#'   one per trait, named trait1, trait2, ...), the raw \code{mcmc} object, the
#'   \code{effective_size} / \code{geweke} / \code{raftery} / \code{heidel} diagnostics,
#'   \code{geweke_limits} (the corrected |z| limits for "converged" and "failed"), \code{crosscorr}
#'   (the cross-correlation matrix, NULL for one parameter), the
#'   \code{stats_file} / \code{plot_file} paths, and \code{plot_files} (the per-set
#'   plot paths when \code{separate_plots = TRUE}, otherwise empty).
#' @references Vallejo RL et al. (2024) Aquaculture 586:740819. Plummer M et al.
#'   (2006) CODA: convergence diagnosis and output analysis for MCMC. R News 6:7-11.
#'   Geweke J (1992). Raftery AE, Lewis SM (1992). Heidelberger P, Welch PD (1983) Oper Res
#'   31:1109-1144. Willham RL (1972) J Anim Sci 35:1288-1293.
#' @examples
#' \dontrun{
#' # after run_gibbs(...) [and optionally run_postgibbs(...)]:
#' d <- mcmc_diagnostics(input_files_dir = "renumbered", animal_effect = 3)
#' d$converged; d$table; d$suggested        # verdict, table, re-run recipe
#' }
#'
#' @export
mcmc_diagnostics <- function(input_files_dir = ".",
                             animal_effect = NULL,
                             source = c("gibbs", "postgibbs"),
                             genetic_col = 1,
                             cov_weight = 1,
                             output_files_dir = NULL,
                             separate_plots = FALSE,
                             plot_format = c("pdf", "png"),
                             verbose = TRUE,
                             random_effect = NULL,
                             output_dir = NULL) {

  # 1.0 names (PK-5)
  if (!is.null(random_effect)) {
    if (!is.null(animal_effect)) stop("Give 'animal_effect' only; 'random_effect' is its deprecated name.")
    animal_effect <- .deprecated_arg(random_effect, "random_effect", fun = "mcmc_diagnostics")
  }
  if (!is.null(output_dir)) {
    if (!is.null(output_files_dir)) stop("Give 'output_files_dir' only; 'output_dir' is its deprecated name.")
    output_files_dir <- .deprecated_arg(output_dir, "output_dir", "output_files_dir", fun = "mcmc_diagnostics")
  }

  if (!requireNamespace("coda", quietly = TRUE))
    stop("Package 'coda' is required for mcmc_diagnostics(). Install it with install.packages(\"coda\").")
  source      <- match.arg(source)
  plot_format <- match.arg(plot_format)
  if (is.null(output_files_dir)) output_files_dir <- input_files_dir
  ess_min <- 100
  
  ## ---- read samples --------------------------------------------------------
  # Columns are named from the parameter descriptors (U-7, U-8). postgibbs_samples has no labels of its
  # own; its columns follow gibbs_samples, so the descriptors come from that file in the same folder.
  if (source == "gibbs") {
    g <- .read_gibbs_matrix(file.path(input_files_dir, "gibbs_samples"))
  } else {
    g <- .read_postgibbs_matrix(file.path(input_files_dir, "postgibbs_samples"))
    if (is.null(g$desc))
      warning("gibbs_samples is not in ", input_files_dir, ", so the postgibbs_samples columns cannot be ",
              "labelled; column ", genetic_col, " is taken as the genetic variance and heritability is not ",
              "computed. Use source = \"gibbs\" or keep gibbs_samples next to postgibbs_samples.", call. = FALSE)
  }
  V <- g$values; desc <- g$desc
  rounds <- g$rounds
  if (nrow(V) < 10) stop("Too few samples (", nrow(V), ") for diagnostics.")
  # Create the output folder now, before the work: it used to fail only when writing the text
  # file at the end (review finding MD-9). Not earlier, so a wrong input_files_dir creates nothing.
  if (!dir.exists(output_files_dir)) dir.create(output_files_dir, recursive = TRUE)

  ## ---- derived heritability + drop constant columns ------------------------
  # Same calculation as calc_h2() (MD-3): sigma2_p = variances of every random effect and the residual of
  # the trait + cov_weight x covariances between different random effects of the trait; one h2 per trait.
  if (!is.null(animal_effect)) {
    if (!is.null(desc)) {
      h  <- .h2_from_vc(V, desc, animal_effect, cov_weight)
      nt <- ncol(h$h2)
      gi <- which(desc$eff1 == animal_effect & desc$eff2 == animal_effect & desc$trt1 == desc$trt2)
      gi <- gi[!duplicated(desc$trt1[gi])]
      colnames(V)[gi] <- if (nt == 1) "genetic_var" else paste0("genetic_var_t", desc$trt1[gi])
      hc <- h$h2; colnames(hc) <- if (nt == 1) "heritability" else sub("^trait", "heritability_t", colnames(hc))
      V  <- cbind(V, hc)
    } else if (genetic_col >= 1 && genetic_col <= ncol(V)) colnames(V)[genetic_col] <- "genetic_var"
  }
  const <- apply(V, 2, function(z) !is.finite(stats::sd(z)) || stats::sd(z) == 0)
  if (any(const)) {
    if (verbose) base::message("mcmc_diagnostics: dropping constant parameter(s): ",
                               paste(colnames(V)[const], collapse = ", "))
    V <- V[, !const, drop = FALSE]
  }
  if (ncol(V) == 0) stop("No varying parameters left to diagnose.")
  
  ## ---- coda mcmc object ----------------------------------------------------
  thin  <- if (length(rounds) > 1) stats::median(diff(rounds)) else 1
  if (!is.finite(thin) || thin < 1) thin <- 1
  start <- if (length(rounds)) rounds[1] else 1
  S  <- coda::mcmc(V, start = start, thin = thin)
  nm <- colnames(V); np <- length(nm); n <- nrow(V)
  
  ## ---- diagnostics ---------------------------------------------------------
  smry <- summary(S)
  ess  <- coda::effectiveSize(S)
  gew  <- coda::geweke.diag(S)
  # Raftery-Lewis on the STORED samples (thin = 1), so the dependence factor I measures the
  # autocorrelation between stored samples. With thin = <storage interval>, coda reports N in sampler
  # rounds but Nmin in samples, and I = N / Nmin grew with the interval, so a well-mixed chain stored
  # every 10 rounds was always "failed" (review finding MD-1). M and N are converted to rounds below.
  raf  <- try(coda::raftery.diag(coda::mcmc(V)), silent = TRUE)
  st <- smry$statistics; if (is.null(dim(st))) { st <- t(as.matrix(st)); rownames(st) <- nm }
  qt <- smry$quantiles;  if (is.null(dim(qt))) { qt <- t(as.matrix(qt)); rownames(qt) <- nm }
  hpd <- coda::HPDinterval(S, prob = 0.95)
  gz  <- gew$z
  # Geweke limits corrected for the number of parameters tested (MD-4): with np parameters a fixed
  # |z| < 2 flags at least one parameter of a converged chain about 1 - 0.95^np of the time (23% for 5).
  # "converged" needs |z| below the Bonferroni limit at 5%, "failed" means |z| beyond the limit at 0.1%.
  z_ok   <- stats::qnorm(1 - 0.05  / (2 * np))
  z_fail <- stats::qnorm(1 - 0.001 / (2 * np))
  # Heidelberger-Welch stationarity and half-width tests (MD-8), reported alongside the verdict.
  hw <- try(coda::heidel.diag(S), silent = TRUE)
  hw_col <- function(col) {
    out <- stats::setNames(rep(NA_character_, np), nm)
    if (!inherits(hw, "try-error")) {
      v <- hw[, col]; names(v) <- rownames(hw)
      out[names(v)] <- ifelse(is.na(v), NA_character_, ifelse(v == 1, "passed", "failed"))
    }
    out
  }
  cc <- if (np > 1) coda::crosscorr(S) else NULL                         # cross-correlations (MD-8)
  
  ## Raftery-Lewis burn-in (M), total (N), dependence factor (I)
  rI <- stats::setNames(rep(NA_real_, np), nm); rM <- NA_real_; rN <- NA_real_
  # resmatrix is a character message ("you need a sample size of at least ...") when the chain
  # is too short for Raftery-Lewis; require a numeric matrix so that case is skipped, not coerced.
  raf_ok <- !inherits(raf, "try-error") && !is.null(raf$resmatrix) && is.numeric(raf$resmatrix)
  if (!raf_ok)
    warning("Not enough samples for the Raftery-Lewis diagnostic; it was dropped ",
            "(raftery_I reported as NA). All other diagnostics still ran.", call. = FALSE)
  if (raf_ok) {
    rm <- raf$resmatrix; if (is.null(dim(rm))) rm <- matrix(rm, nrow = 1, dimnames = list(nm[1], names(rm)))
    rI[rownames(rm)] <- rm[, 4]
    rM <- max(rm[, 1], na.rm = TRUE) * thin; rN <- max(rm[, 2], na.rm = TRUE) * thin   # samples -> rounds
  }
  
  ## ---- per-parameter verdict + table ---------------------------------------
  status <- vapply(seq_len(np), function(i) {
    z <- abs(gz[nm[i]]); I <- rI[nm[i]]; e <- ess[nm[i]]
    if ((is.finite(z) && z > z_fail) || (is.finite(I) && I > 5) || (is.finite(e) && e < ess_min / 2)) "failed"
    else if (is.finite(z) && z < z_ok && (!is.finite(I) || I < 5) && is.finite(e) && e >= ess_min) "converged"
    else "borderline"
  }, character(1))
  tab <- data.frame(parameter = nm,
                    mean = st[nm, "Mean"], sd = st[nm, "SD"], median = qt[nm, "50%"],
                    hpd_low = hpd[nm, 1], hpd_high = hpd[nm, 2],
                    ess = round(ess[nm], 1),
                    geweke_z = round(gz[nm], 2), raftery_I = round(rI[nm], 2),
                    heidel_stationarity = hw_col("stest")[nm], heidel_halfwidth = hw_col("htest")[nm],
                    status = status, row.names = NULL, stringsAsFactors = FALSE)
  converged <- all(status == "converged")
  
  ## ---- suggested run_gibbs re-run (Raftery-Lewis) --------------------------
  # Storage interval: the lag (in stored samples) at which every parameter's autocorrelation drops
  # below 0.1, times the current interval. Length: enough rounds for Raftery-Lewis and for every
  # parameter to reach an ESS of ess_min at the current mixing rate. (The dependence factor I is a
  # sample-size inflation factor, not a thinning interval, so it is no longer used as one.)
  lag01 <- vapply(seq_len(np), function(j) {
    a <- stats::acf(V[, j], lag.max = min(n - 1, 2000), plot = FALSE)$acf[-1]
    k <- which(abs(a) < 0.1)[1]
    if (is.na(k)) length(a) else k
  }, numeric(1))
  rounds_for_ess <- ceiling(ess_min / max(min(ess), 1) * n * thin)
  suggested <- NULL
  if (raf_ok && is.finite(rN))
    suggested <- list(gibbs_iter = as.integer(ceiling(max(rN, rM + rounds_for_ess))),
                      gibbs_burn = as.integer(ceiling(rM)),
                      gibbs_keep = as.integer(max(1, ceiling(thin * max(lag01)))))
  
  ## ---- heritability posterior with a 95% HPD interval ----------------------
  heritability <- NULL
  h_of <- function(p) list(mean = st[p, "Mean"], median = qt[p, "50%"],
                           hpd_low = hpd[p, 1], hpd_high = hpd[p, 2],
                           mcse = st[p, "Time-series SE"], sd = st[p, "SD"])
  h_cols <- grep("^heritability", nm, value = TRUE)
  if (identical(h_cols, "heritability")) heritability <- h_of("heritability")
  else if (length(h_cols)) heritability <- stats::setNames(lapply(h_cols, h_of),
                                                           sub("^heritability_t", "trait", h_cols))
  
  if (!converged)
    warning("MCMC not converged for: ",
            paste(tab$parameter[tab$status != "converged"], collapse = ", "),
            ". See $table and $suggested.", call. = FALSE)
  
  ## ---- text summary --------------------------------------------------------
  sp  <- file.path(output_files_dir, "mcmc_diagnostics.txt")
  con <- file(sp, "w")
  writeLines(c("BIGf90 MCMC diagnostics",
               sprintf("samples: %d | thin: %s | overall: %s",                        # thin need not be whole (MD-7)
                       n, format(thin), if (converged) "CONVERGED" else "NOT CONVERGED"),
               "", "== Per-parameter table =="), con)
  utils::capture.output(print(tab, row.names = FALSE), file = con)
  writeLines(c("",
               "== What to look for (per parameter) ==",
               "  ess        effective sample size  (want >= 100; higher is better)",
               sprintf("  geweke_z   start-vs-end z-score    (want |z| < %.2f; |z| > %.2f = drift / not stationary;", z_ok, z_fail),
               sprintf("             limits are Bonferroni-corrected for %d parameters at 5%% and 0.1%%)", np),
               "  heidel_*   Heidelberger-Welch stationarity and half-width tests (reported, not in the verdict)",
               "  raftery_I  dependence factor       (want < 5; on stored samples; large = slow mixing / a variance stuck near 0)",
               "  status     per-parameter verdict   (want 'converged'; 'borderline'/'failed' = run longer)",
               "  mean, median, 95% HPD [low, high]  = posterior estimate and credible interval"), con)
  if (!is.null(suggested))
    writeLines(c("", "== Suggested run_gibbs() settings ==",
                 sprintf("gibbs_iter = %d ; gibbs_burn = %d ; gibbs_keep = %d",
                         suggested$gibbs_iter, suggested$gibbs_burn, suggested$gibbs_keep)), con)
  if (!is.null(heritability)) {
    h_list <- if (identical(h_cols, "heritability")) list(heritability) else heritability
    writeLines(c("", "== Heritability ==", vapply(seq_along(h_list), function(i) {
      x <- h_list[[i]]
      sprintf("%smean = %.4f ; median = %.4f ; 95%% HPD = [%.4f, %.4f]",
              if (length(h_list) > 1) paste0(names(h_list)[i], ": ") else "",
              x$mean, x$median, x$hpd_low, x$hpd_high)
    }, character(1))), con)
  }
  if (!is.null(cc)) {
    writeLines(c("", "== Cross-correlations between parameters =="), con)
    utils::capture.output(print(round(cc, 3)), file = con)
  }
  close(con)
  
  ## ---- diagnostic plots ----------------------------------------------------
  ## Each set is a self-contained helper, so it can go into the combined PDF and
  ## (when separate_plots = TRUE) into its own file for publication.
  ncp   <- ceiling(sqrt(np)); nrp <- ceiling(np / ncp)
  b_sig <- 2 / sqrt(n)                                   # +/- white-noise significance bound (2/sqrt(N))

  plt_trace <- function() graphics::plot(S)             # coda trace + posterior density

  plt_autocorr <- function() {
    op <- graphics::par(mfrow = c(nrp, ncp), mar = c(4, 4, 2, 1), oma = c(4, 0, 0, 0))
    on.exit(graphics::par(op))
    for (j in seq_len(np)) {
      coda::autocorr.plot(S[, j, drop = FALSE], auto.layout = FALSE)
      graphics::abline(h = c(-0.1, 0.1),     lty = 3, col = "blue")   # practical: |acf| < 0.1
      graphics::abline(h = c(-b_sig, b_sig), lty = 2, col = "red")    # significance: +/- 2/sqrt(N)
    }
    ## legend once, in the device's bottom-left, below all panels
    graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
    graphics::plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    graphics::legend("bottomleft", bty = "n", cex = 0.7, lty = c(3, 2), col = c("blue", "red"),
                     legend = c("|acf| < 0.1 (practical)",
                                sprintf("2/sqrt(N) = %.3f (significance)", b_sig)))
  }

  plt_geweke <- function() {
    op <- graphics::par(mfrow = c(nrp, ncp), mar = c(4, 4, 2, 1), oma = c(4, 0, 0, 0))
    on.exit(graphics::par(op))
    for (j in seq_len(np)) {
      try(coda::geweke.plot(S[, j, drop = FALSE], auto.layout = FALSE), silent = TRUE)
      graphics::abline(h = c(-2, 2), lty = 3, col = "blue")           # recommended: |z| < 2
    }
    ## legend once, in the device's bottom-left, below all panels
    graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
    graphics::plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    graphics::legend("bottomleft", bty = "n", cex = 0.7, lty = 3, col = "blue",
                     legend = "|z| < 2 (recommended)")
  }

  plt_qq <- function() {
    op <- graphics::par(mfrow = c(nrp, ncp), mar = c(4, 4, 2, 1)); on.exit(graphics::par(op))
    for (j in seq_len(np)) {
      stats::qqnorm(V[, j], main = nm[j], pch = 19, cex = 0.4)
      stats::qqline(V[, j], col = "red")
    }
  }

  plt_crosscorr <- function() coda::crosscorr.plot(S)     # cross-correlation matrix (MD-8)
  sets <- list(trace = plt_trace, autocorr = plt_autocorr, geweke = plt_geweke, qq = plt_qq)
  if (np > 1) sets <- c(sets, list(crosscorr = plt_crosscorr))

  ## combined multi-page PDF (all sets)
  pp <- file.path(output_files_dir, "mcmc_diagnostics.pdf")
  grDevices::pdf(pp, width = 8, height = 6)
  for (f in sets) f()
  grDevices::dev.off()

  ## optional: one file per diagnostic set (publication / other use)
  plot_files <- character(0)
  if (separate_plots) {
    for (s in names(sets)) {
      f <- file.path(output_files_dir, sprintf("mcmc_%s.%s", s, plot_format))
      if (plot_format == "png") grDevices::png(f, width = 8, height = 6, units = "in", res = 300)
      else                      grDevices::pdf(f, width = 8, height = 6)
      sets[[s]]()
      grDevices::dev.off()
      plot_files <- c(plot_files, f)
    }
  }

  ## QQ also rendered to the active device (RStudio Plots pane, or a knitted document); not under
  ## Rscript, where it only created Rplots.pdf in the working directory (MD-6)
  if (interactive() || isTRUE(getOption("knitr.in.progress"))) {
    op_screen <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(op_screen), add = TRUE)
    plt_qq()
  }
  
  if (verbose) {
    base::message(sprintf("mcmc_diagnostics: %s (%d/%d parameters). ESS(min) = %.0f.",
                          if (converged) "CONVERGED" else "NOT CONVERGED",
                          sum(status == "converged"), np, min(ess)))
    base::message(sprintf("  targets: ess >= 100 (higher better) | |geweke_z| < %.2f (%d parameters) | raftery_I < 5",
                          z_ok, np))
    if (!is.null(suggested))
      base::message(sprintf("  suggested run_gibbs: gibbs_iter=%d, gibbs_burn=%d, gibbs_keep=%d",
                            suggested$gibbs_iter, suggested$gibbs_burn, suggested$gibbs_keep))
    base::message("  wrote ", sp, " and ", pp)
    if (length(plot_files))
      base::message("  wrote ", length(plot_files), " per-set plot file(s): ",
                    paste(basename(plot_files), collapse = ", "))
  }
  
  invisible(list(table = tab, converged = converged, suggested = suggested,
                 heritability = heritability, mcmc = S, effective_size = ess,
                 geweke = gew, geweke_limits = c(converged = z_ok, failed = z_fail),
                 raftery = raf, heidel = if (inherits(hw, "try-error")) NULL else hw, crosscorr = cc,
                 stats_file = sp, plot_file = pp, plot_files = plot_files))
}

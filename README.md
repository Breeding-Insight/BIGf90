<!-- badges: start -->
[![Development Status](https://img.shields.io/badge/status-active%20development-yellow)](https://github.com/Breeding-Insight/BIGf90)
[![R-CMD-check](https://github.com/Breeding-Insight/BIGf90/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Breeding-Insight/BIGf90/actions/workflows/R-CMD-check.yaml)
[![R](https://img.shields.io/badge/R-%3E%3D%204.3-blue)](https://www.r-project.org/)
[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](https://www.apache.org/licenses/LICENSE-2.0)
[![GitHub issues](https://img.shields.io/github/issues/Breeding-Insight/BIGf90)](https://github.com/Breeding-Insight/BIGf90/issues)
[![GitHub pull requests](https://img.shields.io/github/issues-pr/Breeding-Insight/BIGf90)](https://github.com/Breeding-Insight/BIGf90/pulls)
[![GitHub Release](https://img.shields.io/github/v/release/Breeding-Insight/BIGf90?include_prereleases)](https://github.com/Breeding-Insight/BIGf90/releases/latest)
<!-- badges: end -->

<!-- Add a hex logo here, e.g.:
<div align="center">
  <img width="250" height="250" alt="BIGf90 logo" src="LOGO_URL" />
</div>
-->

# BIGf90
### (B)reeding (I)nsight (G)enomics f90 — an R front end to the BLUPf90 programs

BIGf90 is an R package developed by [Breeding Insight](https://breedinginsight.org/) that wraps the [BLUPf90 family of programs](https://nce.ads.uga.edu/wiki/doku.php?id=start) for genetic evaluation. It provides R functions to write RENUMF90 parameter files, run the BLUPf90 modules, estimate variance components, compute (genomic) breeding values, and run full workflows that incorporate these functions, like a weighted single-step GWAS, K-fold cross-validation and post-Gibbs convergence diagnostics — for both pedigree and genomic (GBLUP/ssGBLUP) models.

It provides functions to:

* Write RENUMF90 parameter (`.par`) files with `write_par()`.
* Build a BLUPf90 genotype (`.geno`) file from a PLINK `.ped` with `write_geno()`.
* Process parameter files with RENUMF90 (`run_renum()`).
* Calculate EBVs through BLUP, GBLUP, and ssGBLUP with `blupf90+` (`run_blup()`, `clean_ebvs()`).
* Build/invert the genomic relationship matrix (`preGSf90`) and back-solve SNP effects for ssGWAS (`postGSf90`) with `run_pregs()` and `run_postgs()`.
* Predict direct genomic values (DGV) for new genotyped animals with `predf90` (`run_predf()`).
* Estimate heritability from the Gibbs variance components with `calc_h2()`.
* Calculate adjusted phenotypes with `predictf90` (`run_predict()`).
* Estimate variance components with `gibbsf90+` / `postgibbsf90` (`run_gibbs()`, `run_postgibbs()`).

It also provides workflow functions that incorporate these smaller functions to run a full analysis in one call:

* Run a full weighted single-step GWAS (wssGBLUP) end-to-end (renumber &rarr; genomic QC &rarr; iterated evaluation + SNP effects) with `run_gwas()`, which chains `run_renum()`, `run_pregs()`, `run_blup()` and `run_postgs()`. Plot the results with `manhattan_plot()` and `qq_plot()`.
* Run K-fold cross-validation of predictions with `run_cva()`, which runs the `run_blup()` and `run_predict()` steps on the full data and `blupf90+` on every fold, and reports predictive ability, bias and accuracy.
* Check the convergence of a Gibbs run with `mcmc_diagnostics()`, which estimates the heritability posterior, runs the CODA diagnostics, writes a PDF and text report and suggests new `run_gibbs()` settings.

### Installation

Install the development version from GitHub with `remotes`:

```R
install.packages("remotes")
remotes::install_github("Breeding-Insight/BIGf90", dependencies = TRUE)
library(BIGf90)
```

You also need the BLUPf90 executables (`renumf90`, `blupf90+`, `predictf90`, `gibbsf90+`, `postgibbsf90`, and `preGSf90`, `postGSf90` and `predf90` for genomic analyses and GWAS) in a folder you point the functions to — download them from the [BLUPF90 wiki](https://nce.ads.uga.edu/wiki/doku.php?id=start).

##### Note: BIGf90 is currently in development. Please report any bugs or issues on the GitHub Issues page. On Windows, run RStudio as administrator to avoid BLUPf90 file-permission issues.

### Getting started

See the tutorial vignette (`vignettes/BIGf90.Rmd`) for a full worked pipeline: parameter file → variance components → breeding values → cross-validation → single-step GWAS, with and without genotypes.

### Funding

BIGf90 development is supported by Breeding Insight, a USDA-funded initiative based at the University of Florida - IFAS.

## Citation

If you use BIGf90 in your research, please cite both the package and the BLUPf90 programs:

**BIGf90:** Chinchilla-Vargas J, Taniguti C, Sandercock A, Breeding Insight Team (2026). BIGf90: Interface and Workflows for Genomic Evaluation with 'BLUPF90'. R package version 1.0.0, https://github.com/Breeding-Insight/BIGf90

**BLUPF90:** Misztal, I., S. Tsuruta, D.A.L. Lourenco, I. Aguilar, A. Legarra, and Z. Vitezica. 2014. Manual for BLUPF90 family of programs. https://nce.ads.uga.edu/wiki/lib/exe/fetch.php?media=blupf90_all2.pdf

*The BLUPF90 programs are free for research, but their use should be acknowledged in publications. For commercial use, please contact Ignacy Misztal (ignacy@uga.edu) or Daniela Lourenco (danilino@uga.edu). Provide your name, company, and purpose of use in the email.*

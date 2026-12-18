<!-- badges: start -->
[![Development Status](https://img.shields.io/badge/status-active%20development-yellow)](https://github.com/Breeding-Insight/BIGf90)
[![R-CMD-check](https://github.com/Breeding-Insight/BIGf90/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Breeding-Insight/BIGf90/actions/workflows/R-CMD-check.yaml)
[![R](https://img.shields.io/badge/R-%3E%3D%204.3-blue)](https://www.r-project.org/)
[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](https://www.apache.org/licenses/LICENSE-2.0)
[![GitHub issues](https://img.shields.io/github/issues/Breeding-Insight/BIGf90)](https://github.com/Breeding-Insight/BIGf90/issues)
[![GitHub pull requests](https://img.shields.io/github/issues-pr/Breeding-Insight/BIGf90)](https://github.com/Breeding-Insight/BIGf90/pulls)
[![GitHub Release](https://img.shields.io/github/v/release/Breeding-Insight/BIGf90?include_prereleases)](https://github.com/Breeding-Insight/BIGf90/releases/latest)
<!-- badges: end -->

<div align="center">
  <img width="217" height="250" alt="BIGf90_logo" src="man/figures/BIGf90_logo.png" />
</div>

# BIGf90
### (B)reeding (I)nsight (G)enomics f90 — an R front end to the BLUPf90 programs

BIGf90 is an R package developed by [Breeding Insight](https://breedinginsight.org/) that wraps the [BLUPf90 family of programs](https://nce.ads.uga.edu/wiki/doku.php?id=start) for genetic evaluation. It provides R functions to write RENUMF90 parameter files, run the BLUPf90 modules, estimate variance components, compute (genomic) breeding values, and run full workflows that incorporate these functions, like a weighted single-step GWAS, K-fold cross-validation and post-Gibbs convergence diagnostics — for both pedigree and genomic (GBLUP/ssGBLUP) models.

### Installation

Install the development version from GitHub with `remotes`:

```R
install.packages("remotes")
remotes::install_github("Breeding-Insight/BIGf90", dependencies = TRUE)
library(BIGf90)
```

You also need the BLUPf90 executables (`renumf90`, `blupf90+`, `predictf90`, `gibbsf90+`, `postgibbsf90`, and `preGSf90`, `postGSf90` and `predf90` for genomic analyses and GWAS) in a folder you point the functions to — download them from the [BLUPF90 wiki](https://nce.ads.uga.edu/wiki/doku.php?id=start).

##### Note: BIGf90 is currently in development. Please report any bugs or issues on the GitHub Issues page. On Windows, run RStudio as administrator to avoid BLUPf90 file-permission issues.

### Main functions

| Function | Purpose |
|---|---|
| `write_par()` | Write RENUMF90 parameter (`.par`) files |
| `write_geno()` | Build a BLUPf90 genotype (`.geno`) file and marker map from a PLINK `.ped` and `.map` |
| `run_renum()` | Process parameter files with RENUMF90 |
| `run_gibbs()`, `run_postgibbs()` | Estimate variance components with `gibbsf90+` / `postgibbsf90` |
| `calc_h2()` | Estimate heritability from the Gibbs variance components |
| `run_blup()`, `clean_ebvs()` | Calculate EBVs through BLUP, GBLUP, and ssGBLUP with `blupf90+`, under the original IDs |
| `run_predict()` | Calculate adjusted phenotypes with `predictf90` |
| `run_pregs()`, `run_postgs()` | Build/invert the genomic relationship matrix (`preGSf90`) and back-solve SNP effects for ssGWAS (`postGSf90`) |
| `run_predf()` | Predict direct genomic values (DGV) for new genotyped animals with `predf90` |

It also provides workflow functions that incorporate these smaller functions to run a full analysis in one call:

| Function | Purpose |
|---|---|
| `run_gwas()` | Run a full weighted single-step GWAS (wssGBLUP) end-to-end (renumber &rarr; genomic QC &rarr; iterated evaluation + SNP effects); chains `run_renum()`, `run_pregs()`, `run_blup()` and `run_postgs()` |
| `manhattan_plot()`, `qq_plot()` | Plot the GWAS results: variance explained or p-values, and the genomic inflation factor |
| `run_cva()` | Run K-fold cross-validation of predictions: runs `run_blup()` and `run_predict()` on the full data and `blupf90+` on every fold, and reports predictive ability, dispersion, mean bias and accuracy |
| `mcmc_diagnostics()` | Check the convergence of a Gibbs run: estimates the heritability posterior, runs the CODA diagnostics, writes a PDF and text report and suggests new `run_gibbs()` settings |

### Input files

The BLUPf90 programs read space-separated text files without a header.

| Input | Format | Used by |
|---|---|---|
| Phenotypes | One row per record: animal ID, fixed effects, traits; missing values coded with a number (e.g. `-999`) | `write_par()` (`datafile`, `missing_value`) |
| Pedigree | Animal, sire, dam; unknown parent = `0` | `write_par()` (`pedigree_file`) |
| Genotypes | PLINK `.ped` (`--recode12` layout, or one dosage per SNP) and `.map`; chromosomes X, Y, XY and MT are written as 23 to 26 | `write_geno()`, then `write_par()` (`snp_file`) |
| Parameter file | RENUMF90 format, written by `write_par()` or by hand | `run_renum()`, `run_gwas()` |

```R
# Genotype file and marker map from PLINK files
write_geno(ped = "genotypes.ped", map = "genotypes.map", file = "geno.txt", map_out = "geno.mapout")

# Parameter file: contemporary group, then the animal effect (data-file column 1)
write_par(file = "model.par", datafile = "phenotypes.txt", traits = 3,
          effects = list(cg     = list(col = 2, type = "cross", class = "alpha"),
                         animal = list(col = 1, type = "cross", class = "alpha")),
          random = 1, residual_variance = 0.7, covariances = 0.3,
          pedigree_file = "pedigree.txt", missing_value = -999,
          snp_file = "geno.txt", options = "map_file geno.mapout")
run_renum("/path/to/blupf90/", raw_par_file = "model.par", output_files_dir = "renum")
```

### Documentation

* [BIGf90 manual](https://breeding-insight.github.io/BIGf90/): every function run with the BLUPf90 programs on a simulated population with known breeding values, heritabilities and QTL (source in `docs/index.Rmd`).
* Tutorial: `vignette("BIGf90")`, the steps of an analysis, with real output on a small toy data set shipped with the package.
* Help for each function in R, e.g. `?run_gwas`.

### Funding

BIGf90 development is supported by Breeding Insight, a USDA-funded initiative based at the University of Florida - IFAS.

## Citation

If you use BIGf90 in your research, please cite both the package and the BLUPf90 programs:

**BIGf90:** Chinchilla-Vargas J, Taniguti C, Sandercock A, Breeding Insight Team (2026). BIGf90: Interface and Workflows for Genomic Evaluation with 'BLUPF90'. R package version 1.0.0, https://github.com/Breeding-Insight/BIGf90

**BLUPF90:** Misztal, I., S. Tsuruta, D.A.L. Lourenco, I. Aguilar, A. Legarra, and Z. Vitezica. 2014. Manual for BLUPF90 family of programs. https://nce.ads.uga.edu/wiki/lib/exe/fetch.php?media=blupf90_all2.pdf

Run `citation("BIGf90")` in R for the citation of the version you have installed.

*The BLUPF90 programs are free for research, but their use should be acknowledged in publications. For commercial use, please contact Ignacy Misztal (ignacy@uga.edu) or Daniela Lourenco (danilino@uga.edu). Provide your name, company, and purpose of use in the email.*

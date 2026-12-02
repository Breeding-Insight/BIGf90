BIGf90 toy data set

A small simulated population and the outputs of real BLUPF90 runs on it, used by the vignette
and tests/testthat/test-toy_data.R to run the R-side steps without the BLUPF90 programs.
Built by data-raw/make_toy_data.R (seed 20261202) on 2026-12-02, R 4.5.2.
The script was drafted with Claude (AI); the data were generated and checked by the maintainer.

Population: 310 animals in 4 generations (40 founders, 90 per generation); one record on each
animal of generations 1-3 (10 set to the missing code -999); 9 contemporary groups;
180 animals (generations 2-3) genotyped for 600 SNPs on 3 chromosomes; 8 QTL on chromosomes
1 and 2 (none on 3); additive variance 0.30, residual 0.70 (h2 = 0.30).
Model: y = contemporary group (effect 1) + animal (effect 2) + e. animal_effect = 2.

raw/   pheno.txt (id cg y), ped.txt (id sire dam), toy_*.par (write_par), truth.csv (true
       breeding values), geno_slice.ped/.map (10 animals x 40 SNPs, PLINK --recode12, for write_geno)
blup/  renumf90 + blupf90+ with OPTION sol se: renf90.par, renf90.dat, renadd*.ped, renf90.inb, solutions
gibbs/ gibbsf90+ (20,000 rounds, burn-in 5,000, every 10th: 1,500 samples) + postgibbsf90 with a further
       burn-in of 5,000 rounds (postmean and postsd use the 1,000 samples of rounds 10,010-20,000):
       gibbs_samples, postmean, postsd, renf90.par
gwas/  run_gwas(iterations = 1, snp_pvalue = TRUE, windows_snp = 10): snp_sol, windows_variance
cv/    run_cva(2 runs x 5 folds, h2 from the Gibbs run): cv_results.txt

Program versions (the version line each program writes to its log; the same executables
made these outputs):
  renumf90: RENUMF90 version 1.161
  blupf90+: BLUPF90+ ver. 2.49
  gibbsf90+: GIBBSF90+ ver. 3.19
  postgibbsf90: POST-GIBBSF90 ver. 3.15
  preGSf90: preGSf90 ver. 1.24
  postGSf90: postGSf90 ver. 1.78 (Genomic Library: Dist Version 1.310)
  predictf90: PREDICTF90 ver. 1.7

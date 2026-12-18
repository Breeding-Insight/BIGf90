#' Run K-fold cross-validation analysis (CVA)
#'
#' This function runs a K-fold cross-validation analysis (CVA) using blupf90 modules.
#'
#' This function sets up and runs a K-fold cross-validation analysis (CVA) using blupf90+ and predictf90.
#' The function run_renumf90 needs to be used beforehand to process a .par file created by the user.
#' Using the phenotype corrected for all fixed effects (y*), the function reports predictive ability as the correlation between y* and the ebvs, accuracy as that correlation divided by the square-root of the narrow-sense heritability, dispersion as the slope (b1) of the regression of y* on the ebvs (expected 1; below 1 means the ebvs are over-dispersed, above 1 under-dispersed), and mean bias as the mean of y* minus the ebv over validation records (expected 0).
#' Folds are drawn over animals, not records: all records of an animal are masked together and each animal is
#' validated once per run. For each trait, the validation animals of a fold are those of its animals that have an
#' observed record for that trait; records that are missing in the data are never scored, and their y* are discarded.
#' y* is the phenotype corrected for the fixed effects only: predictf90 keeps the animal effect and every other
#' random effect in the model (e.g. permanent environment) in y*, so that the phenotypic variance of y* matches the
#' h2 used as divisor (h2 = additive variance / phenotypic variance, computed as in \code{\link{calc_h2}}). In maternal models the dam's
#' maternal effects therefore remain in y*.
#' For a multi-trait model set \code{multivariate} to the number of traits: each trait is validated in turn inside
#' the full multi-trait model and predictive ability / dispersion / mean bias / accuracy are reported per trait. By default
#' (\code{mask_traits = "all"}) all traits of the validation animals are masked, as for selection candidates without
#' records. With \code{mask_traits = "target"} only the validated trait is masked; the animal's other records then
#' inform its EBV, and with correlated residuals the y*-based accuracy is overstated.
#'
#' @param missing_value_code code used in the .par file after OPTION MISSING to indicate missing phenotype, if this option is no use, this value must be 0.
#' @param animal_effect the effect number of the animal effect: the number under RANDOM_GROUP in renf90.par,
#'   not a data-file column. Called \code{random_effect_col} before 1.1.0.
#' @param random_effect_col deprecated name of \code{animal_effect}; still accepted with a warning, and
#'   removed in BIGf90 2.0.0.
#' @param h2 estimate of narrow-sense heritability (greater than 0, at most 1). Used to calculate accuracy of ebvs. A single value when
#'   \code{multivariate = 1}; a vector with one value per trait (in trait order) when \code{multivariate > 1}.
#' @param num_runs Number of independent cross-validation runs to be performed.
#' @param num_folds Number of folds to be generated within each independent run: a whole number from 2 to the
#'   number of animals that can be tested.
#' @param multivariate number of traits in the model. Default 1 = single-trait CVA (unchanged). A value greater
#'   than 1 validates each of the traits in turn within the multi-trait model and reports results per trait.
#' @param mask_traits multi-trait only: "all" (default) masks every trait of the validation animals; "target" masks
#'   only the trait being validated (the animal's other traits stay observed).
#' @param ystar_value_cols optional integer vector giving, for each trait, the column of \code{yhat_residual} that
#'   holds that trait's corrected phenotype (y*). NULL (default) assumes trait t is in column \code{t + 1}
#'   (id in column 1); for a single trait this is column 2, as before.
#' @param genotyped_only logical (default FALSE); only relevant for genomic runs (a SNP_file in the parameter file). When FALSE (the default, matching the reference complete-data CVA), all phenotyped animals are used for TRAINING and G is built on all genotyped animals, but only genotyped animals are TESTED (placed in the CV folds). When TRUE, the analysis is restricted to animals that have BOTH a genotype and a phenotype: phenotyped-only records are dropped from training and genotyped-only animals are removed from the genotype file, so G is built on the intersection. Ignored for pedigree-only runs.
#' @param output_table_name Name of the final tab-separated out-up file. This field should be in quotes "".
#' @param path_2_execs path to a folder that holds all blupf90 executables that ill be used (blupf90+,predictf90). This field should be in quotes "".
#' @param input_files_dir directory containing files renf90.par renf90.fields renf90.inb renf90.tables renf90.dat
#' @param output_files_dir path to directory to store the output files. The results table goes here, the
#'   full-data blupf90+ and predictf90 run (solutions, yhat_residual and, for genomic models, Gi and the
#'   cleaned SNPs) to its \code{full_data} folder, and each fold to \code{run<r>/fold<f>}
#'   (\code{trait<t>/run<r>/fold<f>} with several traits). \code{input_files_dir} is only read: nothing in
#'   it is written, overwritten or moved.
#' @param seed set seed for the stochastic process
#' @param verbose logical defining if information will be printed on the console
#'
#' @return (invisibly) a list with \code{summary} (averages over runs) and \code{runs} (one row per run),
#'   data frames of predictive ability, dispersion (b1), mean bias and accuracy of the ebvs (per trait when
#'   multivariate > 1) at full precision, and \code{file}, the path of the results file. The file and the
#'   console show the values rounded to 3 decimals; averages are taken before rounding. The same tables are written to
#'   \code{output_table_name} in \code{output_files_dir} (space-separated, with the parameters used). Versions
#'   before 1.1.0 labelled the dispersion slope "bias" and returned nothing.
#' @import dplyr
#' @examples
#' ## CVA with 5 independent runs dividing the data into 10 folds.
#' \dontrun{
#' run_cva(path_2_execs = "/path/to/bf90_execs/",
#'         missing_value_code = -999,
#'         animal_effect = 3,
#'         h2 = 0.5,
#'         num_runs = 5,
#'         num_folds = 10,
#'         output_table_name = "example_run",
#'         input_files_dir = ".",
#'         output_files_dir = ".")
#' }
#'
#' @export
run_cva <- function(missing_value_code = NULL,
                    animal_effect = NULL,
                    h2 = NULL,
                    num_runs = NULL,
                    num_folds = NULL,
                    multivariate = 1,
                    mask_traits = c("all", "target"),
                    ystar_value_cols = NULL,
                    path_2_execs = ".",
                    input_files_dir = ".",
                    output_files_dir = ".",
                    output_table_name = NULL,
                    genotyped_only = FALSE,
                    seed = 101919,
                    verbose = TRUE,
                    random_effect_col = NULL) {

  if(!is.null(random_effect_col)){                          # 1.0 name (PK-5)
    if(!is.null(animal_effect)) stop("Give 'animal_effect' only; 'random_effect_col' is its deprecated name.")
    animal_effect <- .deprecated_arg(random_effect_col, "random_effect_col", fun = "run_cva")
  }

  input_files_dir <- normalizePath(input_files_dir)

  # Checks
  output_files_dir <- normalizePath(output_files_dir)
  if(file.exists(output_files_dir)){
    check_files <- list.files(output_files_dir)
    if(length(check_files) > 0) warning(paste("Directory", output_files_dir, "is not empty. Some files may be replaced."))
  } else {
    stop(paste("Directory", output_files_dir, "does not exist. Create it before running the function."))
  }

  if(is.null(missing_value_code)) stop("Specify missing_value_code")
  if(is.null(animal_effect)) stop("Specify animal_effect")
  if(is.null(h2)) stop("Specify h2")
  if(is.null(num_runs)) stop("Specify num_runs")
  if(is.null(num_folds)) stop("Specify num_folds")
  whole <- function(x, min) length(x) == 1 && is.numeric(x) && is.finite(x) && x == round(x) && x >= min   # CV-16
  if(!whole(num_runs, 1))  stop("'num_runs' must be a whole number >= 1.")
  if(!whole(num_folds, 2)) stop("'num_folds' must be a whole number >= 2.")
  if(!is.numeric(h2) || anyNA(h2) || any(h2 <= 0 | h2 > 1)) stop("'h2' must be greater than 0 and at most 1.")

  # Multi-trait bookkeeping. multivariate = number of traits; single-trait (=1) is the t = 1 special case.
  n_traits <- as.integer(multivariate)
  if(is.na(n_traits) || n_traits < 1) stop("'multivariate' must be a positive integer (number of traits).")
  traits <- seq_len(n_traits)
  if(length(h2) != n_traits) stop("Provide one h2 per trait: length(h2) = ", length(h2), " but multivariate = ", n_traits, ".")
  if(is.null(ystar_value_cols)) ystar_value_cols <- traits + 1L    # trait t -> yhat_residual column t + 1 (col 2 for a single trait)
  if(length(ystar_value_cols) != n_traits) stop("'ystar_value_cols' must have one column per trait.")
  mask_traits <- match.arg(mask_traits)
  if(n_traits > 1 && mask_traits == "target")
    warning("mask_traits = \"target\": the validation animals' other traits stay observed. With correlated ",
            "residuals this overstates the y*-based accuracy; use \"all\" to mimic animals without records.")
  if (!file.exists(file.path(input_files_dir,"renf90.par"))) stop("File 'renf90.par' not found at: ", input_files_dir)
  if (!file.exists(file.path(input_files_dir,"renf90.fields"))) stop("File 'renf90.fields' not found at: ", input_files_dir)
  if (!file.exists(file.path(input_files_dir,"renf90.tables"))) stop("File 'renf90.tables' not found at: ", input_files_dir)
  if (!file.exists(file.path(input_files_dir,"renf90.dat"))) stop("File 'renf90.dat' not found at: ", input_files_dir)

  # Check files in the parameter files
  parfile <- readLines(file.path(input_files_dir,"renf90.par"))

  par_traits <- suppressWarnings(base::as.integer(base::trimws(parfile[base::grep("^\\s*NUMBER_OF_TRAITS", parfile)[1] + 1])))
  if(!base::is.na(par_traits) && par_traits != n_traits)
    stop("renf90.par has ", par_traits, " trait(s) but multivariate = ", n_traits, ". Set multivariate to the number of traits.")

  # Column of the animal id in renf90.dat (and in the phenotype frame, after dropping renf90.dat's leading
  # blank column), read from EFFECTS: POSITIONS_IN_DATAFILE in renf90.par (CV-3). It used to be computed as
  # n_traits + animal_effect, which is wrong when renf90.dat holds weights or other extra columns.
  id_pos <- .par_effect_column(parfile, animal_effect)

  # Random effects of the model (CV-8): every effect number listed under a RANDOM_GROUP. predictf90 keeps
  # them all in y*, so y* is corrected for the fixed effects only and its variance matches h2's denominator.
  keep_effects <- base::unique(c(animal_effect, .par_random_effects(parfile)))

  # Compare the h2 supplied with the h2 implied by the starting variances in renf90.par, computed as in
  # calc_h2() (one per trait; direct-maternal covariances included as in Willham 1972).
  par_h2 <- tryCatch({
    vc <- .read_par_vc(parfile)
    .h2_from_vc(vc$values, vc$desc, animal_effect)$h2[1, ]
  }, error = function(e) NULL)
  if(!is.null(par_h2) && base::length(par_h2) == n_traits && all(is.finite(par_h2)) &&
     any(abs(par_h2 - h2) > 0.02))
    warning("h2 = ", paste(h2, collapse = ", "), " but the variances in renf90.par imply h2 = ",
            paste(round(par_h2, 3), collapse = ", "),
            " (see calc_h2() for the formula). Accuracy is computed with the h2 you supplied.")

  # Genotype file: the token after "OPTION SNP_file" (CV-9; the last token could be the XrefID file, and
  # trailing spaces gave ""), read from the renf90.par folder unless the path is absolute.
  snp_file_name <- .par_option_value(parfile, "SNP_file")
  if(!is.null(snp_file_name)) {
    snp_path <- .resolve_in(input_files_dir, snp_file_name)
    if(!file.exists(snp_path)) stop(paste("File", snp_path, "named by OPTION SNP_file in",
                                          file.path(input_files_dir, "renf90.par"), "does not exist."))
    snp_file_name <- normalizePath(snp_path)
  }

  # cleaned-SNP and saved G-inverse filenames (built once on the full data, reused per fold)
  if(!is.null(snp_file_name)){
    snp_base  <- base::basename(snp_file_name)      # e.g. sealice_match.geno
    clean_snp <- base::paste0(snp_base, "_clean")   # produced by saveCleanSNPs
  }

  # Pedigree / relationship files named under FILE in renf90.par (CV-4). Every RANDOM_GROUP has a FILE
  # line, but diagonal random effects (e.g. permanent environment) leave it empty, so only non-empty
  # names are kept. All of them are linked into every fold folder. character(0) when there are none.
  renf90_ped_name <- base::character(0)
  for(nm in par_random_files(parfile)) {
    p <- if(base::grepl("^(/|[A-Za-z]:)", nm)) nm else file.path(input_files_dir, nm)
    if(!file.exists(p)) stop("File ", p, " named under FILE in ", file.path(input_files_dir, "renf90.par"),
                             " does not exist.")
    renf90_ped_name <- c(renf90_ped_name, normalizePath(p))
  }

  if(is.null(output_table_name)) stop("Define output table name.")

  # set seed for reproducibility
  base::set.seed(seed)

  path_2_execs <- normalizePath(path_2_execs)

  # Inform parameters and directories set
  if(verbose){
    cat("Parameters set:\n",
        "  missing_value_code = ", missing_value_code,"\n",
        "  animal_effect = ", animal_effect,"\n",
        "  h2 = ", paste(h2, collapse = " "),"\n",
        "  multivariate (n traits) = ", n_traits,"\n",
        "  mask_traits = ", mask_traits, "\n",
        "  num_runs = ", num_runs,"\n",
        "  num_folds =", num_folds,"\n",
        "Directories:\n",
        "  input files:", input_files_dir, "\n",
        "  output files:", output_files_dir, "\n",
        "  executable files:", path_2_execs)
  }

  # define working directory
  wd_path <- base::getwd()
  on.exit(setwd(wd_path), add = TRUE)   # restore the working directory even if the function errors

  #Assign .exes or not based on OS
  if (.Platform$OS.type == "unix") {
    predict = "predictf90"
    blup = "blupf90+"
  } else if (.Platform$OS.type == "windows") {
    predict = "predictf90.exe"
    blup = "blupf90+.exe"
  }

  # Run BF90 programs for the whole dataset. input_files_dir is only read (review finding CV-12): the
  # full-data blupf90+ / predictf90 run and every working file go to <output_files_dir>/full_data. They
  # used to be written in input_files_dir, so the user's own solutions (and yhat_residual, Gi, ...) there
  # were overwritten by this run - with genotyped_only = TRUE, a run on the genotyped animals only - and
  # then moved to output_files_dir, and renf90_blup.par, renf90_geno.dat, cv_geno.geno were left behind.
  full_dir <- file.path(output_files_dir, "full_data")
  if(!dir.exists(full_dir)) dir.create(full_dir, recursive = TRUE)
  setwd(input_files_dir)

  # --- Genotyped-animal handling (genomic runs) -------------------------------
  # Default: only genotyped animals are TESTED (put in folds); all phenotyped
  # animals stay in TRAINING. With genotyped_only = TRUE only genotyped+phenotyped
  # animals are kept: phenotyped-only records and genotyped-only individuals (in the
  # genotype file) are both removed, so training, testing and G use the intersection.
  swap_datafile <- function(par_lines, new_dat)            # point DATAFILE at a filtered data file
    .par_set_keyword_value(par_lines, "DATAFILE", new_dat)
  geno_ids       <- NULL
  data_file_name <- "renf90.dat"
  cv_snp         <- if(!is.null(snp_file_name)) snp_base else NULL   # genotype file to use (default: the original)
  if(!is.null(snp_file_name)){
    xref <- base::paste0(snp_base, "_XrefID")                        # renumf90: renumbered <-> original genotyped IDs
    if(base::file.exists(xref)){
      xref_tab <- utils::read.table(xref, header = FALSE, stringsAsFactors = FALSE)   # V1 renumbered, V2 original
      geno_ids <- base::as.character(xref_tab[[1]])
      dat_tab  <- utils::read.table("renf90.dat", header = FALSE)        # any whitespace (CV-11); same row order as readLines
      dat_id   <- base::as.character(dat_tab[[id_pos]])                  # animal id per phenotype record
      is_geno  <- dat_id %in% geno_ids
      n_pheno  <- base::length(dat_id)
      n_used   <- base::sum(is_geno)                                 # genotyped + phenotyped (used for testing)
      n_phenoonly <- n_pheno - n_used                               # phenotyped, no genotype
      n_genoonly  <- base::sum(!(geno_ids %in% base::unique(dat_id)))  # genotyped, no phenotype

      # Report how many records are used vs not used
      info <- base::paste0("run_cva (genomic): of ", n_pheno, " phenotype records, ", n_used,
                           if(genotyped_only) " are genotyped and used for training and testing" else " are genotyped and used for testing",
                           "; ", n_phenoonly, " phenotyped records have no genotype (",
                           if(genotyped_only) "dropped" else "kept for training, not tested",
                           "); ", n_genoonly, " genotyped animals have no phenotype (",
                           if(genotyped_only) "removed from the genotypes" else "used in G only", ").")
      if(n_phenoonly > 0 || (genotyped_only && n_genoonly > 0)) base::warning(info) else if(verbose) base::message(info)

      if(genotyped_only){
        pheno_renum <- base::unique(dat_id[is_geno])                 # renumbered ids of genotyped + phenotyped animals
        base::writeLines(base::readLines("renf90.dat")[is_geno], file.path(full_dir, "renf90_geno.dat"))   # their records only
        data_file_name <- "renf90_geno.dat"
        if(n_genoonly > 0){                                          # drop genotyped-but-not-phenotyped from the genotypes
          kx        <- base::as.character(xref_tab[[1]]) %in% pheno_renum
          keep_orig <- base::as.character(xref_tab[[2]][kx])
          gl        <- base::readLines(snp_file_name)
          gid       <- base::sub("[[:space:]].*$", "", base::trimws(gl))              # first field = original id
          base::writeLines(gl[gid %in% keep_orig], file.path(full_dir, "cv_geno.geno"))
          utils::write.table(xref_tab[kx, , drop = FALSE], file.path(full_dir, "cv_geno.geno_XrefID"),
                             row.names = FALSE, col.names = FALSE, quote = FALSE)
          cv_snp <- "cv_geno.geno"
        }
      }
      clean_snp <- base::paste0(cv_snp, "_clean")                    # reflect the genotype file actually used
    } else {
      base::warning("Genotype cross-reference '", xref, "' not found in ", input_files_dir,
                    "; testing on all phenotyped animals. Run run_renum() to create it.")
    }
  } else if(genotyped_only){
    base::message("run_cva: 'genotyped_only = TRUE' ignored - no SNP_file (pedigree-only run).")
  }

  # Inputs of the full-data run in full_dir: linked when the programs only read them (data, pedigree,
  # genotypes), copied when a program might write a file of that name (files named in OPTION lines, and
  # Gi / GimA22i for OPTION readGInverse), so nothing can be written through a link into input_files_dir.
  links <- c(file.path(input_files_dir, c("renf90.dat", "renf90.fields", "renf90.tables", "renf90.inb")),
             renf90_ped_name)
  link_to <- base::basename(links)
  if(!is.null(snp_file_name)){
    snp_par <- base::basename(.par_option_value(parfile, "SNP_file"))      # the name renf90.par uses
    links   <- c(links, snp_file_name, file.path(input_files_dir, base::paste0(snp_base, "_XrefID")))
    link_to <- c(link_to, snp_par, base::paste0(snp_base, "_XrefID"))
  }
  keep    <- base::file.exists(links)
  .link_or_copy(links[keep], file.path(full_dir, link_to[keep]))
  opt     <- parfile[base::grepl("^\\s*OPTION\\s", parfile)]
  tokens  <- base::unlist(base::strsplit(base::trimws(base::sub("^\\s*OPTION\\s+\\S+", "", opt)), "\\s+"))
  tokens  <- base::unique(tokens[base::nzchar(tokens) & !base::grepl("[/\\\\]", tokens)])
  if(any(base::grepl("readGInverse|readGimA22i", opt, ignore.case = TRUE))) tokens <- c(tokens, "Gi", "GimA22i", "A22i")
  copies  <- file.path(input_files_dir, base::setdiff(tokens, link_to))
  copies  <- copies[base::file.exists(copies) & !base::dir.exists(copies)]
  for(f in copies) {                                                       # replace, never copy onto a link
    to <- file.path(full_dir, base::basename(f))
    if(base::file.exists(to) || base::nzchar(base::Sys.readlink(to))) base::unlink(to)
    if(!base::file.copy(f, to, copy.date = TRUE)) stop("run_cva: could not copy ", f, " to ", full_dir, ".")
  }
  base::writeLines(parfile, file.path(full_dir, "renf90.par"))

  # For genomic analyses, make sure the G-inverse (Gi) and cleaned SNPs are saved on
  # this full-data run so every fold can reuse them (built once here).
  blup_parfile <- "renf90.par"
  if(!is.null(snp_file_name)){
    blup_par <- parfile
    if(data_file_name != "renf90.dat") blup_par <- swap_datafile(blup_par, data_file_name)
    if(!is.null(cv_snp) && cv_snp != snp_base) blup_par <- .par_set_option(blup_par, "SNP_file", cv_snp)  # build G on the intersection genotypes
    if(!any(base::grepl("saveGInverse",  blup_par))) blup_par <- c(blup_par, "OPTION saveGInverse")
    if(!any(base::grepl("saveCleanSNPs", blup_par))) blup_par <- c(blup_par, "OPTION saveCleanSNPs")
    base::writeLines(blup_par, file.path(full_dir, "renf90_blup.par"))
    blup_parfile <- "renf90_blup.par"
  }

  # predictf90 on a copy of renf90.par that adjusts the phenotype for the FIXED effects only: the animal
  # effect and every other random effect are listed in include_effects, so they stay in y* (CV-8).
  # Previously only the animal effect was kept, so y* lost the full-data PE (and other random) solutions,
  # which used the validation records themselves, and r / sqrt(h2) overstated accuracy.
  predict_par <- parfile
  if(data_file_name != "renf90.dat") predict_par <- swap_datafile(predict_par, data_file_name)
  predict_par <- c(predict_par, base::paste("OPTION include_effects", base::paste(keep_effects, collapse = " ")))
  base::writeLines(predict_par, file.path(full_dir, "renf90_predict.par"))

  # Full-data blupf90+ and predictf90 in full_dir; stop if either fails or writes no new output (U-1, CV-5)
  setwd(full_dir)
  w_blup <- .run_bf90(file.path(path_2_execs, blup), args = blup_parfile, logfile = "run_blup.log", expect = "solutions")
  .run_bf90(file.path(path_2_execs, predict), args = "renf90_predict.par", logfile = "run_predict.log",
            expect = "yhat_residual")
  setwd(input_files_dir)

  # Genomic: every fold reuses the G-inverse and cleaned SNPs of this run, so they must be new
  if(!is.null(snp_file_name)){
    need <- c("Gi", clean_snp, base::paste0(clean_snp, "_XrefID"))
    if(length(base::setdiff(need, w_blup)))
      stop("run_cva: blupf90+ did not write ", paste(base::setdiff(need, w_blup), collapse = ", "), " in ", full_dir,
           "; the folds need them (OPTION saveGInverse and saveCleanSNPs).")
  }

  # Prepare files for each BLUP run
  renf90 <- base::readLines(paste0("renf90.par"))
  #ped_file <- dirname(renf90_ped_name)
  fields_file <- base::readLines(paste0("renf90.fields"))
  tables_file <- base::readLines(paste0("renf90.tables"))

  # Genomic: point each fold at the G-inverse + cleaned SNPs built on the full data,
  # so folds skip genotype QC and G construction (identical results, much faster).
  if(!is.null(snp_file_name)){
    renf90 <- base::gsub("saveGInverse",  "readGInverse",       renf90, fixed = TRUE)
    renf90 <- base::gsub("saveCleanSNPs", "no_quality_control", renf90, fixed = TRUE)
    if(!any(base::grepl("readGInverse",       renf90))) renf90 <- c(renf90, "OPTION readGInverse")
    if(!any(base::grepl("no_quality_control", renf90))) renf90 <- c(renf90, "OPTION no_quality_control")
    renf90 <- .par_set_option(renf90, "SNP_file", clean_snp)          # whole line: the file linked into each fold (CV-10)
    renf90 <- renf90[!base::grepl("map_file", renf90, ignore.case = TRUE)]   # folds run plain BLUP; the SNP map is not needed
    reuse_files <- base::file.path(full_dir, c("Gi", clean_snp, base::paste0(clean_snp, "_XrefID")))
  } else reuse_files <- NULL

  # Read and preprocess the phenotype data
  # Training set (all animals, or genotyped-only when genotyped_only = TRUE). Fields are split on any
  # whitespace (CV-11): sep = " " assumed exactly one leading space and single spaces, and any other
  # spacing shifted every column (traits and animal IDs).
  bf90_phenos <- utils::read.table(if(data_file_name == "renf90.dat") "renf90.dat" else file.path(full_dir, data_file_name),
                                   header = FALSE)

  # Pool of animals eligible to be TESTED (masked): genotyped animals for genomic
  # runs, all animals for pedigree-only runs. Non-genotyped animals are never
  # masked, so they always stay in the training set.
  fold_pool <- bf90_phenos
  if(!is.null(geno_ids))
    fold_pool <- fold_pool[base::as.character(fold_pool[[id_pos]]) %in% geno_ids, , drop = FALSE]

  # Which records carry an OBSERVED phenotype, per trait (missing = NA or missing_value_code).
  is_observed <- function(x) !base::is.na(x) & x != missing_value_code
  observed    <- base::lapply(traits, function(t) is_observed(bf90_phenos[[t]]))   # one logical vector per trait

  # Folds are drawn over ANIMALS, not records (CV-2): every record of an animal is in the same fold,
  # so each animal is masked and validated once per run, and a fold holds ~1/num_folds of the animals.
  # Only animals with at least one observed trait in the pool are eligible. The same animal
  # partition is reused for every trait.
  pool_has_obs <- base::Reduce(`|`, base::lapply(traits, function(t) is_observed(fold_pool[[t]])))
  pool_ids     <- base::unique(fold_pool[[id_pos]][pool_has_obs])
  if(base::length(pool_ids) < num_folds)                                          # CV-16
    stop("num_folds = ", num_folds, " but only ", base::length(pool_ids), " animals can be tested",
         if(!is.null(geno_ids)) " (genotyped, with an observed record)" else " (with an observed record)", ".")
  folds <- base::lapply(base::seq_len(num_runs), function(r) animal_folds(pool_ids, num_folds))

  # y* (corrected phenotype) for every trait, read once from the full-data predictf90 output
  corrected_all <- utils::read.table(file.path(full_dir, "yhat_residual"), header = FALSE)

  # ---- Per-trait cross-validation (single-trait = the t = 1 special case) ----
  all_runs   <- base::list()   # per-run rows, tagged with Trait when multi-trait
  all_avgs   <- base::list()   # averaged rows

  for (ti in seq_along(traits)) {
    t     <- traits[ti]
    h2_t  <- h2[ti]
    ycol  <- ystar_value_cols[ti]
    tprefix <- if(n_traits == 1) "" else base::sprintf("trait%d/", t)   # keep run%d/fold%d layout for single trait

    if(verbose && n_traits > 1) base::cat(base::sprintf("\n=== Validating trait %d (h2 = %s) ===\n", t, h2_t))

    # Mask the fold animals' records (CV-6): every trait by default (mask_traits = "all"), so the validation
    # animals are like selection candidates without records; only trait t with mask_traits = "target".
    mask_cols    <- if(mask_traits == "all") traits else t
    mutated_data <- base::lapply(folds, function(f)
      base::lapply(1:num_folds, function(i) {
        p   <- bf90_phenos
        hit <- p[[id_pos]] %in% f[[i]]
        for(mc in mask_cols) p[[mc]] <- base::ifelse(hit, missing_value_code, p[[mc]])
        p
      }))

    # Validation animals for trait t (CV-1): the fold's animals that have an OBSERVED trait-t record.
    # They come from the fold assignment, never from scanning the fold file for the missing code, so
    # animals whose trait t was already missing in the data are not scored.
    obs_ids_t <- base::unique(bf90_phenos[[id_pos]][observed[[ti]]])
    test_ids  <- base::lapply(folds, function(f) base::lapply(f, function(ids) ids[ids %in% obs_ids_t]))
    if(verbose)
      base::cat(base::sprintf("  trait %d: %d of %d fold animals have an observed record and are validated per run\n",
                              t, base::length(obs_ids_t[obs_ids_t %in% pool_ids]), base::length(pool_ids)))

    base::setwd(output_files_dir)
    for (run in 1:num_runs) {
      for (fold in 1:num_folds) {
        dir_path <- base::paste0(tprefix, base::sprintf("run%d/fold%d", run, fold))
        create_cv_datasets(run, fold,
                           data_frame      = mutated_data[[run]][[fold]],
                           dir_path        = dir_path,
                           renf90          = renf90,
                           renf90_ped_name = renf90_ped_name,
                           input_files_dir = input_files_dir,
                           reuse_files     = reuse_files)
      }
    }

    # Run BLUPf90+ for each fold and collect this trait's EBVs for the masked animals
    ebvs_for_cv_runs <- base::list()
    for (run in 1:num_runs) {
      ebvs_for_cv_list <- base::list()
      for (fold in 1:num_folds) {
        base::setwd(base::file.path(output_files_dir, base::paste0(tprefix, base::sprintf("run%d/fold%d", run, fold))))
        logfile <- base::sprintf("blup_fold%d_run%d.log", fold, run)
        .run_bf90(file.path(path_2_execs, blup), args = base::sprintf("renf90_run%d_fold%d.par", run, fold),
                  logfile = logfile, expect = "solutions",
                  hint = base::sprintf("Fold folder: %s", base::getwd()))

        # Validation animals of this fold for trait t, fixed before the run (CV-1); saved for traceability
        masked_ids <- test_ids[[run]][[fold]]
        base::writeLines(base::as.character(masked_ids), base::sprintf("test_ids_run%d_fold%d.txt", run, fold))

        # solutions: 1 trait, 2 effect, 3 level (renumbered id), 4 solution
        ebvs_for_cv <- utils::read.table("solutions", header = FALSE, skip = 1) %>%
          dplyr::filter(V1 == t & V2 == animal_effect & V3 %in% masked_ids) %>%
          dplyr::select(3, 4)

        ebvs_for_cv_list[[fold]] <- ebvs_for_cv
        utils::write.table(ebvs_for_cv, file = base::sprintf("ebvs_for_cv_run%d_fold%d.dat", run, fold), row.names = FALSE, col.names = TRUE, quote = FALSE)
      }
      ebv_run <- base::do.call(base::rbind, ebvs_for_cv_list)
      if(base::anyDuplicated(ebv_run$V3))                                # each animal is validated once per run
        stop("run_cva: an animal was validated more than once in run ", run, " (trait ", t, ").")
      ebvs_for_cv_runs[[base::sprintf("ebvs_for_cv_run%d", run)]] <- ebv_run
    }
    base::setwd(output_files_dir)

    # This trait's corrected phenotype (id, y*), for records with an OBSERVED trait-t phenotype only (CV-1).
    # predictf90 adjusts a missing code like a real phenotype, so y* from missing records must be dropped.
    # yhat_residual has one line per data record in data-file order; the animal IDs are checked so that
    # a mismatch stops the analysis instead of silently pairing the wrong rows.
    if(base::nrow(corrected_all) != base::nrow(bf90_phenos) ||
       !base::isTRUE(base::all(corrected_all[[1]] == bf90_phenos[[id_pos]])))
      stop("run_cva: yhat_residual (", base::nrow(corrected_all), " rows) does not line up record by record with ",
           data_file_name, " (", base::nrow(bf90_phenos), " rows); cannot tell which y* come from missing records.")
    corrected_phenos <- corrected_all[observed[[ti]], c(1, ycol)]
    base::colnames(corrected_phenos) <- c("V1", "V2")

    ystar_correlations <- base::numeric(num_runs)
    dispersion_list    <- base::numeric(num_runs)   # slope b1 of y* on EBV (CV-7; was labelled "bias")
    mean_bias_list     <- base::numeric(num_runs)   # mean(y* - EBV) over validation records (CV-7)
    accuracy_list      <- base::numeric(num_runs)

    for (i in 1:num_runs) {
      ystar <- dplyr::inner_join(ebvs_for_cv_runs[[base::sprintf("ebvs_for_cv_run%d", i)]], corrected_phenos, by = c("V3" = "V1"))
      if(base::nrow(ystar) < 3) {
        base::warning("run_cva: fewer than 3 validation records for trait ", t, " in run ", i, "; metrics set to NA.")
        ystar_correlations[i] <- dispersion_list[i] <- mean_bias_list[i] <- accuracy_list[i] <- NA_real_
        next
      }
      ystar_correlations[i] <- stats::cor(ystar$V4, ystar$V2)          # unrounded; rounded only for the file (CV-14)

      # Dispersion (CV-7): slope b1 of the corrected phenotype (V2) on the EBV (V4); 1 = no dispersion bias,
      # < 1 = EBVs over-dispersed, > 1 = under-dispersed. Mean bias: mean of y* minus EBV (0 = unbiased level).
      model <- stats::lm(V2 ~ V4, data = ystar)
      dispersion_list[i] <- unname(stats::coefficients(model)["V4"])
      mean_bias_list[i]  <- base::mean(ystar$V2 - ystar$V4)

      accuracy_list[i] <- ystar_correlations[i] / base::sqrt(h2_t)
    }

    # Per-run and averaged results for this trait
    res_runs <- base::data.frame(
      Metric = rep(c("predictive ability", "dispersion (b1)", "mean bias", "accuracy"), each = num_runs),
      Run    = paste("Run", rep(1:num_runs, times = 4)),
      Value  = c(ystar_correlations, dispersion_list, mean_bias_list, accuracy_list)
    )
    res_avg <- base::data.frame(
      Metric = c("predictive ability", "dispersion (b1)", "mean bias", "accuracy"),
      Run    = "Average",
      Value  = c(base::mean(ystar_correlations), base::mean(dispersion_list),
                 base::mean(mean_bias_list), base::mean(ystar_correlations) / base::sqrt(h2_t))
    )
    if(n_traits > 1) { res_runs <- base::cbind(Trait = t, res_runs); res_avg <- base::cbind(Trait = t, res_avg) }
    all_runs[[ti]] <- res_runs
    all_avgs[[ti]] <- res_avg

    if(verbose && n_traits > 1)
      base::cat(base::sprintf("  trait %d -> predictive ability %.3f | dispersion (b1) %.3f | mean bias %.3f | accuracy %.3f\n",
                              t, base::mean(ystar_correlations), base::mean(dispersion_list), base::mean(mean_bias_list),
                              base::mean(ystar_correlations) / base::sqrt(h2_t)))
  }

  verbose_results <- base::do.call(base::rbind, all_runs)
  summary_data    <- base::do.call(base::rbind, all_avgs)
  # Averages are taken over unrounded values; the file and the console show 3 decimals (CV-14),
  # and the returned tables keep full precision.
  round3 <- function(d) { d$Value <- base::round(d$Value, 3); d }

  # Open the output file for writing (in output_files_dir, the working folder here)
  output_file <- file(output_table_name, "w")

  # Write the parameters to the file
  writeLines("***** Parameters used for CV Analysis *****", output_file)
  writeLines(paste("  missing_value_code =", missing_value_code), output_file)
  writeLines(paste("  animal_effect =", animal_effect), output_file)
  writeLines(paste("  h2 =", paste(h2, collapse = " ")), output_file)
  writeLines(paste("  multivariate (n traits) =", n_traits), output_file)
  writeLines(paste("  mask_traits =", mask_traits), output_file)
  writeLines(paste("  y* keeps effects =", paste(keep_effects, collapse = " ")), output_file)
  writeLines(paste("  num_runs =", num_runs), output_file)
  writeLines(paste("  num_folds =", num_folds), output_file)

  # Write section title and detailed per-run results
  writeLines("\n***** Predictive Ability, Dispersion, Mean Bias and Accuracy Per Run *****", output_file)
  utils::write.table(round3(verbose_results), file = output_file, row.names = FALSE, quote = FALSE, append = TRUE)

  # Write section title and summary results
  writeLines("\n***** Predictive Ability, Dispersion, Mean Bias and Accuracy Results (Averages) *****", output_file)
  utils::write.table(round3(summary_data), file = output_file, row.names = FALSE, quote = FALSE, append = TRUE)

  # Close the output file
  close(output_file)
  output_path <- normalizePath(output_table_name)

  # Print the results per run if verbose is TRUE
  if (verbose) {
    base::cat("\n*****Predictive Ability, Dispersion, Mean Bias and Accuracy Per Run*****\n")
    print(round3(verbose_results), row.names = FALSE)
  }

  # Print out summarized results regardless of Verbose
  base::cat("\n*****Predictive Ability, Dispersion, Mean Bias and Accuracy Results*****\n")
  print(round3(summary_data), row.names = FALSE)

  # Set the working directory back to the original path
  setwd(wd_path)
  invisible(list(summary = summary_data, runs = verbose_results, file = output_path))
}

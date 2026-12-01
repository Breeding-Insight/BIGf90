## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## External software

'BIGf90' runs the 'BLUPF90' programs (renumf90, blupf90+, gibbsf90+,
postgibbsf90, predictf90, preGSf90, postGSf90 and predf90). These programs are
free for research but are not distributed with the package, so they are listed
in SystemRequirements and users download them from
<https://nce.ads.uga.edu/wiki/doku.php?id=start>.

* Examples of the functions that run these programs, or that read the files
  these programs write, are wrapped in \dontrun{} because the programs are not
  available on the CRAN machines.
* write_par(), write_geno(), manhattan_plot() and qq_plot() have runnable
  examples that write only to tempdir().
* The tests check the input validation of the wrappers and the plotting and
  file-writing functions; they do not run the 'BLUPF90' programs.
* No function writes to the working directory by default: the functions that
  write files need a directory or file name from the user.

## AI assistance

This version was developed with AI assistance; all code has been reviewed by a
human.

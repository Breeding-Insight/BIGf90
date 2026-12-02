# Windows-safe file handling (review findings U-5, RR-5, RR-6). Symbolic links need admin rights
# or Developer Mode on Windows; there the helpers fall back to hard links, then to copies.

new_dir <- function() { d <- tempfile(); dir.create(d); normalizePath(d) }
no_link <- list(function(from, to) FALSE, function(from, to) FALSE)   # what Windows without rights returns

test_that(".link_or_copy links where it can and copies when links fail", {
  d <- new_dir()
  src <- file.path(d, "renf90.fields"); writeLines(c("a", "b"), src)
  dir.create(file.path(d, "fold1")); dir.create(file.path(d, "fold2"))

  .link_or_copy(src, file.path(d, "fold1", "renf90.fields"))
  expect_identical(readLines(file.path(d, "fold1", "renf90.fields")), c("a", "b"))

  .link_or_copy(src, file.path(d, "fold2", "renf90.fields"), linkers = no_link)
  to <- file.path(d, "fold2", "renf90.fields")
  expect_identical(readLines(to), c("a", "b"))
  expect_identical(Sys.readlink(to), "")                         # a real copy, not a link
})

test_that(".link_or_copy replaces an old link without writing through it", {
  skip_on_os("windows")                                          # needs a symbolic link to start from
  d <- new_dir()
  old_src <- file.path(d, "Gi_old"); writeLines("old", old_src)
  src     <- file.path(d, "Gi");     writeLines(as.character(1:5), src)
  to <- file.path(d, "fold", "Gi"); dir.create(dirname(to))
  file.symlink(old_src, to)                                      # left over from an earlier run
  # a copy written through the old link would overwrite Gi_old (file.copy opens `to` first)
  .link_or_copy(src, to, linkers = no_link)
  expect_identical(readLines(old_src), "old")
  expect_identical(readLines(to), as.character(1:5))
  # a second call on the same folder is harmless and leaves the source alone
  expect_silent(.link_or_copy(src, to))
  expect_identical(readLines(src), as.character(1:5))
})

test_that(".link_or_copy stops on a missing source and uses absolute link targets", {
  d <- new_dir()
  expect_error(.link_or_copy(file.path(d, "nope"), file.path(d, "x")), "does not exist")
  skip_on_os("windows")
  old <- setwd(d); on.exit(setwd(old), add = TRUE)
  writeLines("z", "f.txt"); dir.create("sub")
  .link_or_copy("f.txt", file.path("sub", "f.txt"))    # relative source
  expect_identical(readLines(file.path("sub", "f.txt")), "z")    # would dangle with a relative target
})

test_that(".move_file copies and deletes when the rename fails (another drive)", {
  d <- new_dir()
  dir.create(file.path(d, "out"))
  f <- file.path(d, "solutions"); writeLines("1 2 3 0.5", f)
  .move_file(f, file.path(d, "out", "solutions"), renamer = function(from, to) FALSE)
  expect_false(file.exists(f))
  expect_identical(readLines(file.path(d, "out", "solutions")), "1 2 3 0.5")
  # moving a file onto itself (output folder = run folder) leaves it in place
  g <- file.path(d, "out", "solutions")
  .move_file(g, file.path(d, "out", ".", "solutions"))
  expect_true(file.exists(g))
})

test_that("CV fold folders get every shared file", {
  d <- new_dir()
  for (f in c("renf90.fields", "renf90.tables", "renf90.inb", "renadd02.ped", "Gi"))
    writeLines(f, file.path(d, f))
  old <- setwd(d); on.exit(setwd(old), add = TRUE)
  create_cv_datasets(1, 2, data.frame(a = 1:2, b = 3:4), file.path(d, "run1/fold2"),
                              renf90 = c("DATAFILE", "renf90.dat"),
                              renf90_ped_name = file.path(d, "renadd02.ped"),
                              input_files_dir = d, reuse_files = file.path(d, "Gi"))
  fold <- file.path(d, "run1/fold2")
  expect_setequal(list.files(fold), c("renf90_run1_fold2.dat", "renf90_run1_fold2.par", "renf90.fields",
                                      "renf90.tables", "renf90.inb", "renadd02.ped", "Gi"))
  expect_identical(readLines(file.path(fold, "Gi")), "Gi")
  expect_identical(trimws(readLines(file.path(fold, "renf90_run1_fold2.par"))), c("DATAFILE", "renf90_run1_fold2.dat"))
  # running the same fold again (rerun of run_cva into the same folder) works
  expect_no_error(create_cv_datasets(1, 2, data.frame(a = 1:2, b = 3:4), fold,
                                              renf90 = c("DATAFILE", "renf90.dat"),
                                              renf90_ped_name = file.path(d, "renadd02.ped"),
                                              input_files_dir = d, reuse_files = file.path(d, "Gi")))
})

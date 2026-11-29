test_that("sequencers can be built and configured", {
  errorless <- ErrorlessIlluminaSequencer()
  expect_s4_class(errorless, "Rcpp_ErrorlessIlluminaSequencer")

  basic <- BasicIlluminaSequencer(1e-3)
  expect_equal(basic$error_rate, 1e-3)
})

test_that("simulate_seq() produces the documented wide output", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  samples <- forest$get_samples_info()$name

  res <- simulate_seq(forest, coverage = 2, seed = 1,
                      with_normal_sample = FALSE)
  expect_true(all(c("mutations", "parameters") %in% names(res)))

  muts <- res$mutations
  expect_true(all(c("chr", "from", "ref", "alt", "cause", "nature")
                  %in% colnames(muts)))
  for (s in samples) {
    cols <- paste0(s, c(".NV", ".DP", ".VAF"))
    expect_true(all(cols %in% colnames(muts)))
    expect_true(all(muts[[cols[1]]] <= muts[[cols[2]]]))
    vaf <- muts[[cols[3]]]
    expect_true(all(is.nan(vaf) | (vaf >= 0 & vaf <= 1)))
  }
})

test_that("simulate_seq() is reproducible given a seed", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  res1 <- simulate_seq(forest, coverage = 2, seed = 7,
                      with_normal_sample = FALSE)
  res2 <- simulate_seq(forest, coverage = 2, seed = 7,
                      with_normal_sample = FALSE)

  expect_identical(res1$mutations, res2$mutations)
})

test_that("seq_to_long() matches the long format of simulate_seq()", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  wide <- simulate_seq(forest, coverage = 2, seed = 3,
                       with_normal_sample = FALSE)
  long <- simulate_seq(forest, coverage = 2, seed = 3,
                       with_normal_sample = FALSE, wide_format = FALSE)

  expect_true(all(c("sample", "chr", "from", "ref", "alt", "cause",
                    "nature", "NV", "DP", "VAF")
                  %in% colnames(long$mutations)))

  converted <- seq_to_long(wide)
  expect_s3_class(converted, "data.frame")
  expect_setequal(unique(converted$sample),
                  unique(long$mutations$sample))

  # every row of the long output agrees with the converted wide output
  key <- c("sample", "chr", "from", "ref", "alt")
  merged <- merge(long$mutations, converted, by = key,
                  suffixes = c(".long", ".conv"))
  expect_equal(nrow(merged), nrow(long$mutations))
  expect_equal(merged$NV.long, merged$NV.conv)
  expect_equal(merged$DP.long, merged$DP.conv)
})

test_that("simulate_normal_seq() reports the normal sample", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  res <- simulate_normal_seq(forest, coverage = 2, seed = 1,
                             write_SAM = FALSE)
  expect_true(all(c("normal.sample.NV", "normal.sample.DP",
                    "normal.sample.VAF") %in% colnames(res$mutations)))
})

test_that("simulate_seq() writes SAM files when requested", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  out_dir <- withr::local_tempdir()

  simulate_seq(forest, coverage = 1, seed = 1,
               write_SAM = TRUE, with_normal_sample = FALSE,
               output_dir = file.path(out_dir, "SAM"))

  sam_files <- list.files(file.path(out_dir, "SAM"), pattern = "\\.sam$",
                          recursive = TRUE)
  expect_gt(length(sam_files), 0)
})

test_that("simulate_seq() rejects invalid purity", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  expect_error(simulate_seq(forest, purity = 1.5))
})

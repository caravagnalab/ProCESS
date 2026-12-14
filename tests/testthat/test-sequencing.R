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

# ---------------------------------------------------------------------------
# `max_insert_size`
# ---------------------------------------------------------------------------

test_that("simulate_seq() accepts a valid max_insert_size", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  res <- simulate_seq(forest, coverage = 1, seed = 1,
                      insert_size_mean = 300, insert_size_stddev = 30,
                      max_insert_size = 400, with_normal_sample = FALSE)
  expect_equal(res$parameters$max_insert_size, 400)

  # integer values are accepted too
  res <- simulate_seq(forest, coverage = 1, seed = 1,
                      insert_size_mean = 300, insert_size_stddev = 30,
                      max_insert_size = 400L, with_normal_sample = FALSE)
  expect_equal(res$parameters$max_insert_size, 400)

  # by default, no maximum is reported
  res <- simulate_seq(forest, coverage = 1, seed = 1,
                      insert_size_mean = 300, insert_size_stddev = 30,
                      with_normal_sample = FALSE)
  expect_null(res$parameters$max_insert_size)
})

test_that("simulate_seq() rejects invalid max_insert_size values", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  invalid <- list(-1, -400L, 1.5, "400", TRUE)
  for (value in invalid) {
    expect_error(simulate_seq(forest, coverage = 1, seed = 1,
                              insert_size_mean = 300,
                              insert_size_stddev = 30,
                              max_insert_size = value,
                              with_normal_sample = FALSE),
                 "max_insert_size must be a non-negative integer")
  }
})

test_that("max_insert_size is ignored, with a warning, for single reads", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  expect_warning(simulate_seq(forest, coverage = 1, seed = 1,
                              max_insert_size = 400,
                              with_normal_sample = FALSE),
                 "max_insert_size")
})

test_that("simulate_normal_seq() validates max_insert_size", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  res <- simulate_normal_seq(forest, coverage = 1, seed = 1,
                             insert_size_mean = 300,
                             insert_size_stddev = 30,
                             max_insert_size = 400, write_SAM = FALSE)
  expect_equal(res$parameters$max_insert_size, 400)

  for (value in list(-1, 1.5, "400")) {
    expect_error(simulate_normal_seq(forest, coverage = 1, seed = 1,
                                     insert_size_mean = 300,
                                     insert_size_stddev = 30,
                                     max_insert_size = value,
                                     write_SAM = FALSE),
                 "max_insert_size must be a non-negative integer")
  }

  expect_warning(simulate_normal_seq(forest, coverage = 1, seed = 1,
                                     max_insert_size = 400,
                                     write_SAM = FALSE),
                 "max_insert_size")
})

# ---------------------------------------------------------------------------
# `target_regions`
# ---------------------------------------------------------------------------

example_target_regions <- function() {
  data.frame(chr = c("22", "22"),
             begin = c(20000000, 30000000),
             end = c(21000000, 31000000))
}

# TRUE for each (chr, pos) that lies in one of the regions
in_target_regions <- function(chr, pos, regions) {
  vapply(seq_along(pos), function(i) {
    any(regions$chr == chr[i] & regions$begin <= pos[i]
        & pos[i] <= regions$end)
  }, logical(1))
}

test_that("simulate_seq() only reports mutations in the target regions", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  regions <- example_target_regions()

  # single-read sequencing
  res <- simulate_seq(forest, coverage = 2, seed = 1,
                      target_regions = regions,
                      with_normal_sample = FALSE, wide_format = FALSE)
  muts <- res$mutations
  expect_gt(nrow(muts), 0)
  expect_true(all(muts$DP > 0))
  expect_true(all(in_target_regions(muts$chr, muts$from, regions)))

  # paired-read sequencing
  res <- simulate_seq(forest, coverage = 2, seed = 1,
                      insert_size_mean = 300, insert_size_stddev = 30,
                      max_insert_size = 400, target_regions = regions,
                      with_normal_sample = FALSE, wide_format = FALSE)
  muts <- res$mutations
  expect_gt(nrow(muts), 0)
  expect_true(all(in_target_regions(muts$chr, muts$from, regions)))
})

test_that("target regions cover fewer mutations than the whole genome", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  whole <- simulate_seq(forest, coverage = 2, seed = 1,
                        with_normal_sample = FALSE, wide_format = FALSE)
  target <- simulate_seq(forest, coverage = 2, seed = 1,
                         target_regions = example_target_regions(),
                         with_normal_sample = FALSE, wide_format = FALSE)

  expect_lt(nrow(target$mutations), nrow(whole$mutations))
})

test_that("simulate_seq() with target regions is reproducible", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  regions <- example_target_regions()

  res1 <- simulate_seq(forest, coverage = 2, seed = 7,
                       target_regions = regions,
                       with_normal_sample = FALSE)
  res2 <- simulate_seq(forest, coverage = 2, seed = 7,
                       target_regions = regions,
                       with_normal_sample = FALSE)

  expect_identical(res1$mutations, res2$mutations)
})

test_that("simulate_seq() rejects malformed target regions", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  # not a data frame
  expect_error(simulate_seq(forest, coverage = 1,
                            target_regions = list(chr = "22", begin = 1,
                                                  end = 1000),
                            with_normal_sample = FALSE),
               "must be a data frame")
  expect_error(simulate_seq(forest, coverage = 1,
                            target_regions = c(1, 1000),
                            with_normal_sample = FALSE),
               "must be a data frame")

  # missing columns
  expect_error(simulate_seq(forest, coverage = 1,
                            target_regions = data.frame(chr = "22",
                                                        from = 1,
                                                        to = 1000),
                            with_normal_sample = FALSE),
               "`chr`, `begin`, and `end` columns")
  expect_error(simulate_seq(forest, coverage = 1,
                            target_regions = data.frame(begin = 1,
                                                        end = 1000),
                            with_normal_sample = FALSE),
               "`chr`, `begin`, and `end` columns")
})

test_that("simulate_normal_seq() honours the target regions", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  regions <- example_target_regions()

  res <- simulate_normal_seq(forest, coverage = 2, seed = 1,
                             target_regions = regions, write_SAM = FALSE)
  muts <- res$mutations
  covered <- muts[muts$normal.sample.DP > 0, ]
  expect_true(all(in_target_regions(covered$chr, covered$from, regions)))

  expect_error(simulate_normal_seq(forest, coverage = 1,
                                   target_regions = "22:1-1000",
                                   write_SAM = FALSE),
               "must be a data frame")
  expect_error(simulate_normal_seq(forest, coverage = 1,
                                   target_regions = data.frame(chr = "22"),
                                   write_SAM = FALSE),
               "`chr`, `begin`, and `end` columns")
})

test_that("target_regions and chromosomes can be used together", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  regions <- example_target_regions()

  # the example reference only contains chromosome 22
  res <- simulate_seq(forest, coverage = 2, seed = 1,
                      target_regions = regions, chromosomes = "22",
                      with_normal_sample = FALSE, wide_format = FALSE)
  muts <- res$mutations
  expect_gt(nrow(muts), 0)
  expect_true(all(muts$chr == "22"))
  expect_true(all(in_target_regions(muts$chr, muts$from, regions)))

  # selecting all the reference chromosomes is the same as selecting none
  all_chr <- simulate_seq(forest, coverage = 2, seed = 1,
                          target_regions = regions,
                          with_normal_sample = FALSE, wide_format = FALSE)
  expect_identical(muts, all_chr$mutations)

  # target regions out of the selected chromosomes provide no DNA to
  # reach the requested coverage
  expect_error(simulate_seq(forest, coverage = 2, seed = 1,
                            target_regions = regions, chromosomes = "1",
                            with_normal_sample = FALSE,
                            wide_format = FALSE),
               "maximum coverage .* without PCR amplification is 0")

  # target regions on chromosomes missing from the reference are ignored
  extended <- rbind(data.frame(chr = "1", begin = 1000000, end = 2000000),
                    regions)
  res <- simulate_seq(forest, coverage = 2, seed = 1,
                      target_regions = extended, chromosomes = "22",
                      with_normal_sample = FALSE, wide_format = FALSE)
  expect_identical(res$mutations, muts)
})

# ---------------------------------------------------------------------------
# `PCR_cycles`, `PCR_efficiency`, and `PCR_error_rate`
# ---------------------------------------------------------------------------

test_that("simulate_seq() reports the PCR parameters", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  # defaults: no PCR amplification
  res <- simulate_seq(forest, coverage = 1, seed = 1,
                      with_normal_sample = FALSE)
  expect_equal(res$parameters$PCR_cycles, 0)
  expect_equal(res$parameters$PCR_efficiency, 1)
  expect_equal(res$parameters$PCR_error_rate, 0)

  # integer values are accepted for the number of cycles
  res <- simulate_seq(forest, coverage = 1, seed = 1,
                      PCR_cycles = 1L, PCR_efficiency = 0.5,
                      PCR_error_rate = 1e-3, with_normal_sample = FALSE)
  expect_equal(res$parameters$PCR_cycles, 1)
  expect_equal(res$parameters$PCR_efficiency, 0.5)
  expect_equal(res$parameters$PCR_error_rate, 1e-3)
})

test_that("PCR amplification multiplies the sequencing depth", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  seq_depth <- function(...) {
    res <- simulate_seq(forest, coverage = 2, seed = 1,
                        with_normal_sample = FALSE, wide_format = FALSE,
                        ...)
    mean(res$mutations$DP)
  }

  no_PCR <- seq_depth()

  # with full efficiency, each cycle doubles the reads of every template
  ratio <- seq_depth(PCR_cycles = 2) / no_PCR
  expect_gt(ratio, 3.5)
  expect_lt(ratio, 4.5)

  # with null efficiency, no fragment is ever duplicated
  ratio <- seq_depth(PCR_cycles = 2, PCR_efficiency = 0) / no_PCR
  expect_gt(ratio, 0.8)
  expect_lt(ratio, 1.2)
})

test_that("PCR errors alter the reads of the amplified fragments", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  amplify <- function(error_rate) {
    simulate_seq(forest, coverage = 2, seed = 1, PCR_cycles = 2,
                 PCR_error_rate = error_rate,
                 with_normal_sample = FALSE, wide_format = FALSE)$mutations
  }

  exact <- amplify(0)
  noisy <- amplify(0.1)

  expect_true(all(noisy$NV <= noisy$DP))
  expect_lt(mean(noisy$VAF, na.rm = TRUE), mean(exact$VAF, na.rm = TRUE))
})

test_that("simulate_seq() with PCR is reproducible", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  res1 <- simulate_seq(forest, coverage = 1, seed = 7, PCR_cycles = 2,
                       PCR_efficiency = 0.7, PCR_error_rate = 1e-3,
                       with_normal_sample = FALSE)
  res2 <- simulate_seq(forest, coverage = 1, seed = 7, PCR_cycles = 2,
                       PCR_efficiency = 0.7, PCR_error_rate = 1e-3,
                       with_normal_sample = FALSE)

  expect_identical(res1$mutations, res2$mutations)
})

test_that("simulate_seq() rejects invalid PCR parameters", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  try_PCR <- function(...) {
    simulate_seq(forest, coverage = 1, seed = 1,
                 with_normal_sample = FALSE, ...)
  }

  for (value in list(-1, -2L, 1.5, "2", TRUE)) {
    expect_error(try_PCR(PCR_cycles = value),
                 "PCR_cycles\" must be a non-negative integer")
  }

  for (value in list(-0.1, 1.1, "0.5", TRUE)) {
    expect_error(try_PCR(PCR_efficiency = value),
                 "PCR_efficiency\" must be a value in \\[0,1\\]")
  }

  for (value in list(-0.1, 1, 1.5, "0.1", TRUE)) {
    expect_error(try_PCR(PCR_error_rate = value),
                 "PCR_error_rate\" must be a value in \\[0,1\\)")
  }
})

test_that("simulate_normal_seq() supports PCR amplification", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")

  res <- simulate_normal_seq(forest, coverage = 1, seed = 1,
                             PCR_cycles = 1, PCR_efficiency = 0.5,
                             PCR_error_rate = 1e-3, write_SAM = FALSE)
  expect_equal(res$parameters$PCR_cycles, 1)
  expect_equal(res$parameters$PCR_efficiency, 0.5)
  expect_equal(res$parameters$PCR_error_rate, 1e-3)

  expect_error(simulate_normal_seq(forest, coverage = 1, PCR_cycles = -1,
                                   write_SAM = FALSE),
               "PCR_cycles\" must be a non-negative integer")
  expect_error(simulate_normal_seq(forest, coverage = 1,
                                   PCR_efficiency = 2, write_SAM = FALSE),
               "PCR_efficiency\" must be a value in \\[0,1\\]")
  expect_error(simulate_normal_seq(forest, coverage = 1,
                                   PCR_error_rate = 1, write_SAM = FALSE),
               "PCR_error_rate\" must be a value in \\[0,1\\)")
})

# ---------------------------------------------------------------------------
# SAM coverage
# ---------------------------------------------------------------------------

# Read the alignments of all the SAM files in a directory
read_SAM_reads <- function(dir) {
  sam_files <- list.files(dir, pattern = "\\.sam$", recursive = TRUE,
                          full.names = TRUE)
  lines <- unlist(lapply(sam_files, readLines))
  lines <- lines[!startsWith(lines, "@")]
  fields <- strsplit(lines, "\t", fixed = TRUE)

  field <- function(i) vapply(fields, `[`, character(1), i)
  tag <- function(name) {
    prefix <- paste0(name, ":")
    vapply(fields, function(f) {
      value <- f[startsWith(f, prefix)]
      if (length(value) == 0) NA_character_ else value[1]
    }, character(1))
  }

  data.frame(flag = as.integer(field(2)),
             tlen = as.integer(field(9)),
             seq_len = nchar(field(10)),
             RG = sub("^RG:Z:", "", tag("RG")))
}

# Number of non-N reference bases in the regions.
#
# Reads are never placed on N bases; hence, the requested coverage
# is reached on the remaining bases.
sequenceable_size <- local({
  reference <- NULL

  function(forest, regions) {
    if (is.null(reference)) {
      lines <- readLines(forest$get_reference_path())
      headers <- which(startsWith(lines, ">"))
      ends <- c(headers[-1] - 1, length(lines))
      reference <<- lapply(seq_along(headers), function(i) {
        toupper(paste(lines[seq(headers[i] + 1, ends[i])], collapse = ""))
      })
      names(reference) <<- sub("^>(\\S+).*", "\\1", lines[headers])
    }

    sum(vapply(seq_len(nrow(regions)), function(i) {
      region <- substr(reference[[regions$chr[i]]], regions$begin[i],
                       regions$end[i])
      nchar(gsub("N", "", region, fixed = TRUE))
    }, numeric(1)))
  }
})

# Check that paired reads are flagged as such.
#
# A mate whose Hamming distance from the reference is too high (e.g., because
# it lies on N bases) is discarded, and the remaining read loses its paired
# flag; this must be a rare event.
expect_paired_reads <- function(reads, max_insert_size) {
  orphan <- bitwAnd(reads$flag, 0x1) == 0
  expect_lt(mean(orphan), 1e-3)
  expect_true(all(reads$tlen[orphan] == 0))
  expect_true(all(abs(reads$tlen) <= max_insert_size))
}

# The coverage of each read group in the SAM files
SAM_coverage <- function(reads, size) {
  tapply(reads$seq_len, reads$RG, sum) / size
}

# Simulate sequencing on the example target regions, write the SAM
# files, and return the corresponding reads
simulate_SAM <- function(seq_function, forest, ...) {
  out_dir <- file.path(withr::local_tempdir(.local_envir = parent.frame()),
                       "SAM")

  res <- seq_function(forest, seed = 1,
                      target_regions = example_target_regions(),
                      write_SAM = TRUE, output_dir = out_dir, ...)

  list(result = res, reads = read_SAM_reads(out_dir))
}

test_that("SAM coverage of simulate_seq() matches single-read parameters", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  size <- sequenceable_size(forest, example_target_regions())

  sim <- simulate_SAM(simulate_seq, forest, coverage = 2, read_size = 100,
                      with_normal_sample = FALSE)
  reads <- sim$reads

  expect_setequal(unique(reads$RG), forest$get_samples_info()$name)
  expect_true(all(reads$seq_len == 100))
  expect_true(all(bitwAnd(reads$flag, 0x1) == 0))

  coverage <- SAM_coverage(reads, size)
  expect_equal(as.vector(coverage), rep(2, length(coverage)),
               tolerance = 0.05)
})

test_that("SAM coverage of simulate_seq() matches paired-read parameters", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  size <- sequenceable_size(forest, example_target_regions())

  sim <- simulate_SAM(simulate_seq, forest, coverage = 3, read_size = 120,
                      insert_size_mean = 300, insert_size_stddev = 30,
                      max_insert_size = 400, with_normal_sample = FALSE)
  reads <- sim$reads

  expect_setequal(unique(reads$RG), forest$get_samples_info()$name)
  expect_true(all(reads$seq_len == 120))
  expect_paired_reads(reads, max_insert_size = 400)

  coverage <- SAM_coverage(reads, size)
  expect_equal(as.vector(coverage), rep(3, length(coverage)),
               tolerance = 0.05)
})

test_that("SAM coverage of simulate_seq() accounts for PCR amplification", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  size <- sequenceable_size(forest, example_target_regions())

  # each PCR cycle multiplies the expected DNA quantity by
  # 1 + PCR_efficiency
  for (efficiency in c(1, 0.5)) {
    sim <- simulate_SAM(simulate_seq, forest, coverage = 2, PCR_cycles = 2,
                        PCR_efficiency = efficiency,
                        with_normal_sample = FALSE)

    coverage <- SAM_coverage(sim$reads, size)
    expected <- 2 * (1 + efficiency)^2
    expect_equal(as.vector(coverage), rep(expected, length(coverage)),
                 tolerance = 0.05)
  }
})

test_that("SAM coverage of simulate_normal_seq() matches the parameters", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  size <- sequenceable_size(forest, example_target_regions())

  # single reads
  sim <- simulate_SAM(simulate_normal_seq, forest, coverage = 2,
                      read_size = 100)
  reads <- sim$reads

  expect_length(unique(reads$RG), 1)
  expect_true(all(reads$seq_len == 100))
  expect_equal(as.vector(SAM_coverage(reads, size)), 2, tolerance = 0.05)

  # paired reads: the coverage exceeds the DNA quantity of a single diploid
  # genome, i.e., 2 * (2 * read_size) / insert_size_mean = 1.6
  sim <- simulate_SAM(simulate_normal_seq, forest, coverage = 3,
                      read_size = 120, insert_size_mean = 300,
                      insert_size_stddev = 30, max_insert_size = 400)
  reads <- sim$reads

  expect_length(unique(reads$RG), 1)
  expect_true(all(reads$seq_len == 120))
  expect_paired_reads(reads, max_insert_size = 400)
  expect_equal(as.vector(SAM_coverage(reads, size)), 3, tolerance = 0.05)
})

test_that("SAM coverage of simulate_seq() does not depend on purity", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  size <- sequenceable_size(forest, example_target_regions())

  # both the tumour samples, which contain wild-type contaminants, and
  # the normal sample achieve the aimed coverage
  sim <- simulate_SAM(simulate_seq, forest, coverage = 2, purity = 0.5,
                      with_normal_sample = TRUE)
  reads <- sim$reads

  expect_length(unique(reads$RG), length(forest$get_samples_info()$name) + 1)

  coverage <- SAM_coverage(reads, size)
  expect_equal(as.vector(coverage), rep(2, length(coverage)),
               tolerance = 0.05)
})

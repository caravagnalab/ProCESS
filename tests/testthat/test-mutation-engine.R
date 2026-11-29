# The mutation engine set-up downloads the reference genome and the
# signature files. These tests are skipped on CRAN and when offline.

skip_if_no_engine <- function() {
  skip_on_cran()
  skip_if_offline()
}

test_that("the supported set-up codes include the demo one", {
  codes <- get_mutation_engine_codes()

  expect_s3_class(codes, "data.frame")
  expect_true("demo" %in% codes$name)
})

test_that("a demo mutation engine places mutations on a sample forest", {
  skip_if_no_engine()
  withr::local_dir(withr::local_tempdir())

  disable_progress_bars()

  # the set-up files are hosted on Zenodo: skip on transient download errors
  m_engine <- tryCatch(
    suppressWarnings(MutationEngine(setup_code = "demo")),
    error = function(e) {
      if (grepl("cannot open URL|download", conditionMessage(e))) {
        skip(paste("demo set-up download failed:", conditionMessage(e)))
      }
      stop(e)
    })
  expect_true(m_engine$infinite_sites_model)

  genome <- m_engine$get_genome_info()
  expect_s3_class(genome, "data.frame")

  sim <- build_small_simulation()
  sample_forest <- sim$get_sample_forest()

  m_engine$add_mutant("A", c(SNV = 3e-9), list(SNV("22", 12028576, "G")))
  m_engine$add_mutant("B", c(SNV = 5e-9))
  m_engine$add_exposure(c(SBS1 = 0.5, SBS5 = 0.5, ID1 = 1))

  phylo_forest <- m_engine$place_mutations(sample_forest, 100, 10, seed = 0)
  expect_s4_class(phylo_forest, "Rcpp_PhylogeneticForest")

  expect_equal(phylo_forest$get_nodes()[, c("cell_id", "ancestor")],
               sample_forest$get_nodes()[, c("cell_id", "ancestor")])

  # the driver SNV of "A" is in every sampled cell
  mutations <- phylo_forest$get_sampled_cell_mutations()
  drivers <- mutations[mutations$nature == "driver", ]
  leaves <- sample_forest$get_nodes()
  leaves <- leaves$cell_id[!is.na(leaves$sample)]
  expect_setequal(drivers$cell_id[drivers$chr == "22" &
                                    drivers$from == 12028576],
                  leaves)
})

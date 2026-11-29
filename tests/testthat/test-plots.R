# These tests only check that the plotting functions build valid ggplot
# objects; they do not compare the rendered images.

expect_ggplot <- function(p) {
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
}

test_that("simulation plots can be built", {

  disable_progress_bars()

  sim <- TissueSimulation(width = 200, height = 200, seed = 0)
  sim$history_delta <- 1
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$place_cell("A", 100, 100)
  sim$run_up_to_size("A", 200)
  sim$add_mutant("B", c(duplication = 0.3, death = 0.01))
  sim$mutate_progeny(sim$choose_border_cell_in("A"), "B")
  sim$run_up_to_size("B", 200)

  expect_ggplot(plot_tissue(sim))
  expect_ggplot(plot_state(sim))
  expect_ggplot(plot_timeseries(sim))
  expect_ggplot(plot_muller(sim))
})

test_that("plot_firings() works with and without epigenetic states", {

  disable_progress_bars()

  sim <- TissueSimulation(width = 200, height = 200, seed = 0,
                          epigenetic_states = c("E1", "E2"))
  sim$add_mutant("A", list(E1 = list(duplication = 0.2, death = 0.01,
                                     E2 = 0.01),
                           E2 = list(duplication = 0.1, death = 0.01,
                                     E1 = 0.02)))
  sim$place_cell("A[E1]", 100, 100)
  sim$run_up_to_time(30)
  expect_ggplot(plot_firings(sim))

  sim <- TissueSimulation(width = 200, height = 200, seed = 0)
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$place_cell("A", 100, 100)
  sim$run_up_to_time(30)
  expect_ggplot(plot_firings(sim))
})

test_that("forest plots can be built", {
  forest <- example("SampleForest")

  p <- plot_forest(forest)
  expect_ggplot(p)
  expect_ggplot(annotate_forest(p, forest))
  expect_ggplot(plot_sticks(forest))
})

test_that("phylogenetic forest plots can be built", {
  forest <- example("PhylogeneticForest")

  expect_ggplot(plot_forest(forest))
  expect_ggplot(plot_exposure_timeline(forest))
})

test_that("sequencing plots can be built", {
  seq_results <- example("Sequencing results")
  sample <- seq_results$parameters$samples[1]
  if (is.null(sample)) {
    vaf_cols <- grep("\\.VAF$", colnames(seq_results$mutations),
                     value = TRUE)
    sample <- sub("\\.VAF$", "", vaf_cols[1])
  }

  expect_ggplot(plot_DR(seq_results, samples = sample))
  expect_ggplot(plot_BAF(seq_results, samples = sample))
  expect_ggplot(plot_VAF(seq_results, samples = sample))
  expect_ggplot(plot_VAF_histogram(seq_results, cuts = c(0.02, 1)))
})

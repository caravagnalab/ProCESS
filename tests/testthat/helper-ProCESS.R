# Shared helpers for the ProCESS test-suite.

# Build a small, deterministic two-mutant simulation with two samples.
#
# The simulation is intentionally tiny so that tests run quickly.
build_small_simulation <- function(seed = 0, save_directory = FALSE) {
  disable_progress_bars()

  sim <- TissueSimulation(name = "test_sim", width = 200, height = 200,
                          seed = seed, save_directory = save_directory)
  sim$death_activation_level <- 20

  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$place_cell("A", 100, 100)
  sim$run_up_to_size("A", 300)

  sim$add_mutant("B", c(duplication = 0.3, death = 0.01))
  sim$mutate_progeny(sim$choose_border_cell_in("A"), "B")
  sim$run_up_to_size("B", 300)

  sim$sample_cells("S1", c(90, 90), c(100, 100))
  sim$sample_cells("S2", c(100, 100), c(110, 110))

  sim
}

# Path of a file shipped in `inst/extdata`.
extdata <- function(filename) {
  system.file("extdata", filename, package = "ProCESS", mustWork = TRUE)
}

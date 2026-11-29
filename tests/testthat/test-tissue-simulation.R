test_that("TissueSimulation() honours its construction parameters", {
  sim <- TissueSimulation(name = "my_sim", width = 300, height = 200)

  expect_equal(sim$get_name(), "my_sim")
  expect_equal(as.numeric(sim$get_tissue_size()), c(300, 200))
  expect_equal(sim$get_clock(), 0)
})

test_that("mutants and epigenetic states are registered", {
  sim <- TissueSimulation(epigenetic_states = c("E1", "E2"))
  sim$add_mutant("A", list(E1 = list(duplication = 0.2, death = 0.01,
                                     E2 = 0.01),
                           E2 = list(duplication = 0.08, death = 0.01,
                                     E1 = 0.1)))

  expect_equal(sim$get_mutants()$mutant, "A")
  expect_setequal(sim$get_epigenetic_states()$epistate, c("E1", "E2"))
})

test_that("species rates can be set and read back", {
  sim <- TissueSimulation()
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))

  rate_of <- function(event) {
    rates <- sim$get_rates()
    rates$rate[rates$mutant == "A" & rates$event == event]
  }

  expect_equal(colnames(sim$get_rates()), c("mutant", "event", "rate"))
  expect_equal(rate_of("duplication"), 0.2)
  expect_equal(rate_of("death"), 0.01)

  sim$set_rate("A", "death", 0.05)
  expect_equal(rate_of("death"), 0.05)

  # unset rates appear only when requested
  sim$add_mutant("C")
  expect_false("C" %in% sim$get_rates()$mutant)
  expect_true("C" %in% sim$get_rates(TRUE)$mutant)
  expect_gt(nrow(sim$get_rates(TRUE)), nrow(sim$get_rates()))
})

test_that("cells can be placed and retrieved", {
  sim <- TissueSimulation(width = 100, height = 100)
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$place_cell("A", 50, 50)

  cell <- sim$get_cell(50, 50)
  expect_equal(cell$mutant, "A")
  expect_equal(cell$position_x, 50)
  expect_equal(cell$position_y, 50)

  cells <- sim$get_cells()
  expect_equal(nrow(cells), 1)

  counts <- sim$get_counts()
  expect_equal(counts$counts[counts$mutant == "A"], 1)
})

test_that("placing a cell of an unknown species fails", {
  sim <- TissueSimulation()
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))

  expect_error(sim$place_cell("Z", 50, 50))
})

test_that("run_up_to_size() grows the requested species", {
  disable_progress_bars()

  sim <- TissueSimulation(width = 200, height = 200, seed = 0)
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$place_cell("A", 100, 100)
  sim$run_up_to_size("A", 200)

  counts <- sim$get_counts()
  expect_gte(counts$counts[counts$mutant == "A"], 200)
  expect_gt(sim$get_clock(), 0)
  expect_equal(nrow(sim$get_cells()), counts$counts[counts$mutant == "A"])
})

test_that("run_up_to_time() advances the simulation clock", {
  disable_progress_bars()

  sim <- TissueSimulation(width = 200, height = 200, seed = 0)
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$place_cell("A", 100, 100)
  sim$run_up_to_time(10)

  expect_gte(sim$get_clock(), 10)
})

test_that("run_up_to_event() stops after the requested events", {
  disable_progress_bars()

  sim <- TissueSimulation(width = 200, height = 200, seed = 0)
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$place_cell("A", 100, 100)
  sim$run_up_to_event("duplication", "A", 50)

  firings <- sim$get_firings()
  expect_gte(firings$fired[firings$event == "duplications" &
                             firings$mutant == "A"], 50)
})

test_that("run_until() stops when the formula holds", {
  disable_progress_bars()

  sim <- TissueSimulation(width = 200, height = 200, seed = 0)
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$place_cell("A", 100, 100)

  f <- (sim$var("A") >= 100) | (sim$var("Time") >= 1000)
  expect_s4_class(f, "Rcpp_Formula")
  sim$run_until(f)

  counts <- sim$get_counts()
  expect_gte(counts$counts[counts$mutant == "A"], 100)
})

test_that("simulations with the same seed are reproducible", {
  run <- function() {
    disable_progress_bars()

    sim <- TissueSimulation(width = 200, height = 200, seed = 42)
    sim$add_mutant("A", c(duplication = 0.2, death = 0.05))
    sim$place_cell("A", 100, 100)
    sim$run_up_to_time(30)
    list(clock = sim$get_clock(), cells = sim$get_cells())
  }

  expect_identical(run(), run())
})

test_that("mutate_progeny() introduces a new mutant", {
  sim <- build_small_simulation()

  counts <- sim$get_counts()
  expect_setequal(counts$mutant, c("A", "B"))
  expect_gt(counts$counts[counts$mutant == "B"], 0)

  lineage <- sim$get_lineage_graph()
  expect_true(all(c("ancestor", "progeny", "first_cross")
                  %in% colnames(lineage)))
  expect_true(any(lineage$ancestor == "A" & lineage$progeny == "B"))
})

test_that("schedule_mutation() triggers the mutation at the given time", {
  disable_progress_bars()

  sim <- TissueSimulation(width = 200, height = 200, seed = 0)
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$add_mutant("B", c(duplication = 0.3, death = 0.01))
  sim$place_cell("A", 100, 100)
  sim$schedule_mutation("A", "B", 20)
  sim$run_up_to_time(40)

  lineage <- sim$get_lineage_graph()
  emergence <- lineage$first_cross[lineage$ancestor == "A" &
                                     lineage$progeny == "B"]
  expect_length(emergence, 1)
  expect_gte(emergence, 20)
})

test_that("sample_cells() records samples and removes the cells", {
  sim <- build_small_simulation()

  info <- sim$get_samples_info()
  expect_equal(info$name, c("S1", "S2"))
  expect_true(all(c("name", "time", "id", "xmin", "ymin", "xmax", "ymax",
                    "tumour_cells", "tumour_cells_in_bbox")
                  %in% colnames(info)))
  expect_true(all(info$tumour_cells > 0))

  # the sampled region is emptied
  expect_equal(nrow(sim$get_cells(c(90, 90), c(100, 100))), 0)
})

test_that("search_sample() finds a bounding box with the requested cells", {
  sim <- build_small_simulation()

  bbox <- sim$search_sample(c("B" = 10), 10, 10)
  expect_s4_class(bbox, "Rcpp_TissueRectangle")

  cells <- sim$get_cells(bbox$lower_corner, bbox$upper_corner)
  expect_gte(sum(cells$mutant == "B"), 10)
})

test_that("count and firing histories are recorded", {
  disable_progress_bars()

  sim <- TissueSimulation(width = 200, height = 200, seed = 0)
  sim$history_delta <- 1
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$place_cell("A", 100, 100)
  sim$run_up_to_time(20)

  counts <- sim$get_count_history()
  expect_true(all(c("mutant", "count", "time") %in% colnames(counts)) ||
                all(c("mutant", "counts", "time") %in% colnames(counts)))
  expect_gt(nrow(counts), 1)

  firings <- sim$get_firing_history()
  expect_true(all(c("event", "mutant", "fired", "time")
                  %in% colnames(firings)))
})

test_that("TissueRectangle() stores its corners", {
  rect <- TissueRectangle$new(c(10, 20), c(30, 40))

  expect_equal(as.numeric(rect$lower_corner), c(10, 20))
  expect_equal(as.numeric(rect$upper_corner), c(30, 40))
})

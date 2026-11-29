test_that("simulation variables can be built", {
  sim <- TissueSimulation(epigenetic_states = c("E1", "E2"))
  sim$add_mutant("A", list(E1 = list(duplication = 0.2, death = 0.1,
                                     E2 = 0.01),
                           E2 = list(duplication = 0.1, death = 0.01,
                                     E1 = 0.05)))

  expect_s4_class(sim$var("A[E1]"), "Rcpp_Variable")
  expect_s4_class(sim$var("A[E1].duplications"), "Rcpp_Variable")
  expect_s4_class(sim$var("A[E1].switches"), "Rcpp_Variable")
  expect_s4_class(sim$var("Time"), "Rcpp_Variable")

  expect_error(sim$var("Z[E1]"))
})

test_that("arithmetic and relational operators build expressions/formulas", {
  sim <- TissueSimulation()
  sim$add_mutant("A", c(duplication = 0.2, death = 0.1))

  v_time <- sim$var("Time")
  e <- sim$var("A") - 2 * v_time * sim$var("A.duplications") + 3.4
  expect_s4_class(e, "Rcpp_Expression")

  f1 <- sim$var("A") > 1000
  f2 <- v_time >= 40
  expect_s4_class(f1, "Rcpp_Formula")
  expect_s4_class(f1 & f2, "Rcpp_Formula")
  expect_s4_class(f1 | f2, "Rcpp_Formula")

  for (f in list(e < 1, e <= 1, e == 1, e != 1, e >= 1, e > 1)) {
    expect_s4_class(f, "Rcpp_Formula")
  }

  expect_output(print(f1 & (f2 | f1)))
})

test_that("run_until() honours time-based formulas", {
  disable_progress_bars()

  sim <- TissueSimulation(width = 200, height = 200, seed = 0)
  sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
  sim$place_cell("A", 100, 100)

  sim$run_until(sim$var("Time") >= 15)
  expect_gte(sim$get_clock(), 15)
})

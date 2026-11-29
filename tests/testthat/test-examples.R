test_that("available_examples() lists the shipped examples", {
  examples <- available_examples()

  expect_s3_class(examples, "data.frame")
  expect_true(all(c("SampleForest", "PhylogeneticForest",
                    "Sequencing results") %in% examples$name))
})

test_that("example() loads objects of the expected types", {
  expect_s4_class(example("SampleForest"), "Rcpp_SampleForest")
  expect_s4_class(example("PhylogeneticForest"), "Rcpp_PhylogeneticForest")

  seq_results <- example("Sequencing results")
  expect_type(seq_results, "list")
  expect_true(all(c("mutations", "parameters") %in% names(seq_results)))
})

test_that("example() rejects unknown examples", {
  expect_error(example("does not exist"), "Unknown example")
})

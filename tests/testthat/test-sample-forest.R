test_that("a simulation produces a consistent sample forest", {
  sim <- build_small_simulation()
  forest <- sim$get_sample_forest()

  nodes <- forest$get_nodes()
  expect_s3_class(nodes, "data.frame")
  expect_true(all(c("cell_id", "ancestor", "mutant", "sample", "birth_time")
                  %in% colnames(nodes)))

  # the leaves are exactly the sampled cells
  leaves <- nodes[!is.na(nodes$sample), ]
  info <- sim$get_samples_info()
  expect_setequal(unique(leaves$sample), info$name)
  expect_equal(nrow(leaves), sum(info$tumour_cells))

  # every non-root node has an ancestor in the forest
  non_roots <- nodes[!is.na(nodes$ancestor), ]
  expect_true(all(non_roots$ancestor %in% nodes$cell_id))

  expect_setequal(forest$get_samples_info()$name, info$name)
})

test_that("forest nodes expose the tree structure", {
  forest <- example("SampleForest")
  nodes <- forest$get_nodes()

  leaf_id <- nodes$cell_id[!is.na(nodes$sample)][1]
  leaf <- forest$get_node(leaf_id)

  expect_true(leaf$is_leaf)
  expect_false(leaf$is_root)
  expect_equal(leaf$cell_id, leaf_id)
  expect_false(is.na(leaf$sample_name))
  expect_true(forest$represents_cell(leaf_id))

  # climb up to the root
  node <- leaf
  steps <- 0
  while (!node$is_root) {
    node <- node$parent
    steps <- steps + 1
  }
  expect_gt(steps, 0)
  expect_true(node$cell_id %in% nodes$cell_id[is.na(nodes$ancestor)])
  expect_gt(length(node$children), 0)
})

test_that("get_subforest_for() keeps only the requested samples", {
  forest <- example("SampleForest")
  samples <- forest$get_samples_info()$name

  subforest <- forest$get_subforest_for(samples[1])
  sub_nodes <- subforest$get_nodes()

  expect_equal(subforest$get_samples_info()$name, samples[1])
  expect_setequal(unique(sub_nodes$sample[!is.na(sub_nodes$sample)]),
                  samples[1])
  expect_lt(nrow(sub_nodes), nrow(forest$get_nodes()))
})

test_that("coalescent cells and sticks are subsets of the forest", {
  forest <- example("SampleForest")
  nodes <- forest$get_nodes()

  coalescent <- forest$get_coalescent_cells()
  expect_s3_class(coalescent, "data.frame")
  expect_true(all(coalescent$cell_id %in% nodes$cell_id))

  sticks <- forest$get_sticks()
  expect_type(sticks, "list")
  expect_true(all(unlist(sticks) %in% nodes$cell_id))
})

test_that("sample forests survive a save/load round trip", {
  disable_progress_bars()

  forest <- example("SampleForest")
  filename <- withr::local_tempfile(fileext = ".sff")

  forest$save(filename)
  expect_true(file.exists(filename))

  loaded <- load_sample_forest(filename)
  expect_equal(loaded$get_nodes(), forest$get_nodes())
  expect_equal(loaded$get_samples_info(), forest$get_samples_info())
  expect_equal(loaded$get_species_info(), forest$get_species_info())

  generic <- load_forest(filename)
  expect_equal(generic$get_nodes(), forest$get_nodes())
})

test_that("sample forests can be exported in NHX format", {
  forest <- example("SampleForest")
  filename <- withr::local_tempfile(fileext = ".nhx")

  forest$export_NHX(filename)
  content <- paste(readLines(filename, warn = FALSE), collapse = "\n")

  expect_match(content, "\\[&&NHX")
  expect_match(content, ";")
})

test_that("node tours visit every node exactly once", {
  forest <- example("SampleForest")
  nodes <- forest$get_nodes()

  visit_all <- function(tour) {
    visited <- c()
    while (!tour$done) {
      visited <- c(visited, tour$node$cell_id)
      tour$step()
    }
    visited
  }

  visited <- visit_all(get_node_tour(forest))
  expect_setequal(visited, nodes$cell_id)
  expect_false(anyDuplicated(visited) > 0)

  leaves <- visit_all(get_node_tour(forest, only_leaves = TRUE))
  expect_setequal(leaves, nodes$cell_id[!is.na(nodes$sample)])
})

test_that("node tours compute labels top-down", {
  forest <- example("SampleForest")

  depth <- function(label, node) label + 1
  tour <- get_node_tour(forest, depth, init_value = 0, only_leaves = TRUE)

  while (!tour$done) {
    node <- tour$node
    steps <- 1
    while (!node$is_root) {
      node <- node$parent
      steps <- steps + 1
    }
    expect_equal(tour$label, steps)
    tour$step()
  }
})

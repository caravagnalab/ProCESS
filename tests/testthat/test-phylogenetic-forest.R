test_that("the example phylogenetic forest has a usable reference", {
  forest <- example("PhylogeneticForest")

  expect_true(file.exists(forest$get_reference_path()))

  chr_pos <- forest$get_absolute_chromosome_positions()
  expect_true(all(c("chr", "length", "from", "to") %in% colnames(chr_pos)))
  expect_true(all(chr_pos$to >= chr_pos$from))
})

test_that("sampled cell mutations reference forest leaves", {
  forest <- example("PhylogeneticForest")
  nodes <- forest$get_nodes()
  leaves <- nodes$cell_id[!is.na(nodes$sample)]

  mutations <- forest$get_sampled_cell_mutations()
  expect_true(all(c("cell_id", "chr", "from", "allele", "ref", "alt",
                    "cause", "nature") %in% colnames(mutations)))
  expect_gt(nrow(mutations), 0)
  expect_true(all(mutations$cell_id %in% leaves))
  expect_true(all(mutations$nature %in% c("driver", "passenger", "germinal",
                                         "pre-neoplastic")))

  expect_false("germinal" %in% mutations$nature)
})

test_that("germline mutations can be added to the sampled cell mutations", {
  forest <- example("PhylogeneticForest")
  nodes <- forest$get_nodes()
  num_of_leaves <- sum(!is.na(nodes$sample))

  without <- forest$get_sampled_cell_mutations(FALSE)
  with <- forest$get_sampled_cell_mutations(TRUE)
  germline <- forest$get_germline_mutations()

  expect_equal(nrow(with), nrow(without) + nrow(germline) * num_of_leaves)
  expect_equal(sum(with$nature == "germinal"),
               nrow(germline) * num_of_leaves)
})

test_that("driver mutations are present in the sampled cells", {
  forest <- example("PhylogeneticForest")

  drivers <- forest$get_driver_mutations()
  expect_s3_class(drivers, "data.frame")
  expect_gt(nrow(drivers), 0)

  snv_drivers <- drivers[drivers$type == "SID", ]
  mutations <- forest$get_sampled_cell_mutations()
  for (i in seq_len(nrow(snv_drivers))) {
    expect_true(any(mutations$chr == snv_drivers$chr[i] &
                      mutations$from == snv_drivers$start[i]))
  }
})

test_that("CNA and germline data frames have the documented columns", {
  forest <- example("PhylogeneticForest")

  cnas <- forest$get_sampled_cell_CNAs()
  expect_true(all(c("cell_id", "type", "chr", "begin", "end", "allele",
                    "src.allele", "nature") %in% colnames(cnas)))
  expect_true(all(cnas$type %in% c("A", "D")))

  germline <- forest$get_germline_mutations()
  expect_gt(nrow(germline), 0)
  expect_true(all(germline$nature == "germinal"))

  expect_type(forest$get_germline_subject(), "list")
})

test_that("exposures and species rates are reported", {
  forest <- example("PhylogeneticForest")

  exposures <- forest$get_exposures()
  expect_true(all(c("time", "signature", "exposure", "type")
                  %in% colnames(exposures)))
  expect_true(all(exposures$exposure >= 0 & exposures$exposure <= 1))

  species <- forest$get_species_info()
  expect_s3_class(species, "data.frame")
  expect_gt(nrow(species), 0)
})

test_that("mutation statistics are consistent with the forest", {
  forest <- example("PhylogeneticForest")
  nodes <- forest$get_nodes()

  stats <- forest$get_mutation_statistics()
  expect_true(all(c("cell_id", "new_SIDs", "new_CNAs", "total_SIDs",
                    "total_CNAs") %in% colnames(stats)))
  expect_setequal(stats$cell_id, nodes$cell_id)
  expect_true(all(stats$total_SIDs >= stats$new_SIDs))
  expect_true(all(stats$total_CNAs >= stats$new_CNAs))
})

test_that("first occurrences point to forest nodes", {
  forest <- example("PhylogeneticForest")
  mutations <- forest$get_sampled_cell_mutations()
  mutation <- mutations[mutations$nature == "passenger", ][1, ]

  first <- forest$get_first_occurrences(
    Mutation(mutation$chr, mutation$from, mutation$ref, mutation$alt))

  expect_gt(length(first), 0)
  expect_true(all(unlist(first) %in% forest$get_nodes()$cell_id))

  # unknown mutations are rejected
  expect_error(forest$get_first_occurrences(SNV("22", 1, "A", "C")))
})

test_that("bulk and cell allelic fragmentations are well formed", {
  forest <- example("PhylogeneticForest")

  bulk <- forest$get_bulk_allelic_fragmentation()
  expect_true(all(c("chr", "begin", "end", "major", "minor", "ratio")
                  %in% colnames(bulk)))
  expect_true(all(bulk$end >= bulk$begin))
  expect_true(all(bulk$major >= bulk$minor))

  cell <- forest$get_cell_allelic_fragmentation()
  expect_true(all(c("cell_id", "chr", "begin", "end", "major", "minor")
                  %in% colnames(cell)))
})

test_that("the leaf genomes are accessible via node tours", {
  forest <- example("PhylogeneticForest")

  tour <- get_node_tour(forest, only_leaves = TRUE, with_genomes = TRUE)
  expect_false(tour$done)
  expect_true(tour$node$is_leaf)
  expect_s4_class(tour$genome, "Rcpp_GenomeMutations")

  # genomes are not available unless requested
  tour <- get_node_tour(forest, only_leaves = TRUE)
  expect_error(tour$genome)
})

test_that("phylogenetic forests survive a save/load round trip", {
  disable_progress_bars()

  forest <- example("PhylogeneticForest")
  filename <- withr::local_tempfile(fileext = ".pff")

  forest$save(filename)
  loaded <- load_phylogenetic_forest(filename)

  expect_equal(loaded$get_nodes(), forest$get_nodes())
  expect_equal(loaded$get_sampled_cell_mutations(),
               forest$get_sampled_cell_mutations())
  expect_equal(loaded$get_sampled_cell_CNAs(),
               forest$get_sampled_cell_CNAs())
  expect_equal(loaded$get_exposures(), forest$get_exposures())
})

test_that("subforests keep only the requested sample mutations", {
  forest <- example("PhylogeneticForest")
  sample <- forest$get_samples_info()$name[1]

  subforest <- forest$get_subforest_for(sample)
  sub_leaves <- subforest$get_nodes()
  sub_leaves <- sub_leaves$cell_id[!is.na(sub_leaves$sample)]

  sub_mutations <- subforest$get_sampled_cell_mutations()
  expect_true(all(sub_mutations$cell_id %in% sub_leaves))
})

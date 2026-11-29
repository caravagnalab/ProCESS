test_that("SNV() builds an SNV with the expected fields", {
  snv <- SNV("X", 20002, "T", "A")

  expect_equal(snv$get_chromosome(), "X")
  expect_equal(snv$get_position_in_chromosome(), 20002)
  expect_equal(snv$get_ref(), "A")
  expect_equal(snv$get_alt(), "T")
})

test_that("SNV() stores the mutation cause", {
  expect_equal(SNV("X", 20002, "T", "A", cause = "SBS13")$get_cause(),
               "SBS13")
})

test_that("SNV data frames have the documented columns", {
  df <- SNV("X", 20002, "T", "A", cause = "SBS1")$get_dataframe()

  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 1)
  expect_true(all(c("chr", "from", "ref", "alt", "type", "cause")
                  %in% colnames(df)))
  expect_equal(df$type, "SNV")
  expect_equal(df$cause, "SBS1")
})

test_that("Mutation() builds indels", {
  deletion <- Mutation("X", 20002, "TAC", "T")
  expect_equal(deletion$get_ref(), "TAC")
  expect_equal(deletion$get_alt(), "T")
  expect_equal(deletion$get_dataframe()$type, "indel")

  insertion <- Mutation("X", 20002, "A", "AT", cause = "ID1")
  expect_equal(insertion$get_ref(), "A")
  expect_equal(insertion$get_alt(), "AT")
  expect_equal(insertion$get_cause(), "ID1")
})

test_that("Amplification() builds an amplification CNA", {
  cna <- Amplification("X", 20002, 100, 1, 0)

  expect_equal(cna$get_chromosome(), "X")
  expect_equal(cna$get_position_in_chromosome(), 20002)
  expect_equal(cna$get_length(), 100)
  expect_equal(cna$get_allele(), 1)
  expect_equal(cna$get_src_allele(), 0)

  df <- cna$get_dataframe()
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 1)
  expect_equal(df$chr, "X")
  expect_equal(df$from, 20002)
  expect_equal(df$length, 100)
})

test_that("Deletion() builds a deletion CNA without source allele", {
  cna <- Deletion("Y", 40020, 200, 0)

  expect_equal(cna$get_chromosome(), "Y")
  expect_equal(cna$get_position_in_chromosome(), 40020)
  expect_equal(cna$get_length(), 200)
  expect_equal(cna$get_allele(), 0)
  expect_true(is.na(cna$get_src_allele()))
})

test_that("CNA() is equivalent to Amplification() and Deletion()", {
  amp <- CNA("A", "X", 20002, 100)
  del <- CNA("D", "Y", 101310, 205, allele = 0)

  expect_equal(amp$get_dataframe(),
               Amplification("X", 20002, 100)$get_dataframe())
  expect_equal(del$get_dataframe(),
               Deletion("Y", 101310, 205, allele = 0)$get_dataframe())
})

test_that("mutation objects can be printed", {
  expect_output(print(SNV("X", 20002, "T", "A")))
  expect_output(print(Amplification("X", 20002, 100)))
})

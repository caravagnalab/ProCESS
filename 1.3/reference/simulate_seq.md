# Simulating the sequencing of sampled cells

This method simulates the sequencing of the samples in a phylogenetic
forest.

## Usage

``` r
simulate_seq(phylo_forest)
```

## Arguments

- phylo_forest:

  A phylogenetic forest.

- sequencer:

  The sequencer that performs the sequencing simulation (default: an
  `ErrorlessIlluminaSequencer`).

- reference_genome:

  The reference genome (default: NULL to use the mutation engine
  reference genome).

- target_regions:

  Either `NULL` or a data frame reporting target regions. The data frame
  columns are `chr`, `begin`, and `end`. Each row of the data frame
  corresponds to a target region (default: `NULL`, i.e., all the
  reference genome).

- chromosomes:

  The chromosomes that must be considered (default: `NULL`, i.e., all
  the reference chromosomes).

- coverage:

  The sequencing coverage (default: \\(10\\)).

- read_size:

  The read size (default: \\(150\\)).

- insert_size_mean:

  The insert size mean. Any value smaller than the `read_size` produces
  single read sequencing. Any value greater than `read_size` triggers
  pair read sequencing (default: \\(0\\)).

- insert_size_stddev:

  The insert size standard deviation. (default: \\(100\\)).

- max_insert_size:

  The maximum length of inserts (default: @p insert_size_mean + 10 \* @p
  insert_size_stddev ).

- PCR_cycles:

  The number of PCR cycles that amplify the insert fragment.

- PCR_efficiency:

  The efficiency of the PCR amplification, i.e., the probability of
  fragment duplication per cycle.

- PCR_error_rate:

  The error rate in PCR duplicated fragments.

- output_dir:

  The SAM output directory (default: `"ProCESS_SAM"`).

- write_SAM:

  A Boolean flag to enable/disable SAM generation (default: `FALSE`).

- update_SAM:

  Update the output directory (default: `FALSE`).

- purity:

  The ratio between the number of sample tumour cell and that of all the
  cells, i.e., tumour and normal ones. This value must belong to the
  interval \\(\[0,1\]\\) (default: \\(1\\)).

- with_normal_sample:

  A Boolean flag to enable/disable the analysis of a normal sample
  (default: `TRUE`).

- pre_neoplastic_in_normal:

  A Boolean flag to add/remove pre-neoplastic mutations in both normal
  sample and normal contaminant cells (default: `FALSE`).

- filename_prefix:

  The prefix of the output SAM file name (default: `"chr_"`).

- template_name_prefix:

  The template name prefix (default: `"r"`).

- missed_SID_statistics:

  A Boolean flag to collect statistics also about the mutations that are
  not covered by any of the simulated reads (default: `FALSE`).

- germline_statistics:

  A Boolean flag to collect statistics also about the germinal mutations
  that are not covered by any of the simulated reads (default: `FALSE`).

- wide_format:

  A Boolean flag to request wide/long format for the mutation output
  (default: `TRUE`).

- seed:

  The random seed for the internal random generator (optional).

- quiet:

  An optional Boolean flag to enable/disable console output. When not
  specified, the console is used according to the result of
  [`are_progress_bars_enabled()`](https://caravagnalab.github.io/ProCESS/1.3/reference/are_progress_bars_enabled.md)
  (optional).

## Value

A named list of two elements: the sequencing output data frame (name
`mutations`) and the calling parameters (name `parameters`).

If `wide_format` is set to `true`, the sequencing output data frame
reports, for each of the observed SNVs and indels, the chromosome and
the position in which it occurs (columns `chr` and `from`), the
reference and the alternative sequence, the cause, and the nature of the
mutation (columns `ref`, `alt`, `cause`, and `nature`, respectively).
Moreover, the returned data frame contains three columns per sample: the
number of reads in which the corresponding SNV occurs (column
`<sample name>.NV`), the coverage of the SNV locus (column
`<sample name>.DP`), and the corresponding VAF (column
`<sample name>.VAF`).

Instead, when `wide_format` is set to `false`, the output data frame
contains a row for each mutation in each sample and consists of 10
columns: `sample`, `chr`, `from`, `ref`, `alt`, `cause`, `nature`, `NV`,
`DP`, and `VAF`. The column `sample` contains the name of the sample in
which the mutation has been identified. The columns `chr`,
from`, `ref`, `alt`, `cause`, and `nature` correspond to those of the wide_format`
output. The columns `NV`, `DP`, and `VAF` maintain the number of
occurrences, the coverage, and the VAF of the mutation in cited sample.

## See also

[`BasicIlluminaSequencer()`](https://caravagnalab.github.io/ProCESS/1.3/reference/BasicIlluminaSequencer.md)
and
[`ErrorlessIlluminaSequencer()`](https://caravagnalab.github.io/ProCESS/1.3/reference/ErrorlessIlluminaSequencer.md)
as sequencer types, and
[`vignette("sequencing")`](https://caravagnalab.github.io/ProCESS/1.3/articles/sequencing.md)
for usage examples.

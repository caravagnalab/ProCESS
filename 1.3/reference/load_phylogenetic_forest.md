# Loading a phylogenetic forest

This method loads a phylogenetic forest from a file.

## Usage

``` r
load_phylogenetic_forest(filename, quiet)
```

## Arguments

- filename:

  The path of the file from which the phylogenetic forest must be
  loaded.

- quiet:

  An optional Boolean flag to enable/disable console output. When not
  specified, the console is used according to the result of
  [`are_progress_bars_enabled()`](https://caravagnalab.github.io/ProCESS/1.3/reference/are_progress_bars_enabled.md)
  (optional).

## Value

The loaded phylogenetic forest

## See also

[`PhylogeneticForest$save()`](https://caravagnalab.github.io/ProCESS/1.3/reference/PhylogeneticForest-cash-save.md),
[`load_sample_forest()`](https://caravagnalab.github.io/ProCESS/1.3/reference/load_sample_forest.md)
[`load_forest()`](https://caravagnalab.github.io/ProCESS/1.3/reference/load_forest.md)

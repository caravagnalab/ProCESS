# Loading sample forests

This method loads a sample forest from a file.

## Usage

``` r
load_sample_forest(filename, quiet)
```

## Arguments

- filename:

  The path of the file from which the samples forest must be loaded.

- quiet:

  An optional Boolean flag to enable/disable console output. When not
  specified, the console is used according to the result of
  [`are_progress_bars_enabled()`](https://caravagnalab.github.io/ProCESS/1.3/reference/are_progress_bars_enabled.md)
  (optional).

## Value

The loaded sample forest

## See also

[`SampleForest$save()`](https://caravagnalab.github.io/ProCESS/1.3/reference/SampleForest-cash-save.md),
[`load_phylogenetic_forest()`](https://caravagnalab.github.io/ProCESS/1.3/reference/load_phylogenetic_forest.md)
[`load_forest()`](https://caravagnalab.github.io/ProCESS/1.3/reference/load_forest.md),
[`are_progress_bars_enabled()`](https://caravagnalab.github.io/ProCESS/1.3/reference/are_progress_bars_enabled.md)

# Check whether the progress bars are enabled

This function checks whether the progress bars are enabled by default.

## Usage

``` r
are_progress_bars_enabled()
```

## Value

`TRUE` if and only if the progress bars are shown by default.

## Details

This function checks whether the progress bars are enabled by default.
Whether it returns `TRUE`, any ProCESS's function can show a progress
bar if not specified differently. If, instead, it returns `FALSE` all
the functions avoid to show progress bars during the computation.

## See also

[`enable_progress_bars()`](https://caravagnalab.github.io/ProCESS/1.3/reference/enable_progress_bars.md),
[`disable_progress_bars()`](https://caravagnalab.github.io/ProCESS/1.3/reference/disable_progress_bars.md)

## Examples

``` r
# check whether the progress bars are enabled by default
are_progress_bars_enabled()
#> [1] TRUE

# disable progress bars
disable_progress_bars()

# check whether the progress bars are enabled by default
are_progress_bars_enabled()
#> [1] FALSE

# enable progress bars
enable_progress_bars()

# check whether the progress bars are enabled by default
are_progress_bars_enabled()
#> [1] TRUE
```

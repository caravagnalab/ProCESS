# Enable the progress bars by default

This function enables the progress bars by default.

## Usage

``` r
enable_progress_bars()
```

## Value

`TRUE` if and only if the progress bars are shown by default.

## Details

This function enables the progress bars by default. Any ProCESS's
function can show a progress bar if the function call does not specify
differently.

## See also

[`are_progress_bars_enabled()`](https://caravagnalab.github.io/ProCESS/1.3/reference/are_progress_bars_enabled.md),
[`disable_progress_bars()`](https://caravagnalab.github.io/ProCESS/1.3/reference/disable_progress_bars.md)

## Examples

``` r
# set the seed of the random number generator
set.seed(0)

# build a tissue simulation
sim <- TissueSimulation()

# add mutant "A" and set its rates
sim$add_mutant("A", c(duplication = 0.2, death = 0.01))

# place a cell of species "A" in position (500,500)
sim$place_cell("A", 500, 500)

# check whether the progress bars are enabled by default
are_progress_bars_enabled()
#> [1] TRUE

# run the simulation until "A" accounts for less than 500 cells
sim$run_up_to_size("A", 500)
#> 
 [████████████████████████████████████████] 100% [00m:00s] Saving snapshot                                  


# disable progress bars by default
disable_progress_bars()

# run the simulation until "A" accounts for less than 500 cells
sim$run_up_to_size("A", 500)

# check whether the progress bars are enabled by default
are_progress_bars_enabled()
#> [1] FALSE

# enable back progress bars by default
enable_progress_bars()

# run the simulation until "A" accounts for less than 500 cells
sim$run_up_to_size("A", 500)
#> 
 [█---------------------------------------] 0% [00m:00s] Saving snapshot                                    

 [█---------------------------------------] 0% [00m:00s] Cells: 500                                         

 [█---------------------------------------] 0% [00m:00s] Cells: 500                                         

 [█---------------------------------------] 0% [00m:00s] Cells: 500                                         


# check whether the progress bars are enabled by default
are_progress_bars_enabled()
#> [1] TRUE
```

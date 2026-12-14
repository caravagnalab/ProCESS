# Getting snapshot information

This method returns the data frame of the snapshots

## Value

A data frame consisting of four columns: `time`, `clock`, `cells`, and
`file`. Each row represents a snapshot. The column `time` stores the
snapshot time. The columns `clock` and `cells` maintain the simulated
time and the number of tumour cells at the snapshot time, respectively.
Finally, the column `file` contains the snapshot file path.

## See also

[`TissueSimulation`](https://caravagnalab.github.io/ProCESS/1.3/reference/TissueSimulation_code.md),
[`TissueSimulation$snapshot_triggers`](https://caravagnalab.github.io/ProCESS/1.3/reference/TissueSimulation-cash-snapshot_triggers.md),
[`recover_simulation()`](https://caravagnalab.github.io/ProCESS/1.3/reference/recover_simulation.md)

## Examples

``` r
# set the random seed
set.seed(0)

# build a simulation
sim <- TissueSimulation()

# add a mutant
sim$add_mutant("A", list(duplication = 3, death = 1))

# place a cell
sim$place_cell("A", 500, 500)

# get snapshot information
sim$get_snapshot_info()
#>                  time clock cells
#> 1 2026-12-14 21:24:00     0     1
#>                                                                                                   file
#> 1 /var/folders/tb/jqmdpgxs2t5129bny6pb96680000gn/T/ProCESS_alberto_45740dd9/snapshot_6629dd2750ac6.dat

# take a new snapshot every 10 simulated time units
sim$snapshot_triggers <- list("clock interval" = 10)

# let the simulation evolve up to time 30
sim$run_up_to_time(30)
#> 
 [██████████████--------------------------] 33% [00m:00s] Saving snapshot                                   

 [███████████████████---------------------] 45% [00m:00s] Cells: 16931                                      

 [███████████████████████-----------------] 55% [00m:01s] Cells: 26518                                      

 [█████████████████████████---------------] 61% [00m:02s] Cells: 34194                                      

 [███████████████████████████-------------] 66% [00m:03s] Cells: 40943                                      

 [███████████████████████████-------------] 66% [00m:03s] Saving snapshot                                   

 [█████████████████████████████-----------] 70% [00m:04s] Cells: 47138                                      

 [██████████████████████████████----------] 74% [00m:05s] Cells: 52930                                      

 [███████████████████████████████---------] 77% [00m:06s] Cells: 57955                                      

 [█████████████████████████████████-------] 80% [00m:07s] Cells: 62991                                      

 [██████████████████████████████████------] 83% [00m:08s] Cells: 67578                                      

 [███████████████████████████████████-----] 85% [00m:09s] Cells: 71829                                      

 [███████████████████████████████████-----] 87% [00m:10s] Cells: 75483                                      

 [████████████████████████████████████----] 88% [00m:11s] Cells: 77231                                      

 [█████████████████████████████████████---] 90% [00m:12s] Cells: 80389                                      

 [█████████████████████████████████████---] 92% [00m:13s] Cells: 84120                                      

 [██████████████████████████████████████--] 93% [00m:14s] Cells: 87368                                      

 [██████████████████████████████████████--] 94% [00m:15s] Cells: 89509                                      

 [███████████████████████████████████████-] 95% [00m:16s] Cells: 92187                                      

 [███████████████████████████████████████-] 96% [00m:17s] Cells: 94450                                      

 [███████████████████████████████████████-] 97% [00m:18s] Cells: 96617                                      

 [████████████████████████████████████████] 99% [00m:19s] Cells: 99577                                      

 [████████████████████████████████████████] 100% [00m:20s] Saving snapshot                                  


# get snapshot information
sim$get_snapshot_info()
#>                  time    clock  cells
#> 1 2026-12-14 21:24:00  0.00000      1
#> 2 2026-12-14 21:24:00 10.00003   7879
#> 3 2026-12-14 21:24:04 20.00003  41040
#> 4 2026-12-14 21:24:21 30.00000 101378
#>                                                                                                   file
#> 1 /var/folders/tb/jqmdpgxs2t5129bny6pb96680000gn/T/ProCESS_alberto_45740dd9/snapshot_6629dd2750ac6.dat
#> 2 /var/folders/tb/jqmdpgxs2t5129bny6pb96680000gn/T/ProCESS_alberto_45740dd9/snapshot_6629dd279fd7b.dat
#> 3 /var/folders/tb/jqmdpgxs2t5129bny6pb96680000gn/T/ProCESS_alberto_45740dd9/snapshot_6629dd2b24f61.dat
#> 4 /var/folders/tb/jqmdpgxs2t5129bny6pb96680000gn/T/ProCESS_alberto_45740dd9/snapshot_6629dd3b2f4db.dat
```

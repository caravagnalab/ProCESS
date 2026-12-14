# Sequencing Simulation

> *Disclaimer:* ProCESS/CLONES implements probability distributions
> using the C++11 random number distribution classes. Since the standard
> does not specify the underlying algorithms, their implementations are
> left to the compiler. Consequently, the simulation output depends on
> the compiler used to build
> [CLONES](https://github.com/albertocasagrande/CLONES), and the results
> reported in this article may differ from those obtained by the reader.

Once a phylogenetic forest has been computed, as detailed in [this
article](https://caravagnalab.github.io/ProCESS/1.3/articles/mutations.md),
ProCESS can simulate the sequencing of the samples in the forest and
return the observed data.

### Simulating Sequencing Reads

Let us reload the phylogenetic forest produced in [this
article](https://caravagnalab.github.io/ProCESS/1.3/articles/mutations.md).

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ProCESS`](https://caravagnalab.github.io/ProCESS/1.3)`)`\
`#> `\
`#> Attaching package: 'ProCESS'`\
`#> The following object is masked from 'package:utils':`\
`#> `\
`#>     example`\
\
`phylo_forest`` ``<-`` `[`load_forest`](https://caravagnalab.github.io/ProCESS/1.3/reference/load_forest.md)`(``"phylo_forest.pff"``)`\
`#>  [█---------------------------------------] 0% [00m:00s] Loading forest [████████████████████████████████████████] 100% [00m:00s] Forest loaded`\
\
`phylo_forest`\
`#> PhylogeneticForest`\
`#>   # of trees: 1`\
`#>   # of nodes: 21182`\
`#>   # of leaves: 5425`\
`#>   samples: {"S_1_1", "S_1_2", "S_2_1", "S_2_2"}`\
`#> `\
`#>   # of emerged SNVs and indels: 16777`\
`#>   # of emerged CNAs: 37`

The loaded phylogenetic forest models the cell evolution of 4 different
samples: `S_1_1`, `S_1_2`, `S_2_1`, and `S_2_2`.

We can simulate the sequencing of these samples 2.5X coverage as
follows.

\
`# let us simulate a 30x sequencing of the four sample and avoid`\
`# the progress bar`\
`seq_results`` ``<-`` `[`simulate_seq`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)`(``phylo_forest``, coverage ``=`` ``30``, quiet ``=`` ``TRUE``)`\
\
`` # let us load the dplyr library to filter the `simulate_seq` output ``\
[`library`](https://rdrr.io/r/base/library.html)`(`[`dplyr`](https://dplyr.tidyverse.org)`)`\
`#> `\
`#> Attaching package: 'dplyr'`\
`#> The following objects are masked from 'package:stats':`\
`#> `\
`#>     filter, lag`\
`#> The following objects are masked from 'package:base':`\
`#> `\
`#>     intersect, setdiff, setequal, union`\
\
`seq_results``$``parameters`\
`#> $sequencer`\
`#> list()`\
`#> `\
`#> $reference_genome`\
`#> NULL`\
`#> `\
`#> $target_regions`\
`#> NULL`\
`#> `\
`#> $chromosomes`\
`#> NULL`\
`#> `\
`#> $coverage`\
`#> [1] 30`\
`#> `\
`#> $read_size`\
`#> [1] 150`\
`#> `\
`#> $insert_size_mean`\
`#> [1] 0`\
`#> `\
`#> $insert_size_stddev`\
`#> [1] 100`\
`#> `\
`#> $max_insert_size`\
`#> NULL`\
`#> `\
`#> $PCR_cycles`\
`#> [1] 0`\
`#> `\
`#> $PCR_efficiency`\
`#> [1] 1`\
`#> `\
`#> $PCR_error_rate`\
`#> [1] 0`\
`#> `\
`#> $output_dir`\
`#> [1] "ProCESS_SAM"`\
`#> `\
`#> $write_SAM`\
`#> [1] FALSE`\
`#> `\
`#> $update_SAM`\
`#> [1] FALSE`\
`#> `\
`#> $purity`\
`#> [1] 1`\
`#> `\
`#> $with_normal_sample`\
`#> [1] TRUE`\
`#> `\
`#> $filename_prefix`\
`#> [1] "chr_"`\
`#> `\
`#> $template_name_prefix`\
`#> [1] "r"`\
`#> `\
`#> $missed_SID_statistics`\
`#> [1] FALSE`\
`#> `\
`#> $germline_statistics`\
`#> [1] FALSE`\
`#> `\
`#> $wide_format`\
`#> [1] TRUE`\
`#> `\
`#> $seed`\
`#> [1] -1800664448`\
`#> `\
`#> $quiet`\
`#> [1] TRUE`\
`#> `\
`#> $driver_mutations`\
`#>   order type CNA_type  chr    start      end       ref  alt allele src.allele`\
`#> 1     1  SID     <NA>   22 46510210 46510210         A    C      1         NA`\
`#> 2     2  SID     <NA>   22 16085675 16085683 GCCTCCCGA    G      1         NA`\
`#> 3     3  CNA        A   22 10303470 10503469      <NA> <NA>      2          0`\
`#> 4     4  CNA        D   22  5010000  5209999      <NA> <NA>      1         NA`\
`#> 5     5  WGD     <NA> <NA>       NA       NA      <NA> <NA>     NA         NA`\
`#> 6     1  SID     <NA>   22 20073563 20073563         C    T      1         NA`\
`#> 7     2  SID     <NA>   22 12028576 12028576         N    G      1         NA`\
`#>   cause       code`\
`#> 1     A       <NA>`\
`#> 2     A       <NA>`\
`#> 3     A       <NA>`\
`#> 4     A       <NA>`\
`#> 5     A       <NA>`\
`#> 6     B DGCR8 P26L`\
`#> 7     B       <NA>`\
\
`seq_results``$``mutations`` `[`%>%`](https://magrittr.tidyverse.org/reference/pipe.html)` `[`head`](https://rdrr.io/r/utils/head.html)`(``)`\
`#>   chr     from       ref alt cause         nature S_1_1.NV S_1_1.DP S_1_1.VAF`\
`#> 1  22 16077397         A   G  SBS3      passenger        0       22 0.0000000`\
`#> 2  22 16085675 GCCTCCCGA   G     A         driver       17       31 0.5483871`\
`#> 3  22 16109701         G   T  SBS1 pre-neoplastic       13       25 0.5200000`\
`#> 4  22 16127505         A   C  SBS1 pre-neoplastic       12       26 0.4615385`\
`#> 5  22 16133982         T   A  SBS1 pre-neoplastic       16       33 0.4848485`\
`#> 6  22 16165591         G  GT   ID1 pre-neoplastic        7       23 0.3043478`\
`#>   S_1_2.NV S_1_2.DP S_1_2.VAF S_2_1.NV S_2_1.DP S_2_1.VAF S_2_2.NV S_2_2.DP`\
`#> 1        0       24 0.0000000        0       22 0.0000000        5       25`\
`#> 2       14       26 0.5384615       12       32 0.3750000       14       26`\
`#> 3       14       23 0.6086957       16       38 0.4210526       18       34`\
`#> 4       18       41 0.4390244       21       35 0.6000000       15       24`\
`#> 5       11       23 0.4782609       14       31 0.4516129       18       34`\
`#> 6        9       21 0.4285714       18       31 0.5806452       12       22`\
`#>   S_2_2.VAF normal.sample.NV normal.sample.DP normal.sample.VAF`\
`#> 1 0.2000000                0               22                 0`\
`#> 2 0.5384615                0               30                 0`\
`#> 3 0.5294118                0               26                 0`\
`#> 4 0.6250000                0               27                 0`\
`#> 5 0.5294118                0               26                 0`\
`#> 6 0.5454545                0               29                 0`

The admissible values for the parameter `coverage` are upper-bounded by
the amount of DNA in each sample divided by the mean insert size.
ProCESS can exceed this limit by simulating PCR amplification (see
below).

The function
[`simulate_seq()`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)
returns a named list of two elements: a data frame whose rows represent
the mutations observed in the simulated reads (name “`mutations`”) and
the calling parameters (name “`parameters`”).

The number of columns in the data frame “`mutations`” depends on the
number of samples in the phylogenetic forest. The first four columns
describe the mutation and report the chromosome and the position in the
chromosome of the mutation (columns `chr` and `from`, respectively), the
mutation reference sequence (column `ref`), and the alternative sequence
(column `alt`). Then, there are three columns for each of the samples:
they contain the number of simulated reads affected by the mutation, the
sequencing coverage of the mutation locus, and the ratio between these
two last columns (columns `<sample name> NV`, `<sample name> DP`, and
`<sample name> VAF`, respectively).

### Plotting Sequencing Data

ProCESS provides functions to plot the Variant Allele Frequency (VAF),
the B-Allele Frequency (BAF), and the Depth Ratio (DR) of a sample.

\
`# plot the VAF of the mutations sequenced in all samples`\
[`plot_VAF`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_VAF.md)`(``seq_results``)`

![A plot depicting the Variant Allele Frequency (VAF) of all
samples.](sequencing_files/figure-html/unnamed-chunk-5-1.png)

\
\
`# plot the BAF of the mutations sequenced in all samples`\
[`plot_BAF`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_BAF.md)`(``seq_results``)`

![A plot depicting the B-Allele Frequency (BAF) of all
samples.](sequencing_files/figure-html/unnamed-chunk-5-2.png)

\
\
`# plot the DR of the mutations sequenced in all samples`\
[`plot_DR`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_DR.md)`(``seq_results``)`

![A plot depicting the Depth Ratio (DR) of all
samples.](sequencing_files/figure-html/unnamed-chunk-5-3.png)

The VAF histogram and the VAF marginal distributions can be plot too.

\
`# plotting the VAF histogram`\
[`plot_VAF_histogram`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_VAF_histogram.md)`(``seq_results``)`

![The VAF histogram of all
samples.](sequencing_files/figure-html/unnamed-chunk-6-1.png)

\
\
`# plotting the VAF marginals`\
[`plot_VAF_marginals`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_VAF_marginals.md)`(``seq_results``, samples ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"S_1_1"``, ``"S_1_2"``, ``"S_2_2"``)``)`\
`#> [[1]]`

![The VAF marginal distribution S_1_1 vs
S_1_2.](sequencing_files/figure-html/unnamed-chunk-6-2.png)

    #> 
    #> [[2]]

![The VAF marginal distribution S_1_1 vs
S_2_2.](sequencing_files/figure-html/unnamed-chunk-6-3.png)

    #> 
    #> [[3]]

![The VAF marginal distribution S_1_2 vs
S_2_2.](sequencing_files/figure-html/unnamed-chunk-6-4.png)

All above plotting functions allow to focus on specific samples, filter
the data, and label the plotted points.

\
`# plot the VAF of the mutations sequenced in S_2_2 filtering out`\
`# those with VAF lower than 0.02`\
[`plot_VAF`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_VAF.md)`(``seq_results``, samples ``=`` ``"S_2_2"``, cuts ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.02``, ``1``)``)`

![A plot depicting the Variant Allele Frequency (VAF) of the sample
S_2_2.](sequencing_files/figure-html/unnamed-chunk-7-1.png)

\
\
`# plot the VAF and avoid the driver labels`\
[`plot_VAF`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_VAF.md)`(``seq_results``, samples ``=`` ``"S_2_2"``, cuts ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.02``, ``1``)``,`\
`         driver_mutation_labels ``=`` ``FALSE``)`

![A plot depicting the Variant Allele Frequency (VAF) of the sample
S_2_2 missing of the driver mutation
labels.](sequencing_files/figure-html/unnamed-chunk-7-2.png)

\
\
`# plot the VAF and labels the point according to the mutation natures`\
[`plot_VAF`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_VAF.md)`(``seq_results``, samples ``=`` ``"S_2_2"``, cuts ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.02``, ``1``)``,`\
`         labels ``=`` ``seq_results``$``mutations``[``"nature"``]``)`

![A plot depicting the Variant Allele Frequency (VAF) of the sample
S_2_2 labelled by mutation
class.](sequencing_files/figure-html/unnamed-chunk-7-3.png)

The VAF and the VAF marginal plots can be labelled.

\
`# plotting the VAF histogram with labels`\
[`plot_VAF_histogram`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_VAF_histogram.md)`(``seq_results``, labels ``=`` ``seq_results``$``mutations``[``"nature"``]``,`\
`                   cuts ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.02``, ``1``)``)`

![The VAF histogram labelled by mutation
class.](sequencing_files/figure-html/unnamed-chunk-8-1.png)

\
\
`# plotting the VAF marginals and labelling it`\
[`plot_VAF_marginals`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_VAF_marginals.md)`(``seq_results``, labels ``=`` ``seq_results``$``mutations``[``"nature"``]``,`\
`                   samples ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"S_1_1"``, ``"S_1_2"``, ``"S_2_2"``)``)`\
`#> [[1]]`

![The VAF marginal distribution S_1_1 vs S_1_2 labelled by mutation
class.](sequencing_files/figure-html/unnamed-chunk-8-2.png)

    #> 
    #> [[2]]

![The VAF marginal distribution S_1_1 vs S_2_2 labelled by mutation
class.](sequencing_files/figure-html/unnamed-chunk-8-3.png)

    #> 
    #> [[3]]

![The VAF marginal distribution S_1_2 vs S_2_2 labelled by mutation
class.](sequencing_files/figure-html/unnamed-chunk-8-4.png)

### Saving the Simulated Reads

ProCESS can also save the simulated reads in the SAM format (see (Li et
al. 2009)). By setting the optional parameter `write_SAM` to `TRUE`, the
function
[`simulate_seq()`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)
creates the directory `ProCESS_SAM` and saves the SAM files in it. Each
file is named after one of the reference genome chromosomes and contains
the simulated reads. The reads are split into read groups corresponding
to the collected samples.

\
`seq_results`` ``<-`` `[`simulate_seq`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)`(``phylo_forest``, coverage ``=`` ``2.5``, write_SAM ``=`` ``TRUE``)`\
`#>  [█---------------------------------------] 0% [00m:00s]  [█---------------------------------------] 0% [00m:00s] Processing chr. 22 [█---------------------------------------] 0% [00m:01s] Processing chr. 22 [█---------------------------------------] 1% [00m:02s] Processing chr. 22 [█---------------------------------------] 2% [00m:03s] Processing chr. 22 [█---------------------------------------] 2% [00m:04s] Processing chr. 22 [██--------------------------------------] 3% [00m:05s] Processing chr. 22 [██--------------------------------------] 4% [00m:06s] Processing chr. 22 [███-------------------------------------] 5% [00m:07s] Processing chr. 22 [███-------------------------------------] 5% [00m:08s] Processing chr. 22 [███-------------------------------------] 6% [00m:09s] Processing chr. 22 [███-------------------------------------] 7% [00m:10s] Processing chr. 22 [████------------------------------------] 8% [00m:11s] Processing chr. 22 [████------------------------------------] 9% [00m:12s] Processing chr. 22 [████------------------------------------] 9% [00m:13s] Processing chr. 22 [█████-----------------------------------] 10% [00m:14s] Processing chr. 22 [█████-----------------------------------] 11% [00m:15s] Processing chr. 22 [█████-----------------------------------] 12% [00m:16s] Processing chr. 22 [██████----------------------------------] 13% [00m:17s] Processing chr. 22 [██████----------------------------------] 13% [00m:18s] Processing chr. 22 [██████----------------------------------] 14% [00m:19s] Processing chr. 22 [███████---------------------------------] 15% [00m:20s] Processing chr. 22 [███████---------------------------------] 16% [00m:21s] Processing chr. 22 [███████---------------------------------] 16% [00m:22s] Processing chr. 22 [███████---------------------------------] 17% [00m:23s] Processing chr. 22 [████████--------------------------------] 18% [00m:24s] Processing chr. 22 [████████--------------------------------] 19% [00m:25s] Processing chr. 22 [█████████-------------------------------] 20% [00m:26s] Processing chr. 22 [█████████-------------------------------] 20% [00m:27s] Processing chr. 22 [█████████-------------------------------] 21% [00m:28s] Processing chr. 22 [█████████-------------------------------] 22% [00m:29s] Processing chr. 22 [██████████------------------------------] 23% [00m:30s] Processing chr. 22 [██████████------------------------------] 24% [00m:31s] Processing chr. 22 [██████████------------------------------] 24% [00m:32s] Processing chr. 22 [███████████-----------------------------] 25% [00m:33s] Processing chr. 22 [███████████-----------------------------] 26% [00m:34s] Processing chr. 22 [███████████-----------------------------] 27% [00m:35s] Processing chr. 22 [████████████----------------------------] 28% [00m:36s] Processing chr. 22 [████████████----------------------------] 28% [00m:37s] Processing chr. 22 [████████████----------------------------] 29% [00m:38s] Processing chr. 22 [█████████████---------------------------] 30% [00m:39s] Processing chr. 22 [█████████████---------------------------] 31% [00m:40s] Processing chr. 22 [█████████████---------------------------] 32% [00m:41s] Processing chr. 22 [█████████████---------------------------] 32% [00m:42s] Processing chr. 22 [██████████████--------------------------] 33% [00m:43s] Processing chr. 22 [██████████████--------------------------] 34% [00m:44s] Processing chr. 22 [███████████████-------------------------] 35% [00m:45s] Processing chr. 22 [███████████████-------------------------] 36% [00m:46s] Processing chr. 22 [███████████████-------------------------] 36% [00m:47s] Processing chr. 22 [███████████████-------------------------] 37% [00m:48s] Processing chr. 22 [████████████████------------------------] 38% [00m:49s] Processing chr. 22 [████████████████------------------------] 39% [00m:50s] Processing chr. 22 [████████████████------------------------] 39% [00m:51s] Processing chr. 22 [█████████████████-----------------------] 40% [00m:52s] Processing chr. 22 [█████████████████-----------------------] 41% [00m:53s] Processing chr. 22 [█████████████████-----------------------] 42% [00m:54s] Processing chr. 22 [██████████████████----------------------] 43% [00m:55s] Processing chr. 22 [██████████████████----------------------] 43% [00m:56s] Processing chr. 22 [██████████████████----------------------] 44% [00m:57s] Processing chr. 22 [███████████████████---------------------] 45% [00m:58s] Processing chr. 22 [███████████████████---------------------] 46% [00m:59s] Processing chr. 22 [███████████████████---------------------] 47% [01m:00s] Processing chr. 22 [███████████████████---------------------] 47% [01m:01s] Processing chr. 22 [████████████████████--------------------] 48% [01m:02s] Processing chr. 22 [████████████████████--------------------] 48% [01m:03s] Processing chr. 22 [████████████████████--------------------] 49% [01m:04s] Processing chr. 22 [█████████████████████-------------------] 50% [01m:05s] Processing chr. 22 [█████████████████████-------------------] 51% [01m:06s] Processing chr. 22 [█████████████████████-------------------] 51% [01m:07s] Processing chr. 22 [█████████████████████-------------------] 52% [01m:08s] Processing chr. 22 [██████████████████████------------------] 52% [01m:09s] Processing chr. 22 [██████████████████████------------------] 52% [01m:10s] Processing chr. 22 [██████████████████████------------------] 54% [01m:11s] Processing chr. 22 [███████████████████████-----------------] 55% [01m:12s] Processing chr. 22 [███████████████████████-----------------] 56% [01m:13s] Processing chr. 22 [███████████████████████-----------------] 56% [01m:14s] Processing chr. 22 [███████████████████████-----------------] 57% [01m:15s] Processing chr. 22 [████████████████████████----------------] 58% [01m:16s] Processing chr. 22 [████████████████████████----------------] 58% [01m:17s] Processing chr. 22 [████████████████████████----------------] 58% [01m:18s] Processing chr. 22 [█████████████████████████---------------] 60% [01m:19s] Processing chr. 22 [█████████████████████████---------------] 61% [01m:20s] Processing chr. 22 [█████████████████████████---------------] 61% [01m:21s] Processing chr. 22 [█████████████████████████---------------] 62% [01m:22s] Processing chr. 22 [██████████████████████████--------------] 63% [01m:23s] Processing chr. 22 [██████████████████████████--------------] 63% [01m:24s] Processing chr. 22 [██████████████████████████--------------] 64% [01m:25s] Processing chr. 22 [███████████████████████████-------------] 65% [01m:26s] Processing chr. 22 [███████████████████████████-------------] 65% [01m:27s] Processing chr. 22 [███████████████████████████-------------] 66% [01m:28s] Processing chr. 22 [███████████████████████████-------------] 67% [01m:29s] Processing chr. 22 [████████████████████████████------------] 68% [01m:30s] Processing chr. 22 [████████████████████████████------------] 68% [01m:31s] Processing chr. 22 [████████████████████████████------------] 69% [01m:32s] Processing chr. 22 [█████████████████████████████-----------] 70% [01m:33s] Processing chr. 22 [█████████████████████████████-----------] 70% [01m:34s] Processing chr. 22 [█████████████████████████████-----------] 71% [01m:35s] Processing chr. 22 [█████████████████████████████-----------] 72% [01m:36s] Processing chr. 22 [██████████████████████████████----------] 73% [01m:37s] Processing chr. 22 [██████████████████████████████----------] 73% [01m:38s] Processing chr. 22 [██████████████████████████████----------] 74% [01m:39s] Processing chr. 22 [███████████████████████████████---------] 75% [01m:40s] Processing chr. 22 [███████████████████████████████---------] 75% [01m:41s] Processing chr. 22 [███████████████████████████████---------] 76% [01m:42s] Processing chr. 22 [███████████████████████████████---------] 77% [01m:43s] Processing chr. 22 [███████████████████████████████---------] 77% [01m:44s] Processing chr. 22 [████████████████████████████████--------] 78% [01m:45s] Processing chr. 22 [████████████████████████████████--------] 78% [01m:46s] Processing chr. 22 [████████████████████████████████--------] 79% [01m:47s] Processing chr. 22 [████████████████████████████████--------] 79% [01m:48s] Processing chr. 22 [█████████████████████████████████-------] 80% [01m:49s] Processing chr. 22 [█████████████████████████████████-------] 80% [01m:50s] Processing chr. 22 [█████████████████████████████████-------] 81% [01m:51s] Processing chr. 22 [█████████████████████████████████-------] 81% [01m:52s] Processing chr. 22 [█████████████████████████████████-------] 82% [01m:53s] Processing chr. 22 [█████████████████████████████████-------] 82% [01m:54s] Processing chr. 22 [█████████████████████████████████-------] 82% [01m:55s] Processing chr. 22 [██████████████████████████████████------] 83% [01m:56s] Processing chr. 22 [██████████████████████████████████------] 83% [01m:57s] Processing chr. 22 [██████████████████████████████████------] 84% [01m:58s] Processing chr. 22 [██████████████████████████████████------] 84% [01m:59s] Processing chr. 22 [███████████████████████████████████-----] 85% [02m:00s] Processing chr. 22 [███████████████████████████████████-----] 85% [02m:01s] Processing chr. 22 [███████████████████████████████████-----] 86% [02m:02s] Processing chr. 22 [███████████████████████████████████-----] 86% [02m:03s] Processing chr. 22 [███████████████████████████████████-----] 87% [02m:04s] Processing chr. 22 [███████████████████████████████████-----] 87% [02m:05s] Processing chr. 22 [████████████████████████████████████----] 88% [02m:06s] Processing chr. 22 [████████████████████████████████████----] 88% [02m:07s] Processing chr. 22 [████████████████████████████████████----] 89% [02m:08s] Processing chr. 22 [████████████████████████████████████----] 89% [02m:09s] Processing chr. 22 [█████████████████████████████████████---] 90% [02m:10s] Processing chr. 22 [█████████████████████████████████████---] 90% [02m:11s] Processing chr. 22 [█████████████████████████████████████---] 91% [02m:12s] Processing chr. 22 [█████████████████████████████████████---] 91% [02m:13s] Processing chr. 22 [█████████████████████████████████████---] 91% [02m:14s] Processing chr. 22 [█████████████████████████████████████---] 92% [02m:15s] Processing chr. 22 [█████████████████████████████████████---] 92% [02m:16s] Processing chr. 22 [██████████████████████████████████████--] 93% [02m:17s] Processing chr. 22 [██████████████████████████████████████--] 93% [02m:18s] Processing chr. 22 [██████████████████████████████████████--] 94% [02m:19s] Processing chr. 22 [██████████████████████████████████████--] 94% [02m:20s] Processing chr. 22 [███████████████████████████████████████-] 95% [02m:21s] Processing chr. 22 [███████████████████████████████████████-] 95% [02m:22s] Processing chr. 22 [███████████████████████████████████████-] 96% [02m:23s] Processing chr. 22 [███████████████████████████████████████-] 96% [02m:24s] Processing chr. 22 [███████████████████████████████████████-] 97% [02m:25s] Processing chr. 22 [███████████████████████████████████████-] 97% [02m:26s] Processing chr. 22 [████████████████████████████████████████] 98% [02m:27s] Processing chr. 22 [████████████████████████████████████████] 98% [02m:28s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:29s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:30s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:31s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:32s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:33s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:34s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:35s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:36s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:37s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:38s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:39s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:40s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:41s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:42s] Processing chr. 22 [████████████████████████████████████████] 100% [02m:43s] Reads simulated`\
\
`sam_files`` ``<-`` `[`list.files`](https://rdrr.io/r/base/list.files.html)`(``"ProCESS_SAM/"``)`\
\
`ex_file`` ``<-`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``"ProCESS_SAM/"``, ``sam_files``[``1``]``, sep ``=`` ``""``)`\
`for`` ``(``line`` ``in`` `[`readLines`](https://rdrr.io/r/base/readLines.html)`(``ex_file``, n ``=`` ``10``)``)`` ``{`\
`  `[`cat`](https://rdrr.io/r/base/cat.html)`(`[`paste`](https://rdrr.io/r/base/paste.html)`(``line``, ``"\n"``)``)`\
`}`\
`#> @HD  VN:1.6  SO:unknown `\
`#> @SQ  SN:22   LN:51304566 AN:chr22, chromosome22,chromosome_22,chr_22 `\
`#> @RG  ID:S_1_1    SM:S_1_1    PL:ILLUMINA `\
`#> @RG  ID:S_1_2    SM:S_1_2    PL:ILLUMINA `\
`#> @RG  ID:S_2_1    SM:S_2_1    PL:ILLUMINA `\
`#> @RG  ID:S_2_2    SM:S_2_2    PL:ILLUMINA `\
`#> @RG  ID:normal sample    SM:normal sample    PL:ILLUMINA `\
`#> r2200000000024   0   22  16231201    93  150M    *   0   0   TAAAAGTTCTATAAACTGTAGTTACTTATTTTAATCCCAAAGCACAGTAACAATATACTTCATCCTAGGGTTGGCAGTTTCTCTGAGTGTTTTGTTTAATTATCATTATTATATCTGCAGGATTCCAAAGCGCCTAAAAAGTAAAATATT  FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF  RG:Z:S_1_1  NM:i:0  CB:Z:00000HYP `\
`#> r2200000000025   16  22  17419201    93  150M    *   0   0   ATGGTGACTTGTTGACCCATAGTCAAATGATCAGTTTCCATCAAAGCCCAGTAACAGGCCAAGAGCTGTCTCTCAAAAGGAGAGCAGTTATCTGCAGAAGATGGCAGGGTCTTGCTCCAAAATCCTAGAGGCCCCCATGGTGATTCACAT  FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF  RG:Z:S_1_1  NM:i:0  CB:Z:00000HYP `\
`#> r2200000000026   16  22  17683651    93  24M1X125M   *   0   0   TTTCCTTTCTTTCTTTTTTTTTTTTTGTGTGTGTGTTTTTTGAGACAACATCTAACTCTGTCACCCAGGCTGGAGTGCAGTGGTGCGATCTTGGCTCAGTGCAATCTCTGCTTCCCAGGTTCAAGTGTTCTCCTGCCTCAGCCTCCCGAG  FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF  RG:Z:S_1_1  NM:i:1  CB:Z:00000HYP`

Each SAM file contains the reads produced by simulating the sequencing
of *all* the samples. The command-line tools
[`samtools`](http://www.htslib.org) can be used to split the reads by
sample.

``` bash
foo@bar % samtools split  -f "%*_%\!.sam" ProCESS_SAM/chr_22.sam
foo@bar % ls chr_22_*
chr_22_S_1_1.sam        chr_22_S_1_2.sam        chr_22_S_2_1.sam        chr_22_S_2_2.sam
```

The resulting files are named after the samples, each containing the
reads of only one sample.

Please refer to the [`samtools split`
manual](http://www.htslib.org/doc/samtools-split.md) for more details.

The
[`simulate_seq()`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)
parameter `output_dir` sets the SAM output directory. See the following
section for usage examples of this parameter.

### Sample Purity

The *sample purity* represents the concentration of tumour cells in a
sample. More formally, it is the ratio of the number of tumour cells in
the total number of cells in the sample, whether tumour or normal (i.e.,
cells with the sample to the germline and pre-neoplastic mutations).

ProCESS can simulate different sample purity in sequencing simulations.

\
`# simulate the sequencing of a sample in which 70% of the cells are`\
`# tumour cells`\
`seq_results`` ``<-`` `[`simulate_seq`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)`(``phylo_forest``, coverage ``=`` ``2.5``, purity ``=`` ``0.7``,`\
`                            write_SAM ``=`` ``TRUE``, output_dir ``=`` ``"SAM_0.7"``)`\
`#>  [█---------------------------------------] 0% [00m:00s]  [█---------------------------------------] 0% [00m:00s] Processing chr. 22 [█---------------------------------------] 0% [00m:01s] Processing chr. 22 [█---------------------------------------] 1% [00m:02s] Processing chr. 22 [█---------------------------------------] 1% [00m:03s] Processing chr. 22 [█---------------------------------------] 2% [00m:04s] Processing chr. 22 [██--------------------------------------] 3% [00m:05s] Processing chr. 22 [██--------------------------------------] 3% [00m:06s] Processing chr. 22 [██--------------------------------------] 4% [00m:07s] Processing chr. 22 [███-------------------------------------] 5% [00m:08s] Processing chr. 22 [███-------------------------------------] 5% [00m:09s] Processing chr. 22 [███-------------------------------------] 6% [00m:10s] Processing chr. 22 [███-------------------------------------] 7% [00m:11s] Processing chr. 22 [███-------------------------------------] 7% [00m:12s] Processing chr. 22 [████------------------------------------] 8% [00m:13s] Processing chr. 22 [████------------------------------------] 9% [00m:14s] Processing chr. 22 [████------------------------------------] 9% [00m:15s] Processing chr. 22 [█████-----------------------------------] 10% [00m:16s] Processing chr. 22 [█████-----------------------------------] 11% [00m:17s] Processing chr. 22 [█████-----------------------------------] 11% [00m:18s] Processing chr. 22 [█████-----------------------------------] 12% [00m:19s] Processing chr. 22 [██████----------------------------------] 13% [00m:20s] Processing chr. 22 [██████----------------------------------] 13% [00m:21s] Processing chr. 22 [██████----------------------------------] 14% [00m:22s] Processing chr. 22 [███████---------------------------------] 15% [00m:23s] Processing chr. 22 [███████---------------------------------] 15% [00m:24s] Processing chr. 22 [███████---------------------------------] 16% [00m:25s] Processing chr. 22 [███████---------------------------------] 17% [00m:26s] Processing chr. 22 [███████---------------------------------] 17% [00m:27s] Processing chr. 22 [████████--------------------------------] 18% [00m:28s] Processing chr. 22 [████████--------------------------------] 19% [00m:29s] Processing chr. 22 [████████--------------------------------] 19% [00m:30s] Processing chr. 22 [█████████-------------------------------] 20% [00m:31s] Processing chr. 22 [█████████-------------------------------] 21% [00m:32s] Processing chr. 22 [█████████-------------------------------] 21% [00m:33s] Processing chr. 22 [█████████-------------------------------] 22% [00m:34s] Processing chr. 22 [██████████------------------------------] 23% [00m:35s] Processing chr. 22 [██████████------------------------------] 23% [00m:36s] Processing chr. 22 [██████████------------------------------] 24% [00m:37s] Processing chr. 22 [███████████-----------------------------] 25% [00m:38s] Processing chr. 22 [███████████-----------------------------] 25% [00m:39s] Processing chr. 22 [███████████-----------------------------] 26% [00m:40s] Processing chr. 22 [███████████-----------------------------] 27% [00m:41s] Processing chr. 22 [███████████-----------------------------] 27% [00m:42s] Processing chr. 22 [████████████----------------------------] 28% [00m:43s] Processing chr. 22 [████████████----------------------------] 29% [00m:44s] Processing chr. 22 [████████████----------------------------] 29% [00m:45s] Processing chr. 22 [█████████████---------------------------] 30% [00m:46s] Processing chr. 22 [█████████████---------------------------] 31% [00m:47s] Processing chr. 22 [█████████████---------------------------] 32% [00m:48s] Processing chr. 22 [█████████████---------------------------] 32% [00m:49s] Processing chr. 22 [██████████████--------------------------] 33% [00m:50s] Processing chr. 22 [██████████████--------------------------] 34% [00m:51s] Processing chr. 22 [██████████████--------------------------] 34% [00m:52s] Processing chr. 22 [███████████████-------------------------] 35% [00m:53s] Processing chr. 22 [███████████████-------------------------] 36% [00m:54s] Processing chr. 22 [███████████████-------------------------] 36% [00m:55s] Processing chr. 22 [███████████████-------------------------] 37% [00m:56s] Processing chr. 22 [████████████████------------------------] 38% [00m:57s] Processing chr. 22 [████████████████------------------------] 38% [00m:58s] Processing chr. 22 [████████████████------------------------] 39% [00m:59s] Processing chr. 22 [█████████████████-----------------------] 40% [01m:00s] Processing chr. 22 [█████████████████-----------------------] 40% [01m:01s] Processing chr. 22 [█████████████████-----------------------] 41% [01m:02s] Processing chr. 22 [█████████████████-----------------------] 41% [01m:03s] Processing chr. 22 [█████████████████-----------------------] 42% [01m:04s] Processing chr. 22 [██████████████████----------------------] 43% [01m:05s] Processing chr. 22 [██████████████████----------------------] 43% [01m:06s] Processing chr. 22 [██████████████████----------------------] 44% [01m:07s] Processing chr. 22 [██████████████████----------------------] 44% [01m:08s] Processing chr. 22 [███████████████████---------------------] 45% [01m:09s] Processing chr. 22 [███████████████████---------------------] 46% [01m:10s] Processing chr. 22 [███████████████████---------------------] 46% [01m:11s] Processing chr. 22 [███████████████████---------------------] 47% [01m:12s] Processing chr. 22 [███████████████████---------------------] 47% [01m:13s] Processing chr. 22 [████████████████████--------------------] 48% [01m:14s] Processing chr. 22 [████████████████████--------------------] 49% [01m:15s] Processing chr. 22 [████████████████████--------------------] 49% [01m:16s] Processing chr. 22 [█████████████████████-------------------] 50% [01m:17s] Processing chr. 22 [█████████████████████-------------------] 50% [01m:18s] Processing chr. 22 [█████████████████████-------------------] 51% [01m:19s] Processing chr. 22 [█████████████████████-------------------] 52% [01m:20s] Processing chr. 22 [█████████████████████-------------------] 52% [01m:21s] Processing chr. 22 [██████████████████████------------------] 52% [01m:22s] Processing chr. 22 [██████████████████████------------------] 52% [01m:23s] Processing chr. 22 [██████████████████████------------------] 54% [01m:24s] Processing chr. 22 [███████████████████████-----------------] 55% [01m:25s] Processing chr. 22 [███████████████████████-----------------] 55% [01m:26s] Processing chr. 22 [███████████████████████-----------------] 56% [01m:27s] Processing chr. 22 [███████████████████████-----------------] 57% [01m:28s] Processing chr. 22 [███████████████████████-----------------] 57% [01m:29s] Processing chr. 22 [████████████████████████----------------] 58% [01m:30s] Processing chr. 22 [████████████████████████----------------] 58% [01m:31s] Processing chr. 22 [████████████████████████----------------] 58% [01m:32s] Processing chr. 22 [█████████████████████████---------------] 60% [01m:33s] Processing chr. 22 [█████████████████████████---------------] 60% [01m:34s] Processing chr. 22 [█████████████████████████---------------] 61% [01m:35s] Processing chr. 22 [█████████████████████████---------------] 61% [01m:36s] Processing chr. 22 [█████████████████████████---------------] 62% [01m:37s] Processing chr. 22 [██████████████████████████--------------] 63% [01m:38s] Processing chr. 22 [██████████████████████████--------------] 63% [01m:39s] Processing chr. 22 [██████████████████████████--------------] 64% [01m:40s] Processing chr. 22 [██████████████████████████--------------] 64% [01m:41s] Processing chr. 22 [███████████████████████████-------------] 65% [01m:42s] Processing chr. 22 [███████████████████████████-------------] 66% [01m:43s] Processing chr. 22 [███████████████████████████-------------] 66% [01m:44s] Processing chr. 22 [███████████████████████████-------------] 67% [01m:45s] Processing chr. 22 [███████████████████████████-------------] 67% [01m:46s] Processing chr. 22 [████████████████████████████------------] 68% [01m:47s] Processing chr. 22 [████████████████████████████------------] 69% [01m:48s] Processing chr. 22 [████████████████████████████------------] 69% [01m:49s] Processing chr. 22 [█████████████████████████████-----------] 70% [01m:50s] Processing chr. 22 [█████████████████████████████-----------] 71% [01m:51s] Processing chr. 22 [█████████████████████████████-----------] 71% [01m:52s] Processing chr. 22 [█████████████████████████████-----------] 72% [01m:53s] Processing chr. 22 [█████████████████████████████-----------] 72% [01m:54s] Processing chr. 22 [██████████████████████████████----------] 73% [01m:55s] Processing chr. 22 [██████████████████████████████----------] 73% [01m:56s] Processing chr. 22 [██████████████████████████████----------] 74% [01m:57s] Processing chr. 22 [███████████████████████████████---------] 75% [01m:58s] Processing chr. 22 [███████████████████████████████---------] 75% [01m:59s] Processing chr. 22 [███████████████████████████████---------] 76% [02m:00s] Processing chr. 22 [███████████████████████████████---------] 76% [02m:01s] Processing chr. 22 [███████████████████████████████---------] 77% [02m:02s] Processing chr. 22 [███████████████████████████████---------] 77% [02m:03s] Processing chr. 22 [████████████████████████████████--------] 78% [02m:04s] Processing chr. 22 [████████████████████████████████--------] 78% [02m:05s] Processing chr. 22 [████████████████████████████████--------] 78% [02m:06s] Processing chr. 22 [████████████████████████████████--------] 79% [02m:07s] Processing chr. 22 [████████████████████████████████--------] 79% [02m:08s] Processing chr. 22 [█████████████████████████████████-------] 80% [02m:09s] Processing chr. 22 [█████████████████████████████████-------] 80% [02m:10s] Processing chr. 22 [█████████████████████████████████-------] 81% [02m:11s] Processing chr. 22 [█████████████████████████████████-------] 81% [02m:12s] Processing chr. 22 [█████████████████████████████████-------] 82% [02m:13s] Processing chr. 22 [█████████████████████████████████-------] 82% [02m:14s] Processing chr. 22 [█████████████████████████████████-------] 82% [02m:15s] Processing chr. 22 [██████████████████████████████████------] 83% [02m:16s] Processing chr. 22 [██████████████████████████████████------] 83% [02m:17s] Processing chr. 22 [██████████████████████████████████------] 84% [02m:18s] Processing chr. 22 [██████████████████████████████████------] 84% [02m:19s] Processing chr. 22 [███████████████████████████████████-----] 85% [02m:20s] Processing chr. 22 [███████████████████████████████████-----] 85% [02m:21s] Processing chr. 22 [███████████████████████████████████-----] 85% [02m:22s] Processing chr. 22 [███████████████████████████████████-----] 86% [02m:23s] Processing chr. 22 [███████████████████████████████████-----] 86% [02m:24s] Processing chr. 22 [███████████████████████████████████-----] 87% [02m:25s] Processing chr. 22 [███████████████████████████████████-----] 87% [02m:26s] Processing chr. 22 [████████████████████████████████████----] 88% [02m:27s] Processing chr. 22 [████████████████████████████████████----] 88% [02m:28s] Processing chr. 22 [████████████████████████████████████----] 88% [02m:29s] Processing chr. 22 [████████████████████████████████████----] 89% [02m:30s] Processing chr. 22 [████████████████████████████████████----] 89% [02m:31s] Processing chr. 22 [████████████████████████████████████----] 89% [02m:32s] Processing chr. 22 [█████████████████████████████████████---] 90% [02m:33s] Processing chr. 22 [█████████████████████████████████████---] 90% [02m:34s] Processing chr. 22 [█████████████████████████████████████---] 91% [02m:35s] Processing chr. 22 [█████████████████████████████████████---] 91% [02m:36s] Processing chr. 22 [█████████████████████████████████████---] 91% [02m:37s] Processing chr. 22 [█████████████████████████████████████---] 92% [02m:38s] Processing chr. 22 [█████████████████████████████████████---] 92% [02m:39s] Processing chr. 22 [██████████████████████████████████████--] 93% [02m:40s] Processing chr. 22 [██████████████████████████████████████--] 93% [02m:41s] Processing chr. 22 [██████████████████████████████████████--] 93% [02m:42s] Processing chr. 22 [██████████████████████████████████████--] 94% [02m:43s] Processing chr. 22 [██████████████████████████████████████--] 94% [02m:44s] Processing chr. 22 [███████████████████████████████████████-] 95% [02m:45s] Processing chr. 22 [███████████████████████████████████████-] 95% [02m:46s] Processing chr. 22 [███████████████████████████████████████-] 95% [02m:47s] Processing chr. 22 [███████████████████████████████████████-] 96% [02m:48s] Processing chr. 22 [███████████████████████████████████████-] 96% [02m:49s] Processing chr. 22 [███████████████████████████████████████-] 97% [02m:50s] Processing chr. 22 [███████████████████████████████████████-] 97% [02m:51s] Processing chr. 22 [████████████████████████████████████████] 98% [02m:52s] Processing chr. 22 [████████████████████████████████████████] 98% [02m:53s] Processing chr. 22 [████████████████████████████████████████] 98% [02m:54s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:55s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:56s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:57s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:58s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:59s] Processing chr. 22 [████████████████████████████████████████] 99% [03m:00s] Processing chr. 22 [████████████████████████████████████████] 99% [03m:01s] Processing chr. 22 [████████████████████████████████████████] 99% [03m:02s] Processing chr. 22 [████████████████████████████████████████] 99% [03m:03s] Processing chr. 22 [████████████████████████████████████████] 99% [03m:04s] Processing chr. 22 [████████████████████████████████████████] 99% [03m:05s] Processing chr. 22 [████████████████████████████████████████] 99% [03m:06s] Processing chr. 22 [████████████████████████████████████████] 99% [03m:07s] Processing chr. 22 [████████████████████████████████████████] 100% [03m:08s] Reads simulated`\
\
`sam_files`` ``<-`` `[`list.files`](https://rdrr.io/r/base/list.files.html)`(``"SAM_0.7/"``)`\
\
`ex_file`` ``<-`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``"SAM_0.7/"``, ``sam_files``[``1``]``, sep ``=`` ``""``)`\
`for`` ``(``line`` ``in`` `[`readLines`](https://rdrr.io/r/base/readLines.html)`(``ex_file``, n ``=`` ``10``)``)`` ``{`\
`  `[`cat`](https://rdrr.io/r/base/cat.html)`(`[`paste`](https://rdrr.io/r/base/paste.html)`(``line``, ``"\n"``)``)`\
`}`\
`#> @HD  VN:1.6  SO:unknown `\
`#> @SQ  SN:22   LN:51304566 AN:chr22, chromosome22,chromosome_22,chr_22 `\
`#> @RG  ID:S_1_1    SM:S_1_1    PL:ILLUMINA `\
`#> @RG  ID:S_1_2    SM:S_1_2    PL:ILLUMINA `\
`#> @RG  ID:S_2_1    SM:S_2_1    PL:ILLUMINA `\
`#> @RG  ID:S_2_2    SM:S_2_2    PL:ILLUMINA `\
`#> @RG  ID:normal sample    SM:normal sample    PL:ILLUMINA `\
`#> r2200000000019   16  22  16518001    93  150M    *   0   0   AATCTTTTCTGAGGACAAACTAACAGAACTCAGTAGGAGCATTGTACAATCCTTTGTGAGGGAAAAATATTCAGACCTTGTAGCAGTCTTCTGGAATCCTATGTGAGGGAAAAACATTCAGACCCTCACTGCAGTGTTCTCAAATCCAAC  FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF  RG:Z:S_1_1  NM:i:0  CB:Z:00000HYP `\
`#> r2200000000020   16  22  17268151    93  150M    *   0   0   CTGGTGTTCAAGGAAAAGCTGGGTGCAATGGCTCACACCTGTAATCGCAGCTATTTGGGAGGCGGAGGCGGGTGGATCACATGTGGTCAGGAGTTTCAGAGCAGAGTGCCCAACATGGTGAAACTGTGTCTCTACTAAAAATACAAAAAT  FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF  RG:Z:S_1_1  NM:i:0  CB:Z:00000HYP `\
`#> r2200000000021   16  22  19918501    93  150M    *   0   0   TAGGGGCCCTAAAAGCTTCGAGGCCTTGCCACGAAGTATACAGAATACATACCCTCCTTGGCACAAGCCAGGCCACCAGATCCCCCGCCGACCACCAGGAGATCATAGTCCCGCTGACCTGCTGAGAGAAGGGATGAGAGGTGGGACGGA  FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF  RG:Z:S_1_1  NM:i:0  CB:Z:00000HYP`

The default value of the parameter `purity` is 1, i.e.,
[`simulate_seq()`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)
assumes all the cells in the sample to be neoplastic by default.

The function
[`simulate_normal_seq()`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_normal_seq.md)
simulates the sequencing of a sample whose cells have germline and
pre-neoplastic mutations. The pre-neoplastic mutations can be avoided by
setting the optional parameter `with_pre_neoplastic`.

### Simulating Sequencing Errors

To simulate sequencing errors, users need to specify a sequencer to the
function
[`simulate_seq()`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md).

At the moment, there are only two natures implementing sequencers: the
`ErrorlessIlluminaSequencer` class and the `BasicIlluminaSequencer`
natures.

#### The `ErrorlessIlluminaSequencer` Class

This class models a perfect Illumina sequencer. No sequencing errors are
produced, and all the bases have the maximum quality.

The following code simulates the sequencing by using this kind of
sequencer.

\
`# build an error-free Illumina sequencer`\
`no_error_seq`` ``<-`` `[`ErrorlessIlluminaSequencer`](https://caravagnalab.github.io/ProCESS/1.3/reference/ErrorlessIlluminaSequencer.md)`(``)`\
\
`# let us simulate a 2.5x sequencing of the four sample`\
`# on the error-free sequencer`\
`seq_results`` ``<-`` `[`simulate_seq`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)`(``phylo_forest``, sequencer ``=`` ``no_error_seq``,`\
`                            coverage ``=`` ``2.5``)`

#### The `BasicIlluminaSequencer` Class

This class sets a sequencing error rate independent of the base in which
the error occurs, from the base position in the read and the read
position on the genome.

\
`# build a basic Illumina sequencer model in which errors occur`\
`# at rate 4e-3 per base`\
`basic_seq`` ``<-`` `[`BasicIlluminaSequencer`](https://caravagnalab.github.io/ProCESS/1.3/reference/BasicIlluminaSequencer.md)`(``4e-3``)`\
\
`# let us simulate a 2.5x sequencing of the four sample`\
`# on the error-free sequencer`\
`seq_results`` ``<-`` `[`simulate_seq`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)`(``phylo_forest``, sequencer ``=`` ``basic_seq``,`\
`                            coverage ``=`` ``2.5``, write_SAM ``=`` ``TRUE``)`

### Chromosome Sequencing

The function
[`simulate_seq()`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)
allows users to simulate the sequencing of a selection of the reference
chromosomes by using the parameter `chromosomes`.

\
`# let us simulate a 2.5x sequencing of the chromosomes 22 and`\
`# X of the four samples`\
`seq_results`` ``<-`` `[`simulate_seq`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)`(``phylo_forest``, chromosomes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"22"``, ``"X"``)``,`\
`                            coverage ``=`` ``2.5``, write_SAM ``=`` ``TRUE``)`

### Targeting Regions

Users can simulate the sequencing of target regions by using the
parameter `target_regions`. This optional parameter accepts a data frame
having the columns `chr`, `begin`, and `end` and whose rows represent
the regions targeted by the sequencing.

\
\
`# define target regions`\
`target_regions`` ``<-``  `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``chr ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"22"``, ``"22"``)``,`\
`                              begin ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``20000000``, ``30000000``)``,`\
`                              end ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``21000000``, ``31000000``)``)`\
\
`# let us simulate a 50x coverage sequencing of the target regions`\
`# of the collected samples`\
`seq_results`` ``<-`` `[`simulate_seq`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)`(``phylo_forest``, target_regions ``=`` ``target_regions``,`\
`                            coverage ``=`` ``50``)`

### PCR Amplification

Insert fragments can be amplified using PCR before sequencing. PCR
amplification is associated to the
[`simulate_seq()`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)/[`simulate_normal_seq()`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_normal_seq.md)’s
parameters `PCR_cycles`, `PCR_efficiency`, and `PCR_error_rate`.

\
\
`# let us simulate a 50x coverage sequencing of the target regions`\
`# of the collected samples after 5 cycles of PCR`\
`seq_results`` ``<-`` `[`simulate_seq`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)`(``phylo_forest``, target_regions ``=`` ``target_regions``,`\
`                            coverage ``=`` ``5``, PCR_cycles ``=`` ``5``,`\
`                            PCR_efficiency ``=`` ``0.95``, PCR_error_rate ``=`` ``1e-4``)`

### Updating the SAM Output Directory

Users may want to simulate sequencing in multiple steps, for instance,
by splitting it by chromosome or reaching the aimed coverage with
different simulations. However, ProCESS prevents successive writing in
the same directory by default. The Boolean parameter `update_SAM` allows
multiple writes in the same directory.

\
`# the default SAM directory already exists`\
`sam_files`` ``<-`` `[`list.files`](https://rdrr.io/r/base/list.files.html)`(``"ProCESS_SAM/"``)`\
\
`# since the default save directory already exists, any call to`\
`` # `simulate_seq` throws an error ``\
[`tryCatch`](https://rdrr.io/r/base/conditions.html)`(`\
`  ``{`\
`    `[`simulate_seq`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)`(``phylo_forest``, coverage ``=`` ``2.5``, write_SAM ``=`` ``TRUE``)`\
`  ``}``,`\
`  error ``=`` ``function``(``e``)`` ``{`\
`    `[`print`](https://rdrr.io/r/base/print.html)`(``e``)`\
`  ``}`\
`)`\
`#> <CLONES::Error<std::domain_error> in eval(expr, envir): "ProCESS_SAM" already exists.>`\
\
`` # setting `update_SAM` to TRUE enables successive writing in ``\
`# the output directory`\
`seq_results`` ``<-`` `[`simulate_seq`](https://caravagnalab.github.io/ProCESS/1.3/reference/simulate_seq.md)`(``phylo_forest``, coverage ``=`` ``2.5``,`\
`                            write_SAM ``=`` ``TRUE``, update_SAM ``=`` ``TRUE``)`\
`#>  [█---------------------------------------] 0% [00m:00s]  [█---------------------------------------] 0% [00m:00s] Processing chr. 22 [█---------------------------------------] 0% [00m:01s] Processing chr. 22 [█---------------------------------------] 1% [00m:02s] Processing chr. 22 [█---------------------------------------] 2% [00m:03s] Processing chr. 22 [█---------------------------------------] 2% [00m:04s] Processing chr. 22 [██--------------------------------------] 3% [00m:05s] Processing chr. 22 [██--------------------------------------] 4% [00m:06s] Processing chr. 22 [███-------------------------------------] 5% [00m:07s] Processing chr. 22 [███-------------------------------------] 6% [00m:08s] Processing chr. 22 [███-------------------------------------] 6% [00m:09s] Processing chr. 22 [███-------------------------------------] 7% [00m:10s] Processing chr. 22 [████------------------------------------] 8% [00m:11s] Processing chr. 22 [████------------------------------------] 9% [00m:12s] Processing chr. 22 [█████-----------------------------------] 10% [00m:13s] Processing chr. 22 [█████-----------------------------------] 10% [00m:14s] Processing chr. 22 [█████-----------------------------------] 11% [00m:15s] Processing chr. 22 [█████-----------------------------------] 12% [00m:16s] Processing chr. 22 [██████----------------------------------] 13% [00m:17s] Processing chr. 22 [██████----------------------------------] 14% [00m:18s] Processing chr. 22 [██████----------------------------------] 14% [00m:19s] Processing chr. 22 [███████---------------------------------] 15% [00m:20s] Processing chr. 22 [███████---------------------------------] 16% [00m:21s] Processing chr. 22 [███████---------------------------------] 17% [00m:22s] Processing chr. 22 [████████--------------------------------] 18% [00m:23s] Processing chr. 22 [████████--------------------------------] 18% [00m:24s] Processing chr. 22 [████████--------------------------------] 19% [00m:25s] Processing chr. 22 [█████████-------------------------------] 20% [00m:26s] Processing chr. 22 [█████████-------------------------------] 21% [00m:27s] Processing chr. 22 [█████████-------------------------------] 22% [00m:28s] Processing chr. 22 [█████████-------------------------------] 22% [00m:29s] Processing chr. 22 [██████████------------------------------] 23% [00m:30s] Processing chr. 22 [██████████------------------------------] 24% [00m:31s] Processing chr. 22 [███████████-----------------------------] 25% [00m:32s] Processing chr. 22 [███████████-----------------------------] 25% [00m:33s] Processing chr. 22 [███████████-----------------------------] 26% [00m:34s] Processing chr. 22 [███████████-----------------------------] 27% [00m:35s] Processing chr. 22 [████████████----------------------------] 28% [00m:36s] Processing chr. 22 [████████████----------------------------] 29% [00m:37s] Processing chr. 22 [████████████----------------------------] 29% [00m:38s] Processing chr. 22 [█████████████---------------------------] 30% [00m:39s] Processing chr. 22 [█████████████---------------------------] 31% [00m:40s] Processing chr. 22 [█████████████---------------------------] 32% [00m:41s] Processing chr. 22 [██████████████--------------------------] 33% [00m:42s] Processing chr. 22 [██████████████--------------------------] 33% [00m:43s] Processing chr. 22 [██████████████--------------------------] 34% [00m:44s] Processing chr. 22 [███████████████-------------------------] 35% [00m:45s] Processing chr. 22 [███████████████-------------------------] 36% [00m:46s] Processing chr. 22 [███████████████-------------------------] 37% [00m:47s] Processing chr. 22 [███████████████-------------------------] 37% [00m:48s] Processing chr. 22 [████████████████------------------------] 38% [00m:49s] Processing chr. 22 [████████████████------------------------] 39% [00m:50s] Processing chr. 22 [█████████████████-----------------------] 40% [00m:51s] Processing chr. 22 [█████████████████-----------------------] 40% [00m:52s] Processing chr. 22 [█████████████████-----------------------] 41% [00m:53s] Processing chr. 22 [█████████████████-----------------------] 42% [00m:54s] Processing chr. 22 [██████████████████----------------------] 43% [00m:55s] Processing chr. 22 [██████████████████----------------------] 44% [00m:56s] Processing chr. 22 [██████████████████----------------------] 44% [00m:57s] Processing chr. 22 [███████████████████---------------------] 45% [00m:58s] Processing chr. 22 [███████████████████---------------------] 46% [00m:59s] Processing chr. 22 [███████████████████---------------------] 47% [01m:00s] Processing chr. 22 [███████████████████---------------------] 47% [01m:01s] Processing chr. 22 [████████████████████--------------------] 48% [01m:02s] Processing chr. 22 [████████████████████--------------------] 49% [01m:03s] Processing chr. 22 [████████████████████--------------------] 49% [01m:04s] Processing chr. 22 [█████████████████████-------------------] 50% [01m:05s] Processing chr. 22 [█████████████████████-------------------] 51% [01m:06s] Processing chr. 22 [█████████████████████-------------------] 51% [01m:07s] Processing chr. 22 [█████████████████████-------------------] 52% [01m:08s] Processing chr. 22 [██████████████████████------------------] 52% [01m:09s] Processing chr. 22 [██████████████████████------------------] 54% [01m:10s] Processing chr. 22 [██████████████████████------------------] 54% [01m:11s] Processing chr. 22 [███████████████████████-----------------] 55% [01m:12s] Processing chr. 22 [███████████████████████-----------------] 56% [01m:13s] Processing chr. 22 [███████████████████████-----------------] 56% [01m:14s] Processing chr. 22 [███████████████████████-----------------] 57% [01m:15s] Processing chr. 22 [████████████████████████----------------] 58% [01m:16s] Processing chr. 22 [████████████████████████----------------] 58% [01m:17s] Processing chr. 22 [████████████████████████----------------] 58% [01m:18s] Processing chr. 22 [█████████████████████████---------------] 60% [01m:19s] Processing chr. 22 [█████████████████████████---------------] 61% [01m:20s] Processing chr. 22 [█████████████████████████---------------] 61% [01m:21s] Processing chr. 22 [█████████████████████████---------------] 62% [01m:22s] Processing chr. 22 [██████████████████████████--------------] 63% [01m:23s] Processing chr. 22 [██████████████████████████--------------] 63% [01m:24s] Processing chr. 22 [██████████████████████████--------------] 64% [01m:25s] Processing chr. 22 [███████████████████████████-------------] 65% [01m:26s] Processing chr. 22 [███████████████████████████-------------] 65% [01m:27s] Processing chr. 22 [███████████████████████████-------------] 66% [01m:28s] Processing chr. 22 [███████████████████████████-------------] 67% [01m:29s] Processing chr. 22 [████████████████████████████------------] 68% [01m:30s] Processing chr. 22 [████████████████████████████------------] 68% [01m:31s] Processing chr. 22 [████████████████████████████------------] 69% [01m:32s] Processing chr. 22 [█████████████████████████████-----------] 70% [01m:33s] Processing chr. 22 [█████████████████████████████-----------] 70% [01m:34s] Processing chr. 22 [█████████████████████████████-----------] 71% [01m:35s] Processing chr. 22 [█████████████████████████████-----------] 72% [01m:36s] Processing chr. 22 [█████████████████████████████-----------] 72% [01m:37s] Processing chr. 22 [██████████████████████████████----------] 73% [01m:38s] Processing chr. 22 [██████████████████████████████----------] 74% [01m:39s] Processing chr. 22 [███████████████████████████████---------] 75% [01m:40s] Processing chr. 22 [███████████████████████████████---------] 75% [01m:41s] Processing chr. 22 [███████████████████████████████---------] 76% [01m:42s] Processing chr. 22 [███████████████████████████████---------] 77% [01m:43s] Processing chr. 22 [███████████████████████████████---------] 77% [01m:44s] Processing chr. 22 [████████████████████████████████--------] 78% [01m:45s] Processing chr. 22 [████████████████████████████████--------] 78% [01m:46s] Processing chr. 22 [████████████████████████████████--------] 79% [01m:47s] Processing chr. 22 [████████████████████████████████--------] 79% [01m:48s] Processing chr. 22 [█████████████████████████████████-------] 80% [01m:49s] Processing chr. 22 [█████████████████████████████████-------] 80% [01m:50s] Processing chr. 22 [█████████████████████████████████-------] 81% [01m:51s] Processing chr. 22 [█████████████████████████████████-------] 81% [01m:52s] Processing chr. 22 [█████████████████████████████████-------] 82% [01m:53s] Processing chr. 22 [█████████████████████████████████-------] 82% [01m:54s] Processing chr. 22 [██████████████████████████████████------] 83% [01m:55s] Processing chr. 22 [██████████████████████████████████------] 83% [01m:56s] Processing chr. 22 [██████████████████████████████████------] 83% [01m:57s] Processing chr. 22 [██████████████████████████████████------] 84% [01m:58s] Processing chr. 22 [██████████████████████████████████------] 84% [01m:59s] Processing chr. 22 [███████████████████████████████████-----] 85% [02m:00s] Processing chr. 22 [███████████████████████████████████-----] 85% [02m:01s] Processing chr. 22 [███████████████████████████████████-----] 86% [02m:02s] Processing chr. 22 [███████████████████████████████████-----] 86% [02m:03s] Processing chr. 22 [███████████████████████████████████-----] 87% [02m:04s] Processing chr. 22 [███████████████████████████████████-----] 87% [02m:05s] Processing chr. 22 [████████████████████████████████████----] 88% [02m:06s] Processing chr. 22 [████████████████████████████████████----] 88% [02m:07s] Processing chr. 22 [████████████████████████████████████----] 88% [02m:08s] Processing chr. 22 [████████████████████████████████████----] 89% [02m:09s] Processing chr. 22 [████████████████████████████████████----] 89% [02m:10s] Processing chr. 22 [█████████████████████████████████████---] 90% [02m:11s] Processing chr. 22 [█████████████████████████████████████---] 90% [02m:12s] Processing chr. 22 [█████████████████████████████████████---] 90% [02m:13s] Processing chr. 22 [█████████████████████████████████████---] 91% [02m:14s] Processing chr. 22 [█████████████████████████████████████---] 91% [02m:15s] Processing chr. 22 [█████████████████████████████████████---] 92% [02m:16s] Processing chr. 22 [█████████████████████████████████████---] 92% [02m:17s] Processing chr. 22 [██████████████████████████████████████--] 93% [02m:18s] Processing chr. 22 [██████████████████████████████████████--] 93% [02m:19s] Processing chr. 22 [██████████████████████████████████████--] 94% [02m:20s] Processing chr. 22 [██████████████████████████████████████--] 94% [02m:21s] Processing chr. 22 [███████████████████████████████████████-] 95% [02m:22s] Processing chr. 22 [███████████████████████████████████████-] 95% [02m:23s] Processing chr. 22 [███████████████████████████████████████-] 96% [02m:24s] Processing chr. 22 [███████████████████████████████████████-] 96% [02m:25s] Processing chr. 22 [███████████████████████████████████████-] 96% [02m:26s] Processing chr. 22 [███████████████████████████████████████-] 97% [02m:27s] Processing chr. 22 [███████████████████████████████████████-] 97% [02m:28s] Processing chr. 22 [████████████████████████████████████████] 98% [02m:29s] Processing chr. 22 [████████████████████████████████████████] 98% [02m:30s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:31s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:32s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:33s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:34s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:35s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:36s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:37s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:38s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:39s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:40s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:41s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:42s] Processing chr. 22 [████████████████████████████████████████] 99% [02m:43s] Processing chr. 22 [████████████████████████████████████████] 100% [02m:44s] Reads simulated`

When the output directory already contains a SAM file associated with a
chromosome, the alignments on that chromosome are saved in a file whose
name is the first available, having the format
`"chr_{chromosome name}_{natural number}.sam"`.

\
[`list.files`](https://rdrr.io/r/base/list.files.html)`(``"ProCESS_SAM/"``)`\
`#> [1] "chr_22_0.sam" "chr_22.sam"`

Li, Heng, Bob Handsaker, Alec Wysoker, et al. 2009. “The Sequence
Alignment/Map format and SAMtools.” *Bioinformatics* 25 (16): 2078–79.
<https://doi.org/10.1093/bioinformatics/btp352>.

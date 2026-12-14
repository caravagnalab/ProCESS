# ProCESS

`ProCESS` stands for Programmable Cancer Evolution Spatial Simulator. It
is an R wrapper for
[CLONES](https://github.com/albertocasagrande/CLONES), a C++ tumour
evolution simulator, and provides additional plotting functions.

------------------------------------------------------------------------

#### Help and support

[![ProCESS GitHub
Pages](https://img.shields.io/badge/GitHub%20Pages-https://caravagnalab.github.io/ProCESS/1.3-yellow.svg)](https://caravagnalab.github.io/ProCESS/1.3)

------------------------------------------------------------------------

### Installation

In order to install the development version of `ProCESS`, you need:

- [R and Rtools](https://cran.r-project.org)

- the R package [`pak`](https://pak.r-lib.org)

- [git](https://git-scm.com/downloads)

When the requirements have been satisfied, issue the R command:

\
`pak``::`[`pak`](https://pak.r-lib.org/reference/pak.html)`(``"caravagnalab/ProCESS@1.3"``)`

------------------------------------------------------------------------

### A Simple Example

Once `ProCESS` has been install, it can be loaded as follows.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ProCESS`](https://caravagnalab.github.io/ProCESS/1.3)`)`

Then, we can define a tissue model with 2 epigenetic states, `E1` and
`E2`, and 2 mutants, `A` and `B`, and let the model evolve until the
number of cells in mutant `B` with epigenetic state `E1` are less than
20k. The resulting simulated tissue can be sampled.

\
`# set the seed of the random number generator for repeatability`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``0``)`\
\
`# create a tissue simulation with two epigenetic states`\
`sim`` ``<-`` `[`TissueSimulation`](https://caravagnalab.github.io/ProCESS/1.3/reference/TissueSimulation.md)`(``epigenetic_states ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"E1"``, ``"E2"``)``,`\
`                        width ``=`` ``300``, height ``=`` ``300``)`\
\
`# add a mutant "A" and set its species rates`\
`sim``$``add_mutant``(``"A"``, `[`list`](https://rdrr.io/r/base/list.html)`(``E1 ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``duplication ``=`` ``2``, death ``=`` ``1``, E2 ``=`` ``0.12``)``,`\
`                         E2 ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``duplication ``=`` ``0.8``, death ``=`` ``0.1``, E1 ``=`` ``0.12``)``)``)`\
\
`# place one cell of "A" in epigenetic state "E1"`\
`sim``$``place_cell``(``"A[E1]"``, ``150``, ``150``)`\
\
`# let the simulation evolve until the species "A[E2]" has less than 10 cells`\
`sim``$``run_up_to_size``(``"A[E2]"``, ``10``)`\
`#>  [████████████████████████████████████████] 100% [00m:00s] Saving snapshot                                           `\
\
`# add a mutant "B" and set its species rates`\
`sim``$``add_mutant``(``"B"``, `[`list`](https://rdrr.io/r/base/list.html)`(``E1 ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``duplication ``=`` ``3``, death ``=`` ``1``, E2 ``=`` ``0.12``)``,`\
`                         E2 ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``duplication ``=`` ``1.3``, death ``=`` ``1``, E1 ``=`` ``0.12``)``)``)`\
\
`# choose a border cell in "A" and let one of its progeny mutate in "B"`\
`sim``$``mutate_progeny``(``sim``$``choose_border_cell_in``(``"A"``)``, ``"B"``)`\
\
`# let the simulation evolve until the species "A[E2]" has less than 3000 cells`\
`# avoid the progress bar`\
`sim``$``run_up_to_size``(``"B[E1]"``, ``2e4``, quiet ``=`` ``TRUE``)`\
\
`# plot the tissue`\
[`plot_tissue`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_tissue.md)`(``sim``)`

![Pre-sampling tissue.](reference/figures/README-tissue-1.png)

\
\
`# collect 3 samples: "Sample_A", "Sample_B", and "Sample_C"`\
`sim``$``sample_cells``(``"Sample_A"``, `[`c`](https://rdrr.io/r/base/c.html)`(``125``, ``125``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``175``, ``175``)``)`\
`sim``$``sample_cells``(``"Sample_B"``, `[`c`](https://rdrr.io/r/base/c.html)`(``175``, ``175``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``225``, ``225``)``)`\
`sim``$``sample_cells``(``"Sample_C"``, `[`c`](https://rdrr.io/r/base/c.html)`(``50``, ``100``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``100``, ``150``)``)`\
\
`# plot the tissue`\
[`plot_tissue`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_tissue.md)`(``sim``)`

![Post-sampling tissue.](reference/figures/README-tissue-2.png)

The collected samples can be used to build a sample forest whose nodes
represent simulated cells. The forest can be plot and annotate.

\
`# get the sample forest`\
`sample_forest`` ``<-`` ``sim``$``get_sample_forest``(``)`\
\
`# plot it`\
[`plot_forest`](https://caravagnalab.github.io/ProCESS/1.3/reference/plot_forest.md)`(``sample_forest``)`` ``%>%`` `\
`  `[`annotate_forest`](https://caravagnalab.github.io/ProCESS/1.3/reference/annotate_forest.md)`(``sample_forest``)`

![Sample forest](reference/figures/README-forest-1.png)

Finally, `ProCESS` can label each node in the forest by the genome of
the corresponding cell and also simulate the DNA sequencing of the
sampled cells.

For all the details about the above model and more advanced usage
examples, please refer to

[![ProCESS GitHub
Pages](https://img.shields.io/badge/GitHub%20Pages-https://caravagnalab.github.io/ProCESS/1.3-yellow.svg)](https://caravagnalab.github.io/ProCESS/1.3)

------------------------------------------------------------------------

#### Copyright and contacts

- Alberto Casagrande, Computational Biology and Bioinformatics at UniUd.
- Giulio Caravagna, Cancer Data Science (CDS) Laboratory.

[![Alberto Casagrande’s
GitHub](https://img.shields.io/badge/Github-albertocasagrande-seagreen.svg)](https://github.com/albertocasagrande/)
[![CaravagnaLab
GitHub](https://img.shields.io/badge/CDS%20Lab%20Github-caravagnalab-seagreen.svg)](https://github.com/caravagnalab/)
[![Computational Biology and Bioinformatics at UniUd
Page](https://img.shields.io/badge/CBB%20Lab%20webpage-https://bioinf.dimi.uniud.it/-blue.svg)](https://bioinf.dimi.uniud.it/)
[![CaravagnaLab
Page](https://img.shields.io/badge/CDS%20Lab%20webpage-https://www.caravagnalab.org/-red.svg)](https://www.caravagnalab.org/)

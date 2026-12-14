# SCOUT

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ProCESS`](https://caravagnalab.github.io/ProCESS/1.3)`)`\
`#> `\
`#> Attaching package: 'ProCESS'`\
`#> The following object is masked from 'package:utils':`\
`#> `\
`#>     example`

The Simulated Cohort of Universal Tumours (SCOUT) is a ProCESS-generated
cohort, containing prototypical tumours with matched sequencing data. As
in other fields of Machine Learning, the intent of SCOUT is to become a
standard to benchmark algorithms for:

- mutation calling;
- copy number alteration calling;
- mutational signatures deconvolution;
- tumour subclonal deconvolution.

The main features of SCOUT are:

- a cohort that contains realistic tumours inspired from adenocarcinomas
  (colorectal and lung), leukaemias (chronic lymphocytic and acute
  myeloid), breast cancer and glioblastoma;
- for each simulated tumour, both multi-region and/or longitudinal data,
  with different configurations of sample purity and sequencing
  coverage;
- for some tumours, the simulated effect of treatment following typical
  patterns for each tumour type, including resistance caused by
  pre-existing or de novo tumour clones;
- data available in the format of simulated read counts, or as raw
  sequencing reads (FASTq) to be streamlined in any bioinformatics
  pipeline, with raw data in the format of whole-genome or whole-exome
  sequencing.

With a total of 30 TB of data, SCOUT samples can be used to benchmark
pretty much most standard computational methods commonly used in the
cancer genomics field.

## Summary statistics

Once the cohort is generated, we could report the total number of
mutations, CNAs, clones, etc.

## Simulated tumours

[TABLE]

**Legend:** Primary (P), Relapse (R), Number of simulated clones (n),
Number of sampled time-points (t), Total number of biopsies (b).

### SPN01

![SPN01](img/SCOUT/SPN01.png)\

SPN01 is a prototype micro-satellite stable (MSS) colorectal cancer
composed of 4 clones, with one dominant clone at sampling. The dominant
clone harbours a full inactivation of the APC gene by point mutation and
concurrent loss of heterozygosity (LOH) of the wild-type allele,
together with two activating mutations in the KRAS and PIK3CA oncogenes.

SPN01 is profiled across multiple regions, with 3 samples collected at
the same time-point.

### SPN02

![SPN02](img/SCOUT/SPN02.png)\

SPN02 is a prototype micro-satellite instable (MSI) colorectal cancer
composed of 3 clones, with one dominant clone at sampling. The dominant
clone harbours a mutant BRAF, PIK3CA and MSH6. The MSH6 mutation makes
the tumour hypermutant, enabling a specific mutational signature.

SPN02 is profiled by multi-region, with 2 samples collected at the same
time-point.

### SPN03

![SPN03](img/SCOUT/SPN03.png)\

SPN03 is a prototype chronic lymphocytic leukaemia composed of 3 clones,
with one eventually becoming largely dominant but still expanding. The
largest clone harbours activating mutations in NOTCH1 and KRAS, and the
last expanding subclone is not linked to any specific genetic mutation
or copy number driver event.

SPN03 is profiled in a watch-and-wait scenario (an active surveillance
approach in which the patient is observed until white blood cell counts
exceed a threshold), acquiring one sample at each of 4 time points, with
distinct clonal compositions reflecting the ongoing dynamics.

### SPN04

![SPN04](img/SCOUT/SPN04.png)\

SPN02 is a prototype acute myeloid leukaemia composed of 3 clones, with
one becoming dominant at every sampling. The dominant clone harbours a
mutant IDH1, a copy number gain of KRAS and a mutant NRAS.

SPN01 is profiled before and after platinum-based chemotherapy,
relapsing with the same clone presented before treatment. Chemotherapy
generates a mutational signature specific during its exposure.

### SPN05

![SPN05](img/SCOUT/SPN05.png)\

SPN05 is a prototype mismatch-repair-deficient breast cancer composed of
5 clones, with three detectable at sampling. The ancestral clone
harbours a mutant TP53 and a full BRCA2 inactivation by joint mutation
and LOH (also linked to a specific mutational signature). The two
expanding subclones are both associated with copy numbers: one has
ongoing TP53 LOH, the other CDKN2A LOH.

SPN05 is profiled at a single time-point with three biopsies, reflecting
the distinct tumour composition in terms of clone distribution.

### SPN06

![SPN06](img/SCOUT/SPN06.png)\

SPN06 is a prototype smoking-associated lung adenocarcinoma, with 6
clones that compete over time during two lines of treatment. The main
clonal population is driven by mutant TP53 and STK11, but it harbours
two subclones: one associated with an EGFR amplification and one with a
KEAP1 mutation. Upon chemo-immunotherapy (which leaves a mutational
signature), a KRAS-driven subclone drives relapse, whereas the two other
subclones are eradicated by treatment. Upon a second line of
chemotherapy (which does not leave a mutational signature), resistance
is driven by an acquired amplification of the mutant KRAS allele.

SPN06 is profiled at three time points: before treatment and at relapse
after each treatment. The two diagnostic biopsies are polyclonal,
whereas the relapse biopsies are monoclonal.

### SPN07

![SPN07](img/SCOUT/SPN07.png)\

SPN06 is a prototype glioblastoma with 6 clones that compete over time
during a single line of treatment. The main clonal population is driven
by inactivated PTEN (mutation and LOH), but it manifests two subclones:
one associated with an ATRX1 mutation and one with an NF1 mutation. Upon
chemotherapy with timolozomide (which causes an MSH6 mutation and
microsatellite instability), resistance is achieved by a hypermutant
subclone. Within the relapse clone, an extra subclone emerges due to a
TP53 mutation.

SPN07 is profiled at two time points, before treatment and at relapse
after each treatment. The three diagnostic and two relapse biopsies are
polyclonal.

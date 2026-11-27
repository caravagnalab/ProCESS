# Column names used through data masking in dplyr verbs and ggplot2
# aesthetics. Declaring them avoids the "no visible binding for global
# variable" notes of `R CMD check`.
utils::globalVariables(c(
  ".", "%", "abs_pos", "allele", "alpha", "alpha_level", "alt", "ancestor",
  "BAF", "begin", "birth_time", "cause", "cell_id", "chr", "code",
  "color_label", "counts", "death", "depth", "dest", "DP", "DP.normal",
  "DP.tumour", "DR", "driver_id", "driver_type", "duplication", "edge_alpha",
  "end_time", "epistate", "event", "exposure", "fired",
  "first.child.epistate", "from", "Generation", "highlight", "id", "Identity",
  "label", "labels.tumour", "labels.x", "labels.y", "line_pos", "mean_pos",
  "mutant", "name", "nature", "NV", "overall", "PANEL", "Parent",
  "Population", "position_x", "position_y", "prefix", "progeny", "rate",
  "ref", "shape_label", "species", "t_end", "to", "type", "VAF", "VAF.x",
  "VAF.y", "value", "x", "y", "y_max"
))

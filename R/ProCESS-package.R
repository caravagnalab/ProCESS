## This file is part of the ProCESS (https://github.com/caravagnalab/ProCESS/).
## Copyright (C) 2023-2026 - Alberto Casagrande <alberto.casagrande@uniud.it>
##
## This program is free software: you can redistribute it and/or modify
## it under the terms of the GNU General Public License as published by
## the Free Software Foundation, either version 3 of the License, or
## (at your option) any later version.
##
## This program is distributed in the hope that it will be useful,
## but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.
##
## You should have received a copy of the GNU General Public License
## along with this program.  If not, see <https://www.gnu.org/licenses/>.

.pkg_env <- new.env(parent = emptyenv())

.pkg_env$progress_bars <- TRUE
.pkg_env$mutant_color_map <- NULL
.pkg_env$epistate_shade_map <- NULL

#' Check whether the progress bars are enabled
#'
#' @description This function checks whether the progress bars are enabled
#'   by default.
#' @details
#' This function checks whether the progress bars are enabled by default.
#' Whether it returns `TRUE`, any ProCESS's function can show a progress
#' bar if not specified differently. If, instead, it returns `FALSE` all the
#' functions avoid to show progress bars during the computation.
#' @usage are_progress_bars_enabled()
#' @return `TRUE` if and only if the progress bars are shown by default.
#' @examples
#' # check whether the progress bars are enabled by default
#' are_progress_bars_enabled()
#'
#' # disable progress bars
#' disable_progress_bars()
#'
#' # check whether the progress bars are enabled by default
#' are_progress_bars_enabled()
#'
#' # enable progress bars
#' enable_progress_bars()
#'
#' # check whether the progress bars are enabled by default
#' are_progress_bars_enabled()
#' @seealso [enable_progress_bars()], [disable_progress_bars()]
#' @export
are_progress_bars_enabled <- function() {
  .pkg_env$progress_bars
}


#' Enable the progress bars by default
#'
#' @description This function enables the progress bars by default.
#' @details
#' This function enables the progress bars by default. Any ProCESS's
#' function can show a progress bar if the function call does not specify
#' differently.
#' @usage enable_progress_bars()
#' @return `TRUE` if and only if the progress bars are shown by default.
#' @examples
#' # set the seed of the random number generator
#' set.seed(0)
#'
#' # build a tissue simulation
#' sim <- TissueSimulation()
#'
#' # add mutant "A" and set its rates
#' sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
#'
#' # place a cell of species "A" in position (500,500)
#' sim$place_cell("A", 500, 500)
#'
#' # check whether the progress bars are enabled by default
#' are_progress_bars_enabled()
#'
#' # run the simulation until "A" accounts for less than 500 cells
#' sim$run_up_to_size("A", 500)
#'
#' # disable progress bars by default
#' disable_progress_bars()
#'
#' # run the simulation until "A" accounts for less than 500 cells
#' sim$run_up_to_size("A", 500)
#'
#' # check whether the progress bars are enabled by default
#' are_progress_bars_enabled()
#'
#' # enable back progress bars by default
#' enable_progress_bars()
#'
#' # run the simulation until "A" accounts for less than 500 cells
#' sim$run_up_to_size("A", 500)
#'
#' # check whether the progress bars are enabled by default
#' are_progress_bars_enabled()
#' @seealso [are_progress_bars_enabled()], [disable_progress_bars()]
#' @export
enable_progress_bars <- function() {
  .pkg_env$progress_bars <- TRUE
}

#' Disable the progress bars by default
#'
#' @description This function disables the progress bars by default.
#' @details
#' This function disables the progress bars by default. All ProCESS's
#' functions do not show any progress bar unless the function call does not
#' specify differently.
#' @usage disable_progress_bars()
#' @examples
#' # set the seed of the random number generator
#' set.seed(0)
#'
#' # build a tissue simulation
#' sim <- TissueSimulation()
#'
#' # add mutant "A" and set its rates
#' sim$add_mutant("A", c(duplication = 0.2, death = 0.01))
#'
#' # place a cell of species "A" in position (500,500)
#' sim$place_cell("A", 500, 500)
#'
#' # check whether the progress bars are enabled by default
#' are_progress_bars_enabled()
#'
#' # run the simulation until "A" accounts for less than 500 cells
#' sim$run_up_to_size("A", 500)
#'
#' # disable progress bars by default
#' disable_progress_bars()
#'
#' # run the simulation until "A" accounts for less than 500 cells
#' sim$run_up_to_size("A", 500)
#'
#' # check whether the progress bars are enabled by default
#' are_progress_bars_enabled()
#'
#' # enable back progress bars by default
#' enable_progress_bars()
#'
#' # run the simulation until "A" accounts for less than 500 cells
#' sim$run_up_to_size("A", 500)
#'
#' # check whether the progress bars are enabled by default
#' are_progress_bars_enabled()
#' @seealso [are_progress_bars_enabled()], [enable_progress_bars()]
#' @export
disable_progress_bars <- function() {
  .pkg_env$progress_bars <- FALSE
}

#' The Whole Genome Doubling constant
#'
#' A constant used to specify a Whole Genome Doubling
#' @export
WGD <- NULL

.onLoad <- function(libname, pkgname) {
  loadModule("Mutants", TRUE)
  loadModule("Mutations", TRUE)
  loadModule("Sequencing", TRUE)
  loadModule("Logics", TRUE)

  ns <- asNamespace(pkgname)

  # define WGD
  cpp_WGD <- new(WholeGenomeDoubling)

  if (exists("WGD", envir = ns, inherits = FALSE)) {
    unlockBinding("WGD", ns)
  }

  assign("WGD", cpp_WGD, envir = ns)

  lockBinding("WGD", ns)

  ## usethis namespace: start
  ## usethis namespace: end
  NULL
}

.onAttach <- function(libname, pkgname) {
  setMethod("+", signature(e1 = "Rcpp_Variable", e2 = "numeric"),
            function(e1, e2) {
              logics_sum(e1, e2)
            }, where = .GlobalEnv)
  setMethod("+", signature(e1 = "numeric", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_sum(e1, e2)
            }, where = .GlobalEnv)
  setMethod("+", signature(e1 = "Rcpp_Expression", e2 = "numeric"),
            function(e1, e2) {
              logics_sum(e1, e2)
            }, where = .GlobalEnv)
  setMethod("+", signature(e1 = "numeric", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_sum(e1, e2)
            }, where = .GlobalEnv)
  setMethod("+", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_sum(e1, e2)
            }, where = .GlobalEnv)
  setMethod("+", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_sum(e1, e2)
            }, where = .GlobalEnv)
  setMethod("+", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_sum(e1, e2)
            }, where = .GlobalEnv)
  setMethod("+", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_sum(e1, e2)
            }, where = .GlobalEnv)

  setMethod("-", signature(e1 = "Rcpp_Variable", e2 = "numeric"),
            function(e1, e2) {
              logics_subtract(e1, e2)
            }, where = .GlobalEnv)
  setMethod("-", signature(e1 = "numeric", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_subtract(e1, e2)
            }, where = .GlobalEnv)
  setMethod("-", signature(e1 = "Rcpp_Expression", e2 = "numeric"),
            function(e1, e2) {
              logics_subtract(e1, e2)
            }, where = .GlobalEnv)
  setMethod("-", signature(e1 = "numeric", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_subtract(e1, e2)
            }, where = .GlobalEnv)
  setMethod("-", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_subtract(e1, e2)
            }, where = .GlobalEnv)
  setMethod("-", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_subtract(e1, e2)
            }, where = .GlobalEnv)
  setMethod("-", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_subtract(e1, e2)
            }, where = .GlobalEnv)
  setMethod("-", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_subtract(e1, e2)
            }, where = .GlobalEnv)

  setMethod("*", signature(e1 = "Rcpp_Variable", e2 = "numeric"),
            function(e1, e2) {
              logics_multiply(e1, e2)
            }, where = .GlobalEnv)
  setMethod("*", signature(e1 = "numeric", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_multiply(e1, e2)
            }, where = .GlobalEnv)
  setMethod("*", signature(e1 = "Rcpp_Expression", e2 = "numeric"),
            function(e1, e2) {
              logics_multiply(e1, e2)
            }, where = .GlobalEnv)
  setMethod("*", signature(e1 = "numeric", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_multiply(e1, e2)
            }, where = .GlobalEnv)
  setMethod("*", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_multiply(e1, e2)
            }, where = .GlobalEnv)
  setMethod("*", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_multiply(e1, e2)
            }, where = .GlobalEnv)
  setMethod("*", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_multiply(e1, e2)
            }, where = .GlobalEnv)
  setMethod("*", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_multiply(e1, e2)
            }, where = .GlobalEnv)

  setMethod(">", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_gt(e1, e2)
            }, where = .GlobalEnv)
  setMethod(">=", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_ge(e1, e2)
            }, where = .GlobalEnv)
  setMethod("==", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_eq(e1, e2)
            }, where = .GlobalEnv)
  setMethod("!=", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_ne(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<=", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_le(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_lt(e1, e2)
            }, where = .GlobalEnv)

  setMethod(">", signature(e1 = "numeric", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_gt(e1, e2)
            }, where = .GlobalEnv)
  setMethod(">=", signature(e1 = "numeric", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_ge(e1, e2)
            }, where = .GlobalEnv)
  setMethod("==", signature(e1 = "numeric", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_eq(e1, e2)
            }, where = .GlobalEnv)
  setMethod("!=", signature(e1 = "numeric", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_ne(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<=", signature(e1 = "numeric", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_le(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<", signature(e1 = "numeric", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_lt(e1, e2)
            }, where = .GlobalEnv)

  setMethod(">", signature(e1 = "Rcpp_Expression", e2 = "numeric"),
            function(e1, e2) {
              logics_gt(e1, e2)
            }, where = .GlobalEnv)
  setMethod(">=", signature(e1 = "Rcpp_Expression", e2 = "numeric"),
            function(e1, e2) {
              logics_ge(e1, e2)
            }, where = .GlobalEnv)
  setMethod("==", signature(e1 = "Rcpp_Expression", e2 = "numeric"),
            function(e1, e2) {
              logics_eq(e1, e2)
            }, where = .GlobalEnv)
  setMethod("!=", signature(e1 = "Rcpp_Expression", e2 = "numeric"),
            function(e1, e2) {
              logics_ne(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<=", signature(e1 = "Rcpp_Expression", e2 = "numeric"),
            function(e1, e2) {
              logics_le(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<", signature(e1 = "Rcpp_Expression", e2 = "numeric"),
            function(e1, e2) {
              logics_lt(e1, e2)
            }, where = .GlobalEnv)

  setMethod(">", signature(e1 = "numeric", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_gt(e1, e2)
            }, where = .GlobalEnv)
  setMethod(">=", signature(e1 = "numeric", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_ge(e1, e2)
            }, where = .GlobalEnv)
  setMethod("==", signature(e1 = "numeric", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_eq(e1, e2)
            }, where = .GlobalEnv)
  setMethod("!=", signature(e1 = "numeric", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_ne(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<=", signature(e1 = "numeric", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_le(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<", signature(e1 = "numeric", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_lt(e1, e2)
            }, where = .GlobalEnv)

  setMethod(">", signature(e1 = "Rcpp_Variable", e2 = "numeric"),
            function(e1, e2) {
              logics_gt(e1, e2)
            }, where = .GlobalEnv)
  setMethod(">=", signature(e1 = "Rcpp_Variable", e2 = "numeric"),
            function(e1, e2) {
              logics_ge(e1, e2)
            }, where = .GlobalEnv)
  setMethod("==", signature(e1 = "Rcpp_Variable", e2 = "numeric"),
            function(e1, e2) {
              logics_eq(e1, e2)
            }, where = .GlobalEnv)
  setMethod("!=", signature(e1 = "Rcpp_Variable", e2 = "numeric"),
            function(e1, e2) {
              logics_ne(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<=", signature(e1 = "Rcpp_Variable", e2 = "numeric"),
            function(e1, e2) {
              logics_le(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<", signature(e1 = "Rcpp_Variable", e2 = "numeric"),
            function(e1, e2) {
              logics_lt(e1, e2)
            }, where = .GlobalEnv)

  setMethod(">", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_gt(e1, e2)
            }, where = .GlobalEnv)
  setMethod(">=", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_ge(e1, e2)
            }, where = .GlobalEnv)
  setMethod("==", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_eq(e1, e2)
            }, where = .GlobalEnv)
  setMethod("!=", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_ne(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<=", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_le(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<", signature(e1 = "Rcpp_Expression", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_lt(e1, e2)
            }, where = .GlobalEnv)

  setMethod(">", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_gt(e1, e2)
            }, where = .GlobalEnv)
  setMethod(">=", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_ge(e1, e2)
            }, where = .GlobalEnv)
  setMethod("==", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_eq(e1, e2)
            }, where = .GlobalEnv)
  setMethod("!=", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_ne(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<=", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_le(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Expression"),
            function(e1, e2) {
              logics_lt(e1, e2)
            }, where = .GlobalEnv)

  setMethod(">", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_gt(e1, e2)
            }, where = .GlobalEnv)
  setMethod(">=", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_ge(e1, e2)
            }, where = .GlobalEnv)
  setMethod("==", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_eq(e1, e2)
            }, where = .GlobalEnv)
  setMethod("!=", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_ne(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<=", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_le(e1, e2)
            }, where = .GlobalEnv)
  setMethod("<", signature(e1 = "Rcpp_Variable", e2 = "Rcpp_Variable"),
            function(e1, e2) {
              logics_lt(e1, e2)
            }, where = .GlobalEnv)

  setMethod("&", signature(e1 = "Rcpp_Formula", e2 = "Rcpp_Formula"),
            function(e1, e2) {
              logics_and(e1, e2)
            }, where = .GlobalEnv)
  setMethod("|", signature(e1 = "Rcpp_Formula", e2 = "Rcpp_Formula"),
            function(e1, e2) {
              logics_or(e1, e2)
            }, where = .GlobalEnv)

  #' @importFrom rlang .data
  setMethod("show", "Rcpp_TissueSimulation", function(object) {
    # If it can be simulated
    sim_status <- nrow(object$get_cells())

    # If it has samples assigned
    sam_status <- sim_status & nrow(object$get_samples_info())

    mut_status <- FALSE

    sim_status <- ifelse(
      sim_status,
      crayon::bgGreen(crayon::white(" D ")),
      crayon::bgRed(crayon::white(" D "))
    )

    sam_status <- ifelse(
      sam_status,
      crayon::bgGreen(crayon::white(" S ")),
      crayon::bgRed(crayon::white(" S "))
    )

    mut_status <- ifelse(
      mut_status,
      crayon::bgGreen(crayon::white(" M ")),
      crayon::bgRed(crayon::white(" M "))
    )

    cli::cli_rule(
      left = paste(
        crayon::bgYellow(" ProCESS "),
        sim_status, sam_status, mut_status,
        object$get_name()
      ),
      right = paste0(
        crayon::red("\u25A3 "),
        " [",
        paste(object$get_tissue_size(), collapse = "x"),
        "]",
        crayon::red("  \u23f1 "),
        signif(object$get_clock(), digits = 3)
      )
    )

    species_name <- function(mutant, epistate) {
      dplyr::if_else(is.na(epistate),
                     epistate,
                     paste0(mutant, "[", epistate, "]"))
    }

    counts_tab <- object$get_counts()
    if (nrow(counts_tab) > 0) {
      counts_tab <- counts_tab %>%
        dplyr::mutate(
          `%` = 100 * counts / sum(counts)
        )

      rates <- object$get_rates()

      with_epigenetics <- "epistate" %in% colnames(rates)
      if (with_epigenetics) {
        with_epigenetics <- max(nchar(rates$epistate)) != 0
      }

      if (with_epigenetics) {
        rates <- rates %>%
          dplyr::mutate(species = species_name(mutant, epistate),
                        dest = species_name(mutant,
                                            first.child.epistate)) %>%
          dplyr::select(species, event,
                        dest, rate)
        counts_tab <- counts_tab %>%
          dplyr::mutate(species = species_name(mutant,
                                               epistate)) %>%
          dplyr::select(species, counts, `%`)
      } else {
        rates <- rates %>%
          dplyr::mutate(species = mutant) %>%
          dplyr::select(species, event, rate)
        counts_tab <- counts_tab %>%
          dplyr::mutate(species = mutant) %>%
          dplyr::select(species, counts, `%`)
      }

      death_rates <- rates %>% dplyr::filter(event == "death") %>%
        dplyr::mutate(death = rate) %>%
        dplyr::select(species, death)

      duplication_rates <- rates %>%
        dplyr::filter(event == "duplication") %>%
        dplyr::mutate(duplication = rate) %>%
        dplyr::select(species, duplication)

      my_tab <- duplication_rates %>%
        dplyr::full_join(death_rates, by = c("species")) %>%
        dplyr::full_join(counts_tab, by = c("species")) %>%
        dplyr::mutate(death = dplyr::coalesce(death, 0),
                      duplication = dplyr::coalesce(duplication, 0)) %>%
        dplyr::select(species, duplication,
                      death, counts, `%`) %>%
        dplyr::arrange(species)
      rm(duplication_rates)
      rm(death_rates)

      colnames(my_tab)[2:3] <- c(" \u03BB ", " \u03B4 ") #, " \u03B5 ")

      cli::cli_h3(text = paste0("Species: {.field {nrow(my_tab)}}, ",
                                "{.field {ifelse(with_epigenetics, ",
                                "crayon::green('with'), ",
                                "crayon::red('without'))}} epigenetics"))

      cat("   ", knitr::kable(my_tab, format = "rst", align = "rcccc"),
          sep = "\n   ")

      if (with_epigenetics) {

        cli::cli_h3(text = "Epigenetic switches")
        switch_rates <- rates %>%
          dplyr::filter(event != "death" & !is.na(dest) &
                        species != dest) %>%
          dplyr::select(species, rate, dest) %>%
          dplyr::arrange(species, dest)

        colnames(switch_rates)[2] <- " \u03B5 "

        cat("   ", knitr::kable(switch_rates, format = "rst", align = "rcr"),
            sep = "\n   ")

        rm(switch_rates)
      }

      rm(rates)

      f_table <- object$get_firings()

      if (with_epigenetics) {
        f_table <- f_table %>%
          dplyr::mutate(species = species_name(mutant, epistate))
      } else {
        f_table <- f_table %>% dplyr::mutate(species = mutant)
      }

      cli::cli_h3(text = paste("Firings:", sum(f_table$fired), "total"))

      if (nrow(f_table) > 0) {
        nch <- f_table$fired %>% nchar %>% max

        for (s in my_tab$species) {
          s_ftab <- f_table %>% dplyr::filter(species == s) %>%
            dplyr::arrange(event)

          if (with_epigenetics) {
            sprintf(
              paste0("\n\tSpecies %s: %", nch, "s (deaths), %",
                     nch, "s (duplications) and %", nch, "s (switches)"),
              s,
              s_ftab$fired[1],
              s_ftab$fired[2],
              s_ftab$fired[3]
            ) %>% cat()
          } else {
            sprintf(
              paste0("\n\tSpecies %s: %", nch, "s (deaths) and %",
                     nch, "s (duplications)"),
              s,
              s_ftab$fired[1],
              s_ftab$fired[2]
            ) %>% cat()
          }
        }
      }
    }


    samples <- object$get_samples_info()
    if (nrow(samples) == 0) {
      cat("\n")
      cli::cli_alert_danger("The simulation has no samples yet!")
    } else {
      t_samples <- samples$time %>% unique()

      is_longitudinal <- length(t_samples) > 1
      is_multiregion <- any(table(samples$time) > 1)

      is_longitudinal <- ifelse(is_longitudinal,
                                crayon::bgGreen(crayon::white(" Yes ")),
                                crayon::bgRed(crayon::black(" No ")))
      is_multiregion <- ifelse(is_multiregion,
                               crayon::bgGreen(crayon::white(" Yes ")),
                               crayon::bgRed(crayon::black(" No ")))

      cat("\n")

      ncells <- samples$tumour_cells %>% sum

      cli::cli_h3(text = paste0("Samples ({.emph multi-region} ",
                                "{is_multiregion}, {.emph longitudinal} ",
                                "{is_longitudinal}): {.field {ncells}} ",
                                "cells from {.field {nrow(samples)}} ",
                                "samples at {.field {length(t_samples)}} ",
                                "timepoints"))

      cat("   ",
          knitr::kable(samples, format = "rst", align = "rcrccc"),
          sep = "\n   ")

    }
  }, where = .GlobalEnv)
}

/*
 * This file is part of the ProCESS (https://github.com/caravagnalab/ProCESS/).
 * Copyright (c) 2023-2026 Alberto Casagrande <alberto.casagrande@uniud.it>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef __PROCESS_SEQ_SIMULATION__
#define __PROCESS_SEQ_SIMULATION__

#include <Rcpp.h>

#include <read_simulator.hpp>

#include "phylogenetic_forest.hpp"
#include "sequencers.hpp"

Rcpp::List simulate_seq(const PhylogeneticForest &forest, SEXP &sequencer,
                        SEXP &reference_genome, SEXP &chromosome_ids,
                        SEXP &target_regions,
                        const double &coverage, const size_t &read_size,
                        const double &insert_size_mean, const double &insert_size_stddev,
                        const SEXP max_insert_size,
                        const SEXP PCR_cycles, const SEXP PCR_efficiency,
                        const SEXP PCR_error_rate,
                        const std::string &output_dir, const bool &write_SAM,
                        const bool &update_SAM_dir,
                        const double &purity, const bool &with_normal_sample,
                        const bool &pre_neoplastic_in_normal,
                        const std::string &filename_prefix,
                        const std::string &template_name_prefix,
                        const bool &missed_SID_statistics,
                        const bool &germline_statistics,
                        const bool &wide_format, const SEXP seed,
                        const SEXP quiet);

Rcpp::List simulate_normal_seq(const PhylogeneticForest &forest, SEXP &sequencer,
                               SEXP &reference_genome, SEXP &chromosome_ids,
                               SEXP &target_regions,
                               const double &coverage, const size_t &read_size,
                               const double &insert_size_mean, const double &insert_size_stddev,
                               const SEXP max_insert_size,
                               const SEXP PCR_cycles, const SEXP PCR_efficiency,
                               const SEXP PCR_error_rate,
                               const std::string &output_dir, const bool &write_SAM,
                               const bool &update_SAM_dir,
                               const std::string &filename_prefix,
                               const std::string &template_name_prefix,
                               const bool &missed_SID_statistics,
                               const bool &germline_statistics,
                               const bool &wide_format,
                               const SEXP seed, const SEXP quiet);

#endif // __PROCESS_SEQ_SIMULATION__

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

#include "sample_forest.hpp"

#include "simulation.hpp"
#include "utility.hpp"

SampleForest::SampleForest() : CLONES::Mutants::DescendantForest() {}

SampleForest::SampleForest(const CLONES::Mutants::Evolutions::TissueSimulation &simulation)
    : CLONES::Mutants::DescendantForest(simulation)
{}

std::vector<SampleForest::const_node> SampleForest::get_roots() const
{
    std::vector<SampleForest::const_node> roots;

    for (const auto node : CLONES::Mutants::DescendantForest::get_roots()) {
        roots.emplace_back(this, node);
    }

    return roots;
}

Rcpp::List SampleForest::get_samples_info() const
{
    return TissueSimulation::get_samples_info(get_samples());
}

SampleForest
SampleForest::get_subforest_for(const std::vector<std::string> &sample_names) const
{
    SampleForest forest;

    static_cast<CLONES::Mutants::DescendantForest &>(forest) =
        CLONES::Mutants::DescendantForest::get_subforest_for(sample_names);

    return forest;
}

void SampleForest::save(const std::string &filename, const SEXP quiet) const
{
    CLONES::Archive::Binary::Out out_archive(filename);

    CLONES::Archive::Binary::Out::write_header(out_archive, file_format_header,
                                               file_format_number);

    CLONES::UI::ProgressBar progress_bar(Rcpp::Rcout,
                                         is_output_disabled(quiet));

    out_archive.save(static_cast<const CLONES::Mutants::DescendantForest &>(*this),
                     progress_bar, "forest");
}

void SampleForest::export_NHX(const std::string &filename) const
{
    std::ofstream out{filename, std::ios::out | std::ios::trunc};

    CLONES::Mutants::save_NHX(out, *this);
}

SampleForest SampleForest::load(const std::string &filename,
                                const SEXP quiet_param)
{
    const bool quiet = is_output_disabled(quiet_param);
    
    SampleForest forest;

    if (!std::filesystem::exists(filename)) {
        Rcpp::stop("The file \"" + filename + "\" does not exist.");
    }

    if (!std::filesystem::is_regular_file(filename)) {
        Rcpp::stop("The file \"" + filename + "\" is not a regular file.");
    }

    CLONES::Archive::Binary::In in_archive(filename);

    try {
        CLONES::UI::ProgressBar progress_bar(Rcpp::Rcout, quiet);

        CLONES::Archive::Binary::In::read_header(in_archive, file_format_header,
                                                 file_format_number);

        in_archive.load(static_cast<CLONES::Mutants::DescendantForest &>(forest),
                        progress_bar, "forest");
    } catch (CLONES::Archive::WrongFileFormatDescr &ex) {
        raise_error(ex, "sample forest");
    } catch (CLONES::Archive::WrongFileFormatVersion &ex) {
        raise_error(ex, "sample forest");
    }

    return forest;
}

void SampleForest::show() const
{
    using namespace Rcpp;

    size_t num_of_leaves{0};
    for (const auto &sample : get_samples()) {
        num_of_leaves += sample.get_cell_ids().size();
    }

    Rcout << "SampleForest" << std::endl
          << "  # of trees: " << get_roots().size() << std::endl
          << "  # of nodes: " << num_of_nodes() << std::endl
          << "  # of leaves: " << num_of_leaves << std::endl
          << "  samples: {";

    std::string sep = "";
    for (const auto &sample : get_samples()) {
        Rcout << sep << "\"" << sample.get_name() << "\"";
        sep = ", ";
    }

    Rcout << "}" << std::endl << std::endl;
}

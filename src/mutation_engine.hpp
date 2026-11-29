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

#ifndef __PROCESS_MUTATION_ENGINE__
#define __PROCESS_MUTATION_ENGINE__

#include <string>

#include <Rcpp.h>

#include <mutation_engine.hpp>

#include "cna.hpp"
#include "phylogenetic_forest.hpp"
#include "sample_forest.hpp"
#include "sid.hpp"

#include "genomic_data_storage.hpp"
#include "utility.hpp"

class MutationEngine
{
    using AbsGenotypePosition = uint32_t;

    GenomicDataStorage storage;

    std::string germline_subject;
    size_t context_sampling;
    size_t max_motif_size;
    size_t max_repetition_storage;
    size_t driver_CNA_min_distance;
    std::string tumour_type;

    CLONES::map<SIDMut::SID, std::string> driver_codes;

    CLONES::Mutations::ContextIndex<AbsGenotypePosition> context_index;
    CLONES::Mutations::RSIndex rs_index;
    CLONES::Mutations::MutationEngine<AbsGenotypePosition, std::mt19937_64> m_engine;

    bool avoid_homozygous_losses;

    GermlineSubject get_germline_subject(const std::string &subject_name) const;

    void init_mutation_engine(const bool &quiet);

    template <typename MUTATION_TYPE> void show_timed_exposures() const
    {
        Rcpp::Rcout << "   " << MUTATION_TYPE::name() << " Timed Exposures" << std::endl;

        const auto &timed_exposures = m_engine.get_timed_exposures(MUTATION_TYPE::type());
        auto coeffs_it = timed_exposures.begin();
        while (coeffs_it != timed_exposures.end()) {
            auto next_it = coeffs_it;
            ++next_it;
            if (next_it == timed_exposures.end()) {
                Rcpp::Rcout << "     [" << coeffs_it->first << ", \u221E[: ";
            } else {
                Rcpp::Rcout << "     [" << coeffs_it->first << ", " << next_it->first
                            << "[: ";
            }
            Rcpp::Rcout << coeffs_it->second << std::endl;

            coeffs_it = next_it;
        }
    }

  public:
    MutationEngine(const std::shared_ptr<Account> &COSMIC_account,
                   const std::string &setup_code, const std::string &directory,
                   const std::string &reference_source,
                   const std::string &SBS_signatures_source,
                   const std::string &indel_signatures_source,
                   const std::string &drivers_source,
                   const std::string &passenger_CNAs_source,
                   const std::string &germline_source,
                   const std::string &germline_subject, const size_t &context_sampling,
                   const size_t &max_motif_size, const size_t &max_repetition_storage,
                   const size_t &driver_CNA_min_distance, const std::string &tumour_type,
                   const bool &avoid_homozygous_losses, const bool &quiet);

    MutationEngine(const std::shared_ptr<Account> &COSMIC_account,
                   const std::string &directory, const std::string &reference_source,
                   const std::string &SBS_signatures_source,
                   const std::string &indel_signatures_source,
                   const std::string &drivers_source,
                   const std::string &passenger_CNAs_source,
                   const std::string &germline_source,
                   const std::string &germline_subject, const size_t &context_sampling,
                   const size_t &max_motif_size, const size_t &max_repetition_storage,
                   const size_t &driver_CNA_min_distance, const std::string &tumour_type,
                   const bool &avoid_homozygous_losses, const bool &quiet);

    static Rcpp::List get_supported_setups();

    inline void add_exposure(const Rcpp::List &exposure) { add_exposure(0, exposure); }

    void add_exposure(const double &time, const Rcpp::List &exposure);

    inline void add_mutant(const std::string &mutant_name,
                           const Rcpp::List &passenger_rates)
    {
        add_mutant(mutant_name, passenger_rates, !are_progress_bars_enabled());
    }

    void add_mutant(const std::string &mutant_name, const Rcpp::List &passenger_rates,
                    const bool quiet);

    inline void add_mutant(const std::string &mutant_name, const Rcpp::List &passenger_rates,
                           const Rcpp::List &drivers)
    {
        add_mutant(mutant_name, passenger_rates, drivers, !are_progress_bars_enabled());
    }

    void add_mutant(const std::string &mutant_name, const Rcpp::List &passenger_rates,
                    const SEXP third_parameter);

    void add_mutant(const std::string &mutant_name, const Rcpp::List &passenger_rates,
                    const Rcpp::List &drivers, const bool quiet);

    void change_rates_from(const CLONES::Time time, const std::string &mutant_name,
                           const Rcpp::List &passenger_rates);

    inline Rcpp::List get_active_germline() const
    {
        return storage.get_germline_storage().get_subject_df(germline_subject);
    }

    inline Rcpp::List get_germline_subjects() const
    {
        return storage.get_germline_storage().get_population_df();
    }

    inline Rcpp::List get_population_descriptions() const
    {
        return storage.get_germline_storage().get_population_descriptions_df();
    }

    static Rcpp::List get_species_info(const CLONES::Mutations::MutationalProperties& m_properties);

    inline Rcpp::List get_species_info() const
    {
        return get_species_info(m_engine.get_mutational_properties());
    }

    Rcpp::List get_known_driver_mutations() const;

    inline bool get_infinite_sites_model() const { return m_engine.infinite_sites_model; }

    inline void set_infinite_sites_model(const bool infinite_sites_model)
    {
        m_engine.infinite_sites_model = infinite_sites_model;
    }

    void set_germline_subject(const std::string &germline_subject, const SEXP quiet);

    inline void set_germline_subject(const std::string &germline_subject)
    {
        set_germline_subject(germline_subject,
                             Rcpp::wrap(!are_progress_bars_enabled()));
    }

    inline PhylogeneticForest
    place_mutations(const SampleForest &forest, const size_t &num_of_pre_neoplastic_SNVs,
                    const std::string &pre_neoplastic_SNV_signature_name,
                    const size_t &num_of_pre_neoplastic_indels,
                    const std::string &pre_neoplastic_indel_signature_name, const int seed)
    {
        return place_mutations(forest, num_of_pre_neoplastic_SNVs,
                               pre_neoplastic_SNV_signature_name,
                               num_of_pre_neoplastic_indels,
                               pre_neoplastic_indel_signature_name, seed,
                               !are_progress_bars_enabled());
    }

    PhylogeneticForest
    place_mutations(const SampleForest &forest, const size_t &num_of_pre_neoplastic_SNVs,
                    const std::string &pre_neoplastic_SNV_signature_name,
                    const size_t &num_of_pre_neoplastic_indels,
                    const std::string &pre_neoplastic_indel_signature_name, const int seed,
                    const bool quiet);

    inline PhylogeneticForest
    place_mutations(const SampleForest &forest, const size_t &num_of_pre_neoplastic_SNVs,
                    const std::string &pre_neoplastic_SNV_signature_name,
                    const size_t &num_of_pre_neoplastic_indels,
                    const std::string &pre_neoplastic_indel_signature_name,
                    const SEXP &seed, const bool quiet)
    {
        return place_mutations(forest, num_of_pre_neoplastic_SNVs,
                               pre_neoplastic_SNV_signature_name,
                               num_of_pre_neoplastic_indels,
                               pre_neoplastic_indel_signature_name,
                               get_random_seed<int>(seed), quiet);
    }

    PhylogeneticForest
    place_mutations(const SampleForest &forest, const size_t &num_of_pre_neoplastic_SNVs,
                    const std::string &pre_neoplastic_SNV_signature_name,
                    const size_t &num_of_pre_neoplastic_indels,
                    const std::string &pre_neoplastic_indel_signature_name,
                    const SEXP &seed_or_quiet);

    inline PhylogeneticForest
    place_mutations(const SampleForest &forest, const size_t &num_of_pre_neoplastic_SNVs,
                    const std::string &pre_neoplastic_SNV_signature_name,
                    const size_t &num_of_pre_neoplastic_indels,
                    const std::string &pre_neoplastic_indel_signature_name)
    {
        return place_mutations(forest, num_of_pre_neoplastic_SNVs,
                               pre_neoplastic_SNV_signature_name,
                               num_of_pre_neoplastic_indels,
                               pre_neoplastic_indel_signature_name,
                               R_NilValue, !are_progress_bars_enabled());
    }

    inline PhylogeneticForest
    place_mutations(const SampleForest &forest, const size_t &num_of_pre_neoplastic_SNVs,
                    const std::string &pre_neoplastic_SNV_signature_name,
                    const size_t &num_of_pre_neoplastic_indels,
                    const std::string &pre_neoplastic_indel_signature_name,
                    const bool quiet)
    {
        return place_mutations(forest, num_of_pre_neoplastic_SNVs,
                               pre_neoplastic_SNV_signature_name,
                               num_of_pre_neoplastic_indels,
                               pre_neoplastic_indel_signature_name,
                               R_NilValue, quiet);
    }

    inline PhylogeneticForest place_mutations(const SampleForest &forest,
                                              const size_t &num_of_pre_neoplastic_SNVs,
                                              const size_t &num_of_pre_neoplastic_indels,
                                              const SEXP &seed, const bool quiet)
    {
        return place_mutations(forest, num_of_pre_neoplastic_SNVs, "SBS1",
                               num_of_pre_neoplastic_indels, "ID1", seed, quiet);
    }

    PhylogeneticForest place_mutations(const SampleForest &forest,
                                       const size_t &num_of_pre_neoplastic_SNVs,
                                       const size_t &num_of_pre_neoplastic_indels,
                                       const SEXP &seed_or_quiet);

    inline PhylogeneticForest place_mutations(const SampleForest &forest,
                                              const size_t &num_of_pre_neoplastic_SNVs,
                                              const size_t &num_of_pre_neoplastic_indels)
    {
        return place_mutations(forest, num_of_pre_neoplastic_SNVs,
                               num_of_pre_neoplastic_indels,
                               R_NilValue, !are_progress_bars_enabled());
    }

    Rcpp::List get_SNV_signatures_dataframe() const;

    Rcpp::List get_indel_signatures_dataframe() const;

    Rcpp::List get_genome_info() const;

    void show() const;

    static MutationEngine build_MutationEngine(
        const std::string &directory, const std::string &reference_source,
        const std::string &SBS_signatures_source,
        const std::string &indel_signatures_source, const std::string &drivers_source,
        const std::string &passenger_CNAs_source, const std::string &germline_source,
        const std::string &setup_code, const SEXP &COSMIC_account_data,
        const std::string &germline_subject, const size_t &context_sampling,
        const size_t &max_motif_size, const size_t &max_repetition_storage,
        const size_t &driver_CNA_min_distance, const std::string &tumour_type,
        const bool avoid_homozygous_losses, const SEXP quiet_param);

    static Rcpp::List get_available_tumour_type(const std::string &setup_code,
                                                const SEXP quiet_param);

    inline void set_context_sampling(const size_t &context_sampling)
    {
        set_context_sampling(context_sampling, false);
    }

    void set_context_sampling(const size_t &context_sampling, const bool quiet);

    inline void rebuild_indices() { rebuild_indices(false); }

    void rebuild_indices(const bool quiet);

    void reset(const bool full = true, const bool quiet = false);
};

RCPP_EXPOSED_CLASS(MutationEngine)

#endif // __PROCESS_SETUP_MUTATION_ENGINE__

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

#include <iostream>

#include <cstdint>
#include <random>
#include <sstream>

#include <cxxabi.h>

#include <utils.hpp>

#if defined(__unix__) || (defined(__APPLE__) && defined(__MACH__))
#include <pwd.h>
#include <unistd.h>
#elif defined(__WIN32__) || defined(__WIN64__)
#include <Windows.h>
#endif

#include "utility.hpp"

bool are_progress_bars_enabled()
{
  Rcpp::Environment ns = Rcpp::Environment::namespace_env("ProCESS");
  Rcpp::Environment pkg_state = ns[".pkg_env"];
  return Rcpp::as<bool>(pkg_state["progress_bars"]);
}

bool is_scalar_bool(SEXP value)
{
  if (TYPEOF(value) != LGLSXP || Rf_length(value) != 1) {
    return false;
  }
  return LOGICAL(value)[0] != NA_LOGICAL;
}

bool is_output_disabled(const SEXP quiet)
{
    if (Rf_isNull(quiet)) {
        return !are_progress_bars_enabled();
    }

    if (is_scalar_bool(quiet)) {
        return Rcpp::as<bool>(quiet);
    }

    Rcpp::stop("The parameter `quiet` must be "
               "either NULL or a Boolean value.");
}

bool FromSEXP::is_vowel(const char& c)
{
    char lower_c = std::tolower(static_cast<unsigned char>(c));

    return (lower_c=='a' || lower_c=='e'
            || lower_c=='i' || lower_c=='o' || lower_c=='u');
}

std::string get_user_name()
{
#if defined(__unix__) || (defined(__APPLE__) && defined(__MACH__))

    auto userid = getuid();
    auto pwd = getpwuid(userid);
    return pwd->pw_name;

#elif defined(__WIN32__) || defined(__WIN64__)

    const int MAX_LEN = 100;
    char szBuffer[MAX_LEN];
    DWORD len = MAX_LEN;
    if (GetUserName(szBuffer, &len)) {
        return szBuffer;
    }

    return "unknown";

#else

    return "unknown";

#endif
}

template <typename T, typename std::enable_if_t<std::is_integral_v<T>, bool> = true>
std::string int2hex(const T value)
{
    std::ostringstream oss;

    oss << std::setfill('0') << std::setw(8) << std::hex << value;

    return oss.str();
}

std::filesystem::path get_tmp_dir_path(const std::string &base_name)
{
    int i{0};

    std::mt19937 r_gen((unsigned)time(NULL));

    std::uniform_int_distribution<uint32_t> dist;

    auto base_path = to_string(std::filesystem::temp_directory_path() /
                               (base_name + "_" + get_user_name()));

    std::filesystem::path output_path = base_path + "_" + int2hex(dist(r_gen));

    while (std::filesystem::exists(output_path)) {
        output_path = base_path + "_" + int2hex(dist(r_gen) + (++i));
    }

    return output_path;
}

CLONES::Mutations::AlleleId get_allele_id(const SEXP allele_id,
                                         const std::string &parameter_name)
{
    switch (TYPEOF(allele_id)) {
    case INTSXP:
    case REALSXP:
    {
        long int allele_l;
        try {
            allele_l = Rcpp::as<long int>(allele_id);
        } catch (std::invalid_argument &ex) {
            allele_l = -1;
        }

        if (allele_l >= 0) {
            return allele_l;
        }
        break;
    }
    case NILSXP:
    {
        return RANDOM_ALLELE;
    }
    default:
        break;
    }

    Rcpp::stop("The parameter \"" + parameter_name + "\" must be either a " +
               "non-negative number or NILL.");
}

void raise_error(const CLONES::Archive::WrongFileFormatDescr &exception,
                 const std::string &file_description)
{
    const auto err_msg = "Wrong file format for the " + file_description
                         + " file \"" + to_string(exception.filepath) + "\". "
                         + "Expecting \""+ exception.expected_descr + "\"; got \""
                         + exception.read_descr + "\". Remove it and retry.";
    ::Rf_error("%s", err_msg.c_str());
}

void raise_error(const CLONES::Archive::WrongFileFormatVersion &exception,
                 const std::string &file_description)
{
    const auto err_msg =
        "The " + file_description + " file \"" + to_string(exception.filepath) +
        "\" is in the file format version " + std::to_string(exception.read_version) +
        ", expected version " + std::to_string(exception.expected_version) +
        ". Remove it and retry.";
    ::Rf_error("%s", err_msg.c_str());
}

std::string get_demangled_type_name(const std::type_info& type_info)
{
    int status;

    const auto mangled_name = type_info.name();
    char* demangled = abi::__cxa_demangle(mangled_name,
                                            nullptr, nullptr, &status);

    // if abi::__cxa_demangle did its magic
    if (status == 0) {
        std::string result(demangled);
        free(demangled);

        return result;
    }

    // fallback
    return mangled_name;
}
#ifndef JGAP_SOAPPARAMS_HPP
#define JGAP_SOAPPARAMS_HPP

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "jgap/core/atomic/species/Species.hpp"

namespace jgap {

    enum class SoapRadialBasis { EquispacedGauss, GTO, Poly };

    struct SoapParams {
        double cutoff = 5.0;
        double cutoff_transition_width = 0.5;

        int cutoff_dexp = 0;
        double cutoff_scale = 1.0;
        double cutoff_rate = 1.0;

        size_t l_max = 6;
        size_t n_max = 8;
        double atom_sigma = 0.5;
        SoapRadialBasis radial_basis = SoapRadialBasis::GTO;

        double central_weight = 1.0;
        bool central_reference_all_species = false;
        bool diagonal_radial = false;
        bool normalise = true;
        double covariance_sigma0 = 0.0;
        double basis_error_exponent = 10.0;
        bool do_two_l_plus_one = true;

        /// @brief Central atom species to evaluate. Empty vector acts as a wildcard for all species.
        std::vector<Species> central_species{};

        /// @brief Ordered list of neighbour species channels.
        std::vector<Species> neighbour_species{};

        bool operator==(const SoapParams& other) const = default;
    };

    /// @brief Parses a QUIP descriptor parameter string using QUIP's `soap` defaults
    /// (`EquispacedGauss` radial basis when unspecified, `atom_gaussian_width` alias,
    /// and single-species `central_reference_all_species = true`).
    SoapParams parseQuipSoapParams(
        const std::string& quip_soap_str,
        std::optional<long> gap_version = std::nullopt
    );

}

#endif

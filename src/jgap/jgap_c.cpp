#include "jgap/jgap_c.h"

#include <exception>
#include <limits>
#include <memory>
#include <string>

#include "jgap/core/atomic/species/Species.hpp"
#include "jgap/impl/transform/manybody/SoapDescriptor.hpp"
#include "jgap/impl/transform/manybody/SoapParams.hpp"

namespace {
    struct SoapHandle {
        jgap::SoapDescriptor descriptor;
        jgap::SoapDescriptor::SingleCenterWorkspacePtr workspace;

        explicit SoapHandle(jgap::SoapParams params)
            : descriptor(std::move(params)),
              workspace(descriptor.createSingleCenterWorkspace()) {}
    };

    thread_local std::string g_last_error;

    void setLastError(const char* msg) noexcept {
        try {
            g_last_error = msg ? msg : "Unknown error";
        } catch (...) {
        }
    }

    void clearLastError() noexcept {
        g_last_error.clear();
    }
} // namespace

extern "C" {

void* jgap_soap_create(
    double cutoff,
    double cutoff_transition_width,
    int l_max,
    int n_max,
    double atom_sigma,
    int radial_basis,
    double central_weight,
    int central_reference_all_species,
    int normalise,
    int do_two_l_plus_one,
    int n_species,
    const int* species_Z
) {
    clearLastError();
    try {
        if (l_max < 0) {
            setLastError("jgap_soap_create: l_max must be >= 0");
            return nullptr;
        }
        if (n_max <= 0) {
            setLastError("jgap_soap_create: n_max must be >= 1");
            return nullptr;
        }
        if (n_species <= 0 || !species_Z) {
            setLastError("jgap_soap_create: n_species must be >= 1 and species_Z non-null");
            return nullptr;
        }

        jgap::SoapParams params;
        params.cutoff = cutoff;
        params.cutoff_transition_width = cutoff_transition_width;
        params.l_max = static_cast<size_t>(l_max);
        params.n_max = static_cast<size_t>(n_max);
        params.atom_sigma = atom_sigma;

        switch (radial_basis) {
            case JGAP_SOAP_RADIAL_EQUISPACED_GAUSS:
                params.radial_basis = jgap::SoapRadialBasis::EquispacedGauss;
                break;
            case JGAP_SOAP_RADIAL_GTO:
                params.radial_basis = jgap::SoapRadialBasis::GTO;
                break;
            case JGAP_SOAP_RADIAL_POLY:
                params.radial_basis = jgap::SoapRadialBasis::Poly;
                break;
            default:
                setLastError("jgap_soap_create: invalid radial_basis enum value");
                return nullptr;
        }

        params.central_weight = central_weight;
        params.central_reference_all_species = (central_reference_all_species != 0);
        params.normalise = (normalise != 0);
        params.do_two_l_plus_one = (do_two_l_plus_one != 0);

        params.neighbour_species.reserve(static_cast<size_t>(n_species));
        for (int i = 0; i < n_species; ++i) {
            const int z = species_Z[i];
            if (z <= 0 || static_cast<size_t>(z) > jgap::Species::NumberOfElements) {
                setLastError("jgap_soap_create: atomic number in species_Z out of supported range [1, 118]");
                return nullptr;
            }
            params.neighbour_species.push_back(jgap::Species::fromAtomicNumber(static_cast<size_t>(z)));
        }
        params.central_species = params.neighbour_species;

        return new SoapHandle(std::move(params));
    } catch (const std::exception& ex) {
        setLastError(ex.what());
        return nullptr;
    } catch (...) {
        setLastError("jgap_soap_create: unknown C++ exception");
        return nullptr;
    }
}

void* jgap_soap_create_from_quip_str(const char* quip_soap_str) {
    clearLastError();
    try {
        if (!quip_soap_str) {
            setLastError("jgap_soap_create_from_quip_str: quip_soap_str must not be null");
            return nullptr;
        }
        jgap::SoapParams params = jgap::parseQuipSoapParams(std::string(quip_soap_str));
        return new SoapHandle(std::move(params));
    } catch (const std::exception& ex) {
        setLastError(ex.what());
        return nullptr;
    } catch (...) {
        setLastError("jgap_soap_create_from_quip_str: unknown C++ exception");
        return nullptr;
    }
}

int jgap_soap_dim(const void* handle) {
    if (!handle) {
        return 0;
    }
    const auto* h = static_cast<const SoapHandle*>(handle);
    const size_t d = h->descriptor.getDim();
    if (d > static_cast<size_t>(std::numeric_limits<int>::max())) {
        return 0;
    }
    return static_cast<int>(d);
}

int jgap_soap_eval_center(
    void* handle,
    int center_Z,
    const double* rel_xyz,
    const int* neigh_Z,
    int n_neigh,
    double* desc_out
) {
    if (!handle) {
        setLastError("jgap_soap_eval_center: handle is null");
        return 1;
    }
    if (n_neigh < 0) {
        setLastError("jgap_soap_eval_center: n_neigh must be >= 0");
        return 2;
    }
    try {
        auto* h = static_cast<SoapHandle*>(handle);
        h->descriptor.evaluateSingleCenter(
            center_Z, rel_xyz, neigh_Z, static_cast<size_t>(n_neigh), desc_out, *h->workspace
        );
        return 0;
    } catch (const std::exception& ex) {
        setLastError(ex.what());
        return 3;
    } catch (...) {
        setLastError("jgap_soap_eval_center: unknown C++ exception");
        return 4;
    }
}

int jgap_soap_eval_lae(
    void* handle,
    const double* cell_3x3,
    const int* pbc_3,
    const double* pos_3xn,
    const int* Z_n,
    int n_atoms,
    int center_idx_0based,
    double* desc_out
) {
    if (!handle) {
        setLastError("jgap_soap_eval_lae: handle is null");
        return 1;
    }
    if (n_atoms <= 0 || center_idx_0based < 0) {
        setLastError("jgap_soap_eval_lae: invalid n_atoms or center_idx_0based");
        return 2;
    }
    try {
        auto* h = static_cast<SoapHandle*>(handle);
        h->descriptor.evaluateSingleCenterLae(
            cell_3x3,
            pbc_3,
            pos_3xn,
            Z_n,
            static_cast<size_t>(n_atoms),
            static_cast<size_t>(center_idx_0based),
            desc_out,
            *h->workspace
        );
        return 0;
    } catch (const std::exception& ex) {
        setLastError(ex.what());
        return 3;
    } catch (...) {
        setLastError("jgap_soap_eval_lae: unknown C++ exception");
        return 4;
    }
}

void jgap_soap_destroy(void* handle) {
    delete static_cast<SoapHandle*>(handle);
}

const char* jgap_last_error(void) {
    return g_last_error.c_str();
}

} // extern "C"

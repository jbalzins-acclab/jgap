#ifndef JGAP_SOAPDESCRIPTOR_HPP
#define JGAP_SOAPDESCRIPTOR_HPP

#include <array>
#include <cstddef>
#include <map>
#include <memory>
#include <set>
#include <vector>

#include "jgap/core/Matrix.hpp"
#include "jgap/core/transform/manybody/DynamicDescriptorGenerator.hpp"
#include "jgap/impl/cutoff/CosCutoff.hpp"
#include "jgap/impl/transform/manybody/SoapMath.hpp"
#include "jgap/impl/transform/manybody/SoapParams.hpp"

namespace jgap {

    /// @brief Smooth Overlap of Atomic Positions (SOAP) atomic environment descriptor
    /// matching QUIP's power spectrum formulation (`EquispacedGauss`, `GTO`, and `Poly` radial bases).
    class SoapDescriptor final : public DynamicDescriptorGenerator {
    public:
        explicit SoapDescriptor(SoapParams params);

        size_t getDim() const override { return dim; }
        Cutoffs getCutoffs() const override { return Cutoffs{{2, params.cutoff}}; }
        std::set<Species> getCentralSpecies() const override;
        std::set<Species> getAllSpecies() const override;

        const SoapParams& getParams() const { return params; }

        DynamicDescriptors computeValues(const NeighbourLists& nl) const override;
        DynamicManyBodyDescriptors computeValuesAndGradients(const NeighbourLists& nl) const override;

        void evaluateAtoms(
            const NeighbourLists& nl,
            const std::function<void(const DynamicAtomEvaluation&)>& callback,
            bool parallel = false
        ) const override;

        struct SingleCenterWorkspace;
        struct WorkspaceDeleter {
            void operator()(SingleCenterWorkspace* ptr) const;
        };
        using SingleCenterWorkspacePtr = std::unique_ptr<SingleCenterWorkspace, WorkspaceDeleter>;

        /// @brief Allocates a reusable single-center evaluation workspace sized for this descriptor.
        SingleCenterWorkspacePtr createSingleCenterWorkspace() const;

        /// @brief Zero-allocation value-only SOAP evaluation for a single center atom from
        /// precomputed minimum-image relative displacement vectors `rel_xyz = r_neigh - r_center`.
        void evaluateSingleCenter(
            int center_Z,
            const double* rel_xyz,
            const int* neigh_Z,
            size_t n_neigh,
            double* desc_out,
            SingleCenterWorkspace& ws
        ) const;

        /// @brief Zero-allocation value-only SOAP evaluation for a single center atom inside an LAE cell,
        /// computing minimum-image displacements around atom `center_idx_0based`.
        /// `cell_3x3` has layout `[ax, ay, az, bx, by, bz, cx, cy, cz]`.
        void evaluateSingleCenterLae(
            const double* cell_3x3,
            const int* pbc_3,
            const double* pos_3xn,
            const int* Z_n,
            size_t n_atoms,
            size_t center_idx_0based,
            double* desc_out,
            SingleCenterWorkspace& ws
        ) const;

        SoapDescriptor* clone() const override { return new SoapDescriptor(*this); }

    private:
        struct PairMeta {
            size_t ia{};
            size_t jb{};
            size_t a{};
            size_t b{};
            size_t s1{};
            size_t s2{};
            double sym_factor{1.0};
        };

        void initRadialBasis();
        void initPairMetadata();

        std::vector<size_t> collectTargetAtoms(const NeighbourLists& nl) const;

        struct Scratch;
        void evaluateAtomImpl(
            size_t atom_idx,
            const NeighbourLists& nl,
            const std::vector<Species>& atom_species,
            bool compute_gradients,
            Scratch& scratch,
            std::vector<size_t>& neigh_indices,
            std::vector<Vector3>& neigh_r_ij,
            std::vector<double>& desc_out,
            std::vector<double>& grad_out
        ) const;

        void computeRadialFunctions(
            double r_ij, bool compute_gradients, Scratch& scratch
        ) const;

        void evaluateFilteredNeighbors(
            int center_Z,
            double* desc_out,
            SingleCenterWorkspace& ws
        ) const;

        SoapParams params;
        CosCutoff cos_cutoff;
        soap_math::SphericalHarmonicsWorkspace sh_workspace;

        double alpha{};
        double cutoff_sq{};
        double norm_radial_decay{1.0};
        size_t n_species{};
        size_t n_channels{}; // n_max * n_species
        size_t n_pairs{};
        size_t n_lm_plus{};
        size_t dim{};

        std::array<int, 128> z_to_species_idx{};
        std::vector<int> neighbour_species_z{};
        std::vector<double> tlpo_weights{};

        std::map<uint16_t, size_t> species_id_to_idx{};
        std::set<uint16_t> central_species_ids{};
        std::vector<PairMeta> pair_meta{};

        // Radial basis precomputations
        std::vector<double> r_basis{};
        std::vector<double> central_radial_coeff{};
        Matrix<RowMajor> equispaced_transform{}; // n_max x n_max (for EquispacedGauss)
        std::vector<Matrix<RowMajor>> qr_proj{}; // per l: n_max x n_radial_grid (for GTO/Poly)
    };

}

#endif

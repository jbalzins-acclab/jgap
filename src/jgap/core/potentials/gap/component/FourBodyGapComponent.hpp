#ifndef JGAP_FOURBODYGAPCOMPONENT_HPP
#define JGAP_FOURBODYGAPCOMPONENT_HPP

#include <cassert>
#include <ranges>
#include <set>
#include "../../../transform/nbody/4b/FourBodyTransformation.hpp"
#include "GapComponent.hpp"
#include "jgap/core/Matrix.hpp"
#include "jgap/core/UnseqFor.hpp"
#include "jgap/core/atomic/energy/AtomicQuantities.hpp"
#include "jgap/core/atomic/iteration/Cluster4Expansion.hpp"
#include "jgap/core/atomic/iteration/ClusterPermutationMode.hpp"
#include "jgap/core/kernels/Kernel.hpp"
#include "jgap/core/sparsification/Sparsifier.hpp"
#include "jgap/utils/Utils.hpp"

namespace jgap {

    template<size_t Dim, CKernelOfDim<Dim> TKernel>
    class FourBodyGapComponent : public GapComponent {
    public:
        static constexpr size_t Dependencies = 4;

        FourBodyGapComponent(
            const Species4AtomicSorted species,
            const ValuePtr<FourBodyTransformation<Dim>>& transformation,
            const TKernel& kernel,
            const std::vector<Descriptor<Dim>>& sparse_points,
            const std::vector<double>& optional_coeffs = {}
        ) :
            species(species),
            transformation(transformation),
            kernel(kernel),
            sparse_points(sparse_points),
            expansion(
                species,
                transformation->isSwapInvariant(1, 2) && transformation->isSwapInvariant(2, 3)
                    ? ClusterPermutationMode::NoNodePermutation
                    : ClusterPermutationMode::PermuteSameSpeciesNodes
            ) {
            if (!optional_coeffs.empty()) {
                this->setCoefficients(optional_coeffs);
            }
        }

        FourBodyGapComponent(
            const Species4AtomicSorted species,
            const ValuePtr<FourBodyTransformation<Dim>>& transformation,
            const TKernel& kernel,
            const Sparsifier<Dim>& sparsifier,
            const std::vector<Atoms>& training_data
        ) :
            FourBodyGapComponent(
                species,
                transformation,
                kernel,
                sparsifier.selectSparsePoints(getAllDescriptors(training_data, species, transformation))
            ) {}

        std::optional<AtomicQuantities> covariate(const NeighbourLists& neighbour_list) const override {
            AtomicQuantities result(nSparsePoints(), neighbour_list.nAtoms());
            bool found_any = false;

            auto it = neighbour_list.atoms_by_species.find(species.root);
            if (it != neighbour_list.atoms_by_species.end()) {
                for (size_t atom_index: it->second) {
                    found_any |= covariateAtom(atom_index, neighbour_list, result);
                }
            }

            if (!found_any) {
                return std::nullopt;
            }

            const double factor = expansion.getPermutationReductionFactor();
            if (factor != 1.0) {
                result *= factor;
            }

            return result;
        }

        Matrix<RowMajor> K_MM() const override {
            Matrix<RowMajor> result(nSparsePoints(), nSparsePoints());
            for (size_t i = 0; i < nSparsePoints(); i++) {
                for (size_t j = i; j < nSparsePoints(); j++) {
                    result(i, j) = kernel.value(sparse_points[i], sparse_points[j]);
                    result(j, i) = result(i, j);
                }
            }
            return result;
        }

        size_t nSparsePoints() const override { return sparse_points.size(); }

        Cutoffs getCutoffs() const override { return transformation->getCutoffs(); }

        std::set<Species> nonZeroCovarianceFor() const override {
            return {species.root, species.nodes[0], species.nodes[1], species.nodes[2]};
        }

        FourBodyGapComponent* clone() const override { return new FourBodyGapComponent(*this); }

        const Species4AtomicSorted& getSpecies() const { return species; }
        const ValuePtr<FourBodyTransformation<Dim>>& getTransformation() const { return transformation; }
        const TKernel& getKernel() const { return kernel; }
        const std::vector<Descriptor<Dim>>& getSparsePoints() const { return sparse_points; }

        void tabulate(TabulationData& tables) const override {
            JGAP_LOG_AND_THROW("Tabulation is not supported for 4-body GAP components (requires high-dimensional spline grids)");
        }

    private:
        bool covariateAtom(size_t atom_index, const NeighbourLists& neighbour_list, AtomicQuantities& result) const {
            return expansion.forEach(atom_index, neighbour_list, [&](const Cluster4& cluster) {
                auto descriptor = transformation->evaluateAndDifferentiate(cluster);
                const auto r01 = cluster.separation01.vec();
                const auto r02 = cluster.separation02.vec();
                const auto r03 = cluster.separation03.vec();

                for (size_t sparse_idx = 0; sparse_idx < sparse_points.size(); sparse_idx++) {
                    auto [K, gradK_wrt_q] = kernel.valueAndGradient(sparse_points[sparse_idx], descriptor.value);

                    result.energy(sparse_idx) += K;

                    Vector3 f1{0.0, 0.0, 0.0};
                    Vector3 f2{0.0, 0.0, 0.0};
                    Vector3 f3{0.0, 0.0, 0.0};
                    for (size_t dim = 0; dim < Dim; dim++) {
                        f1 -= gradK_wrt_q[dim] * descriptor.grad_r1[dim];
                        f2 -= gradK_wrt_q[dim] * descriptor.grad_r2[dim];
                        f3 -= gradK_wrt_q[dim] * descriptor.grad_r3[dim];
                    }

                    result.force(sparse_idx, cluster.idx1) += f1;
                    result.force(sparse_idx, cluster.idx2) += f2;
                    result.force(sparse_idx, cluster.idx3) += f3;
                    result.force(sparse_idx, cluster.idx0) -= (f1 + f2 + f3);

                    result.virials(sparse_idx) += Virials::dyadic(r01, f1);
                    result.virials(sparse_idx) += Virials::dyadic(r02, f2);
                    result.virials(sparse_idx) += Virials::dyadic(r03, f3);
                }
            });
        }

        static std::vector<Descriptor<Dim>> getAllDescriptors(
            const std::vector<Atoms>& training_data,
            const Species4AtomicSorted& species,
            const ValuePtr<FourBodyTransformation<Dim>>& transformation
        ) {
            std::vector<Descriptor<Dim>> all_descriptors;
            const auto mode = transformation->isSwapInvariant(1, 2) && transformation->isSwapInvariant(2, 3)
                                  ? ClusterPermutationMode::NoNodePermutation
                                  : ClusterPermutationMode::PermuteSameSpeciesNodes;
            Cluster4Expansion exp(species, mode);
            for (const auto& atoms: training_data) {
                NeighbourLists nl(atoms, transformation->getCutoffs().maxOverall());

                exp.forEach(nl, [&](const Cluster4& cluster) {
                    all_descriptors.push_back(transformation->evaluate(cluster));
                });
            }
            return all_descriptors;
        }

        Species4AtomicSorted species;
        ValuePtr<FourBodyTransformation<Dim>> transformation;
        TKernel kernel;
        std::vector<Descriptor<Dim>> sparse_points;
        Cluster4Expansion expansion;
    };
}

#endif

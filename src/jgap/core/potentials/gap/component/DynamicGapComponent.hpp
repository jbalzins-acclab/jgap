#ifndef JGAP_DYNAMICGAPCOMPONENT_HPP
#define JGAP_DYNAMICGAPCOMPONENT_HPP

#include <set>
#include <vector>

#include "GapComponent.hpp"
#include "jgap/core/Matrix.hpp"
#include "jgap/core/ValuePtr.hpp"
#include "jgap/core/atomic/descriptor/DescriptorsView.hpp"
#include "jgap/core/atomic/descriptor/DynamicDescriptors.hpp"
#include "jgap/core/kernels/DynamicKernel.hpp"
#include "jgap/core/sparsification/DynamicSparsifier.hpp"
#include "jgap/core/transform/manybody/DynamicDescriptorGenerator.hpp"

namespace jgap {

    /// @brief Non-templated GAP component for runtime-dimension atomic descriptors (such as SOAP).
    class DynamicGapComponent final : public GapComponent {
    public:
        DynamicGapComponent(
            ValuePtr<DynamicDescriptorGenerator> descriptor_generator,
            ValuePtr<DynamicKernel> kernel,
            DynamicDescriptors sparse_points,
            const std::vector<double>& optional_coeffs = {}
        );

        DynamicGapComponent(
            const ValuePtr<DynamicDescriptorGenerator>& descriptor_generator,
            const ValuePtr<DynamicKernel>& kernel,
            const DynamicSparsifier& sparsifier,
            const std::vector<Atoms>& training_data,
            const std::vector<double>& optional_coeffs = {}
        );

        std::optional<AtomicQuantities> covariate(const NeighbourLists& neighbour_list) const override;

        AtomicQuantity energy(const NeighbourLists& neighbour_list) const override;

        Matrix<RowMajor> K_MM() const override;

        size_t nSparsePoints() const override { return sparse_points.getNumDescriptors(); }

        Cutoffs getCutoffs() const override { return descriptor_generator->getCutoffs(); }

        std::set<Species> nonZeroCovarianceFor() const override;

        DynamicGapComponent* clone() const override { return new DynamicGapComponent(*this); }

        void tabulate(TabulationData& tables) const override;

        const ValuePtr<DynamicDescriptorGenerator>& getDescriptorGenerator() const { return descriptor_generator; }
        const ValuePtr<DynamicKernel>& getKernel() const { return kernel; }
        const DynamicDescriptors& getSparsePoints() const { return sparse_points; }

    private:
        static DynamicDescriptors getAllDescriptors(
            const std::vector<Atoms>& training_data, const ValuePtr<DynamicDescriptorGenerator>& descriptor_generator
        );

        ValuePtr<DynamicDescriptorGenerator> descriptor_generator;
        ValuePtr<DynamicKernel> kernel;
        DynamicDescriptors sparse_points;
    };

}

#endif

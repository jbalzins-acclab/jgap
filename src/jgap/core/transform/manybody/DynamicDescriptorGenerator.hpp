#ifndef JGAP_DYNAMICDESCRIPTORGENERATOR_HPP
#define JGAP_DYNAMICDESCRIPTORGENERATOR_HPP

#include <cstddef>
#include <functional>
#include <set>

#include "jgap/core/ValuePtr.hpp"
#include "jgap/core/Vector3.hpp"
#include "jgap/core/atomic/descriptor/DynamicDescriptors.hpp"
#include "jgap/core/atomic/descriptor/DynamicManyBodyDescriptors.hpp"
#include "jgap/core/atomic/neighbours/NeighbourLists.hpp"
#include "jgap/core/atomic/species/Species.hpp"
#include "jgap/core/potentials/Cutoffs.hpp"

namespace jgap {

    /// @brief Per-atom view passed to streaming component evaluators.
    struct DynamicAtomEvaluation {
        size_t atom_index{};
        const double* descriptor_value{};       // Length: dim
        size_t n_neighbours{};
        const size_t* neighbour_atom_indices{}; // Length: n_neighbours
        const Vector3* neighbour_r_ij{};        // Length: n_neighbours (r_j_img - r_i)
        const double* grad_wrt_r_ij{};          // Row-major (3 * n_neighbours) x dim: +d(q_d)/d(r_ij_c)
    };

    /// @brief Abstract generator for runtime-dimension atomic environment descriptors (e.g. SOAP).
    class DynamicDescriptorGenerator {
    public:
        virtual ~DynamicDescriptorGenerator() = default;

        virtual size_t getDim() const = 0;
        virtual Cutoffs getCutoffs() const = 0;

        /// @brief Central atom species this generator evaluates on. Empty set acts as a wildcard for all species.
        virtual std::set<Species> getCentralSpecies() const = 0;

        /// @brief All species (central and neighbour) referenced by this generator.
        virtual std::set<Species> getAllSpecies() const = 0;

        virtual DynamicDescriptors computeValues(const NeighbourLists& nl) const = 0;
        virtual DynamicManyBodyDescriptors computeValuesAndGradients(const NeighbourLists& nl) const = 0;

        /// @brief Streams descriptor values and neighbour gradients for each matching atom in `nl`.
        /// @note Invocations of `callback` may occur concurrently across threads if `parallel` is true.
        virtual void evaluateAtoms(
            const NeighbourLists& nl,
            const std::function<void(const DynamicAtomEvaluation&)>& callback,
            bool parallel = false
        ) const = 0;

        virtual DynamicDescriptorGenerator* clone() const = 0;
    };

    static_assert(Cloneable<DynamicDescriptorGenerator>);
}

#endif

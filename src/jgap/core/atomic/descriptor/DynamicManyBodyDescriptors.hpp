#ifndef JGAP_DYNAMICMANYBODYDESCRIPTORS_HPP
#define JGAP_DYNAMICMANYBODYDESCRIPTORS_HPP

#include <cassert>
#include <cstddef>
#include <vector>

#include "jgap/core/Vector3.hpp"
#include "jgap/core/atomic/descriptor/DynamicDescriptors.hpp"
#include "jgap/core/atomic/energy/Virials.hpp"

namespace jgap {

    /// @brief Sparse per-descriptor gradient entry for a single participating atom.
    struct DynamicDescriptorAtomGradient {
        size_t atom_index{};
        size_t grad_offset{}; // Starting index in DynamicManyBodyDescriptors::forces (in Vector3 units)
    };

    /// @brief Runtime-dimension atomic descriptors with accumulated virials and sparse per-atom forces.
    ///
    /// For each target central atom `desc_idx` in [0, n_descriptors):
    /// - `values(desc_idx, d)` stores descriptor component `d`
    /// - `virials[desc_idx * dim + d]` stores the accumulated virial tensor for component `d`
    /// - `atom_grad_ranges[desc_idx]` .. `atom_grad_ranges[desc_idx + 1]` indexes into `atom_gradients`,
    ///   where each entry gives `atom_index` and an offset into `forces` of length `dim` storing
    ///   $-\partial q_d / \partial \vec{r}_{\text{atom}}$.
    struct DynamicManyBodyDescriptors {
        size_t n_atoms = 0;
        size_t dim = 0;
        DynamicDescriptors values;
        std::vector<size_t> central_atom_indices{};
        std::vector<Virials> virials{};
        std::vector<DynamicDescriptorAtomGradient> atom_gradients{};
        std::vector<size_t> atom_grad_ranges{};
        std::vector<Vector3> forces{};

        DynamicManyBodyDescriptors() : values(0, 0) {}

        DynamicManyBodyDescriptors(size_t n_descriptors, size_t n_atoms, size_t dim)
            : n_atoms(n_atoms),
              dim(dim),
              values(n_descriptors, dim),
              central_atom_indices(n_descriptors, 0),
              virials(n_descriptors * dim),
              atom_grad_ranges(n_descriptors + 1, 0) {}

        size_t getNumDescriptors() const { return values.getNumDescriptors(); }
        size_t getDim() const { return dim; }

        Virials& virial(size_t desc_idx, size_t d) {
            assert(desc_idx < getNumDescriptors() && d < dim);
            return virials[desc_idx * dim + d];
        }

        const Virials& virial(size_t desc_idx, size_t d) const {
            assert(desc_idx < getNumDescriptors() && d < dim);
            return virials[desc_idx * dim + d];
        }

        /// @brief Returns pointer to `dim` Vector3 force entries ($-\partial q / \partial \vec{r}_k$) for entry `entry_idx`.
        Vector3* entryForces(size_t entry_idx) {
            return forces.data() + atom_gradients[entry_idx].grad_offset;
        }

        const Vector3* entryForces(size_t entry_idx) const {
            return forces.data() + atom_gradients[entry_idx].grad_offset;
        }
    };

}

#endif

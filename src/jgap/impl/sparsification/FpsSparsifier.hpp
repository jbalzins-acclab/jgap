#ifndef JGAP_FPSSPARSIFIER_HPP
#define JGAP_FPSSPARSIFIER_HPP

#include <cstddef>

#include "jgap/core/sparsification/DynamicSparsifier.hpp"

namespace jgap {

    /// @brief Greedy Farthest Point Sampling (FPS / pivot) sparsifier in Euclidean descriptor space.
    class FpsSparsifier final : public DynamicSparsifier {
    public:
        FpsSparsifier(size_t seed, size_t n_sparse_points) : seed(seed), n_sparse_points(n_sparse_points) {}

        DynamicDescriptors selectSparsePoints(const DynamicDescriptors& descriptors) const override;

        size_t getSeed() const { return seed; }
        size_t getNSparsePoints() const { return n_sparse_points; }

    private:
        size_t seed;
        size_t n_sparse_points;
    };

}

#endif

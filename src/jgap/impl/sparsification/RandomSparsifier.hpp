#ifndef JGAP_RANDOMSPARSIFIER_HPP
#define JGAP_RANDOMSPARSIFIER_HPP

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <random>
#include <vector>

#include "jgap/core/io/log/CurrentLogger.hpp"
#include "jgap/core/sparsification/DynamicSparsifier.hpp"

namespace jgap {

    /// @brief Uniform random sampling without replacement for runtime-dimension descriptors.
    class RandomSparsifier final : public DynamicSparsifier {
    public:
        RandomSparsifier(size_t seed, size_t n_sparse_points) : seed(seed), n_sparse_points(n_sparse_points) {}

        DynamicDescriptors selectSparsePoints(const DynamicDescriptors& descriptors) const override {
            const size_t N = descriptors.getNumDescriptors();
            const size_t D = descriptors.getDim();

            if (N == 0 || n_sparse_points == 0) {
                return DynamicDescriptors(0, D);
            }
            if (N <= n_sparse_points) {
                DynamicDescriptors copy = descriptors;
                return copy;
            }

            std::vector<size_t> indices(N);
            std::iota(indices.begin(), indices.end(), 0);
            std::mt19937 gen(seed);
            std::shuffle(indices.begin(), indices.end(), gen);
            indices.resize(n_sparse_points);
            std::sort(indices.begin(), indices.end());

            DynamicDescriptors result(n_sparse_points, D);
            for (size_t m = 0; m < n_sparse_points; ++m) {
                const size_t src = indices[m];
                for (size_t d = 0; d < D; ++d) {
                    result(m, d) = descriptors(src, d);
                }
            }

            JGAP_LOG_INFO("Random sparsification selected {} / {} points (dim={})", n_sparse_points, N, D);
            return result;
        }

        size_t getSeed() const { return seed; }
        size_t getNSparsePoints() const { return n_sparse_points; }

    private:
        size_t seed;
        size_t n_sparse_points;
    };

}

#endif

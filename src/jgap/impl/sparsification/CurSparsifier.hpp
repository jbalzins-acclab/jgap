#ifndef JGAP_CURSPARSIFIER_HPP
#define JGAP_CURSPARSIFIER_HPP

#include <cstddef>
#include <optional>

#include "jgap/core/sparsification/DynamicSparsifier.hpp"

namespace jgap {

    /// @brief CUR matrix decomposition sparsifier based on SVD leverage scores
    /// (Mahoney & Drineas 2009; matching QUIP's `cur_decomposition`).
    class CurSparsifier final : public DynamicSparsifier {
    public:
        CurSparsifier(
            size_t seed,
            size_t n_sparse_points,
            std::optional<size_t> rank = std::nullopt,
            size_t n_iter = 0
        ) :
            seed(seed), n_sparse_points(n_sparse_points), rank(rank), n_iter(n_iter) {}

        DynamicDescriptors selectSparsePoints(const DynamicDescriptors& descriptors) const override;

        size_t getSeed() const { return seed; }
        size_t getNSparsePoints() const { return n_sparse_points; }
        std::optional<size_t> getRank() const { return rank; }
        size_t getNIter() const { return n_iter; }

    private:
        size_t seed;
        size_t n_sparse_points;
        std::optional<size_t> rank;
        size_t n_iter;
    };

}

#endif

#include "FpsSparsifier.hpp"

#include <Eigen/Dense>
#include <algorithm>
#include <limits>
#include <random>
#include <vector>

#include "jgap/core/io/log/CurrentLogger.hpp"

namespace jgap {

    DynamicDescriptors FpsSparsifier::selectSparsePoints(const DynamicDescriptors& descriptors) const {
        const size_t N = descriptors.getNumDescriptors();
        const size_t D = descriptors.getDim();

        if (N == 0 || n_sparse_points == 0) {
            return DynamicDescriptors(0, D);
        }
        if (N <= n_sparse_points) {
            DynamicDescriptors copy = descriptors;
            return copy;
        }

        using EigenMatrixRow = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
        using EigenVector = Eigen::Matrix<double, Eigen::Dynamic, 1>;

        Eigen::Map<const EigenMatrixRow> X(
            descriptors.getData().data(), static_cast<Eigen::Index>(N), static_cast<Eigen::Index>(D)
        );
        EigenVector norms_sq = X.rowwise().squaredNorm();

        std::mt19937 gen(seed);
        std::uniform_int_distribution<size_t> dist(0, N - 1);
        size_t current = dist(gen);

        std::vector<double> min_dist_sq(N, std::numeric_limits<double>::infinity());
        std::vector<size_t> selected;
        selected.reserve(n_sparse_points);
        std::vector<bool> used(N, false);

        for (size_t m = 0; m < n_sparse_points; ++m) {
            selected.push_back(current);
            used[current] = true;
            min_dist_sq[current] = 0.0;

            if (m + 1 == n_sparse_points) {
                break;
            }

            // ||x_i - x_c||^2 = ||x_i||^2 + ||x_c||^2 - 2 x_i . x_c
            EigenVector dots = X * X.row(static_cast<Eigen::Index>(current)).transpose();
            const double norm_c = norms_sq[static_cast<Eigen::Index>(current)];

            size_t next_idx = 0;
            double max_min_dist = -1.0;
            for (size_t i = 0; i < N; ++i) {
                if (used[i]) continue;
                const double d_sq = std::max(
                    0.0,
                    norms_sq[static_cast<Eigen::Index>(i)] + norm_c - 2.0 * dots[static_cast<Eigen::Index>(i)]
                );
                if (d_sq < min_dist_sq[i]) {
                    min_dist_sq[i] = d_sq;
                }
                if (min_dist_sq[i] > max_min_dist) {
                    max_min_dist = min_dist_sq[i];
                    next_idx = i;
                }
            }
            current = next_idx;
        }

        DynamicDescriptors result(n_sparse_points, D);
        for (size_t m = 0; m < n_sparse_points; ++m) {
            const size_t src = selected[m];
            for (size_t d = 0; d < D; ++d) {
                result(m, d) = descriptors(src, d);
            }
        }

        JGAP_LOG_INFO("FPS sparsification selected {} / {} points (dim={})", n_sparse_points, N, D);
        return result;
    }

}

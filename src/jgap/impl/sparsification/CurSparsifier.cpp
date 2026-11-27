#include "CurSparsifier.hpp"

#include <Eigen/Dense>
#include <Eigen/QR>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

#include "jgap/core/UnseqFor.hpp"
#include "jgap/core/io/log/CurrentLogger.hpp"

namespace jgap {

    DynamicDescriptors CurSparsifier::selectSparsePoints(const DynamicDescriptors& descriptors) const {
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
        using EigenMatrixCol = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>;
        using EigenVector = Eigen::Matrix<double, Eigen::Dynamic, 1>;

        Eigen::Map<const EigenMatrixRow> X(
            descriptors.getData().data(), static_cast<Eigen::Index>(N), static_cast<Eigen::Index>(D)
        );

        EigenMatrixCol U;
        EigenVector singular_values;

        // For tall matrices (N > 2*D), compute thin QR first so SVD runs on D x D R-factor in O(N D^2).
        if (N > 2 * D) {
            EigenMatrixCol X_col = X;
            Eigen::HouseholderQR<EigenMatrixCol> qr(X_col);
            EigenMatrixCol R = qr.matrixQR().topLeftCorner(static_cast<Eigen::Index>(D), static_cast<Eigen::Index>(D))
                                   .template triangularView<Eigen::Upper>();
            Eigen::BDCSVD<EigenMatrixCol> svd(R, Eigen::ComputeFullU);
            singular_values = svd.singularValues();
            EigenMatrixCol U_r = svd.matrixU();

            EigenMatrixCol Q_full_pad = EigenMatrixCol::Zero(static_cast<Eigen::Index>(N), static_cast<Eigen::Index>(D));
            Q_full_pad.topLeftCorner(static_cast<Eigen::Index>(D), static_cast<Eigen::Index>(D)) = U_r;
            U.noalias() = qr.householderQ() * Q_full_pad;
        } else {
            EigenMatrixCol X_col = X;
            Eigen::BDCSVD<EigenMatrixCol> svd(X_col, Eigen::ComputeThinU);
            singular_values = svd.singularValues();
            U = svd.matrixU();
        }

        const double s_max = singular_values.size() > 0 ? singular_values[0] : 0.0;
        const double tol = std::max(1e-12, 1e-12 * s_max);
        size_t nonzero_rank = 0;
        for (Eigen::Index r = 0; r < singular_values.size(); ++r) {
            if (singular_values[r] > tol) {
                ++nonzero_rank;
            }
        }
        if (nonzero_rank == 0) {
            nonzero_rank = 1;
        }

        size_t k = 0;
        if (rank.has_value()) {
            k = std::clamp<size_t>(*rank, 1, static_cast<size_t>(U.cols()));
        } else {
            k = std::max<size_t>(1, nonzero_rank / 2);
        }
        k = std::min(k, static_cast<size_t>(U.cols()));

        std::vector<double> leverage_prob(N, 0.0);
        const double scale = static_cast<double>(n_sparse_points) / static_cast<double>(k);
        for (size_t i = 0; i < N; ++i) {
            double norm_sq = 0.0;
            for (size_t r = 0; r < k; ++r) {
                const double u = U(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(r));
                norm_sq += u * u;
            }
            leverage_prob[i] = std::min(1.0, scale * norm_sq);
        }

        std::vector<size_t> selected_indices(n_sparse_points);

        if (n_iter == 0) {
            std::vector<size_t> order(N);
            std::iota(order.begin(), order.end(), 0);
            std::partial_sort(
                order.begin(),
                order.begin() + static_cast<std::ptrdiff_t>(n_sparse_points),
                order.end(),
                [&](size_t a, size_t b) { return leverage_prob[a] > leverage_prob[b]; }
            );
            selected_indices.assign(order.begin(), order.begin() + static_cast<std::ptrdiff_t>(n_sparse_points));
        } else {
            std::mt19937 gen(seed);
            std::uniform_real_distribution<double> uniform_dist(0.0, 1.0);
            std::vector<std::vector<size_t>> candidates(n_iter, std::vector<size_t>(n_sparse_points));
            std::vector<std::pair<double, size_t>> scored(N);

            for (size_t iter = 0; iter < n_iter; ++iter) {
                for (size_t i = 0; i < N; ++i) {
                    scored[i] = {uniform_dist(gen) - leverage_prob[i], i};
                }
                std::partial_sort(
                    scored.begin(),
                    scored.begin() + static_cast<std::ptrdiff_t>(n_sparse_points),
                    scored.end(),
                    [](const auto& a, const auto& b) { return a.first < b.first; }
                );
                for (size_t m = 0; m < n_sparse_points; ++m) {
                    candidates[iter][m] = scored[m].second;
                }
            }

            EigenMatrixCol X_T = X.transpose(); // D x N
            const double x_norm_sq = X_T.squaredNorm();
            std::vector<double> errors(n_iter, std::numeric_limits<double>::infinity());

            unseqForIndex(0, n_iter, [&](size_t iter) {
                // Form C_T (D x M) from selected columns of X_T and compute projection error ||X_T - Q_C Q_C^T X_T||_F^2.
                EigenMatrixCol C_T(static_cast<Eigen::Index>(D), static_cast<Eigen::Index>(n_sparse_points));
                for (size_t m = 0; m < n_sparse_points; ++m) {
                    C_T.col(static_cast<Eigen::Index>(m)) = X_T.col(static_cast<Eigen::Index>(candidates[iter][m]));
                }

                Eigen::ColPivHouseholderQR<EigenMatrixCol> qr_c(C_T);
                qr_c.setThreshold(1e-12);
                const Eigen::Index eff_rank = qr_c.rank();
                double proj_norm_sq = 0.0;
                if (eff_rank > 0) {
                    EigenMatrixCol Q_full = qr_c.householderQ();
                    EigenMatrixCol Q_r = Q_full.leftCols(eff_rank);
                    EigenMatrixCol Q_T_X = Q_r.transpose() * X_T;
                    proj_norm_sq = Q_T_X.squaredNorm();
                }
                errors[iter] = std::max(0.0, x_norm_sq - proj_norm_sq);
            });

            const size_t best_iter = static_cast<size_t>(
                std::min_element(errors.begin(), errors.end()) - errors.begin()
            );
            selected_indices = candidates[best_iter];
        }

        std::sort(selected_indices.begin(), selected_indices.end());

        DynamicDescriptors result(n_sparse_points, D);
        for (size_t m = 0; m < n_sparse_points; ++m) {
            const size_t src_idx = selected_indices[m];
            for (size_t d = 0; d < D; ++d) {
                result(m, d) = descriptors(src_idx, d);
            }
        }

        JGAP_LOG_INFO(
            "CUR sparsification selected {} / {} points (dim={}, rank={}, n_iter={})",
            n_sparse_points, N, D, k, n_iter
        );

        return result;
    }

}

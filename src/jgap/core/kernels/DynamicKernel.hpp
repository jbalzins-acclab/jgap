#ifndef JGAP_DYNAMICKERNEL_HPP
#define JGAP_DYNAMICKERNEL_HPP

#include <cassert>
#include <cstddef>
#include <vector>

#include "jgap/core/Matrix.hpp"
#include "jgap/core/ValuePtr.hpp"
#include "jgap/core/atomic/descriptor/DescriptorsView.hpp"

namespace jgap {

    /// @brief Abstract covariance kernel for runtime-dimension descriptors.
    class DynamicKernel {
    public:
        virtual ~DynamicKernel() = default;

        virtual double value(const double* q1, const double* q2, size_t dim) const = 0;

        virtual double valueAndGradient(
            const double* sparse_point, const double* q, size_t dim, double* grad_out
        ) const = 0;

        /// @brief Evaluates symmetric M x M sparse covariance matrix K_MM.
        virtual void computeK_MM(const DescriptorsView& sparse_points, Matrix<RowMajor>& out) const {
            const size_t M = sparse_points.getNumDescriptors();
            const size_t dim = sparse_points.getDim();
            assert(out.nRows() == M && out.nColumns() == M);
            for (size_t i = 0; i < M; ++i) {
                const double* s_i = sparse_points.rawData() + i * dim;
                for (size_t j = i; j < M; ++j) {
                    const double* s_j = sparse_points.rawData() + j * dim;
                    const double k_ij = value(s_i, s_j, dim);
                    out(i, j) = k_ij;
                    out(j, i) = k_ij;
                }
            }
        }

        /// @brief Evaluates k[m] = K(s_m, q) and grad_out[m * dim + d] = dK(s_m, q) / dq_d for all m in [0, M).
        virtual void batchValueAndGradient(
            const DescriptorsView& sparse_points, const double* q, double* k_out, double* grad_out_row_major
        ) const {
            const size_t M = sparse_points.getNumDescriptors();
            const size_t dim = sparse_points.getDim();
            for (size_t m = 0; m < M; ++m) {
                const double* s_m = sparse_points.rawData() + m * dim;
                k_out[m] = valueAndGradient(s_m, q, dim, grad_out_row_major + m * dim);
            }
        }

        /// @brief Evaluates sum_m coeffs[m] * K(s_m, q) and weighted_grad_q_out[d] = sum_m coeffs[m] * dK(s_m, q)/dq_d.
        virtual void batchEnergyAndWeightedGrad(
            const DescriptorsView& sparse_points,
            const double* coeffs,
            const double* q,
            double& energy_out,
            double* weighted_grad_q_out
        ) const {
            const size_t M = sparse_points.getNumDescriptors();
            const size_t dim = sparse_points.getDim();
            std::vector<double> grad_tmp(dim);
            std::fill_n(weighted_grad_q_out, dim, 0.0);
            energy_out = 0.0;
            for (size_t m = 0; m < M; ++m) {
                const double* s_m = sparse_points.rawData() + m * dim;
                const double k_val = valueAndGradient(s_m, q, dim, grad_tmp.data());
                const double c = coeffs[m];
                energy_out += c * k_val;
                for (size_t d = 0; d < dim; ++d) {
                    weighted_grad_q_out[d] += c * grad_tmp[d];
                }
            }
        }

        virtual DynamicKernel* clone() const = 0;
    };

    static_assert(Cloneable<DynamicKernel>);
}

#endif

#ifndef JGAP_DOTPRODUCTKERNEL_HPP
#define JGAP_DOTPRODUCTKERNEL_HPP

#include <cmath>
#include <cstddef>

#include "jgap/core/io/log/CurrentLogger.hpp"
#include "jgap/core/kernels/DynamicKernel.hpp"

namespace jgap {

    /// @brief Polynomial / dot-product covariance kernel for SOAP and related descriptors:
    /// $k(\mathbf{q}_1, \mathbf{q}_2) = \delta^2 (\mathbf{q}_1 \cdot \mathbf{q}_2)^\zeta$.
    class DotProductKernel final : public DynamicKernel {
    public:
        DotProductKernel() = default;

        DotProductKernel(double energy_scale, double zeta)
            : energy_scale(energy_scale), prefactor(energy_scale * energy_scale), zeta(zeta) {
            if (energy_scale < 0.0) {
                JGAP_LOG_AND_THROW("DotProductKernel energy_scale must be non-negative, got {}", energy_scale);
            }
            if (zeta < 1.0) {
                JGAP_LOG_AND_THROW("DotProductKernel zeta must be >= 1.0, got {}", zeta);
            }
        }

        double getEnergyScale() const { return energy_scale; }
        double getZeta() const { return zeta; }

        double value(const double* q1, const double* q2, size_t dim) const override;

        double valueAndGradient(
            const double* sparse_point, const double* q, size_t dim, double* grad_out
        ) const override;

        void computeK_MM(const DescriptorsView& sparse_points, Matrix<RowMajor>& out) const override;

        void batchValueAndGradient(
            const DescriptorsView& sparse_points, const double* q, double* k_out, double* grad_out_row_major
        ) const override;

        void batchEnergyAndWeightedGrad(
            const DescriptorsView& sparse_points,
            const double* coeffs,
            const double* q,
            double& energy_out,
            double* weighted_grad_q_out
        ) const override;

        DotProductKernel* clone() const override { return new DotProductKernel(*this); }

    private:
        double energy_scale{1.0};
        double prefactor{1.0};
        double zeta{1.0};
    };

}

#endif

#ifndef JGAP_DYNAMICDISTANCEKERNELS_HPP
#define JGAP_DYNAMICDISTANCEKERNELS_HPP

#include <cassert>
#include <cmath>
#include <cstddef>
#include <vector>

#include "jgap/core/io/log/CurrentLogger.hpp"
#include "jgap/core/kernels/DynamicKernel.hpp"

namespace jgap {

    /// @brief Shared base for dynamic-dimension distance-based kernels (SquaredExp, Cauchy, Wendland).
    class DynamicDistanceKernelBase : public DynamicKernel {
    public:
        DynamicDistanceKernelBase() = default;

        DynamicDistanceKernelBase(
            double energy_scale, const std::vector<double>& length_scales, size_t cutoff_dimensions = 0
        ) :
            energy_scale(energy_scale),
            prefactor(energy_scale * energy_scale),
            cutoff_dimensions(cutoff_dimensions),
            inverse_length_scales_squared(length_scales.size()) {
            if (cutoff_dimensions > 1) {
                JGAP_LOG_AND_THROW("cutoff_dimensions must be 0 or 1, got {}", cutoff_dimensions);
            }
            for (size_t d = 0; d < length_scales.size(); ++d) {
                if (length_scales[d] <= 0.0) {
                    JGAP_LOG_AND_THROW("Length scale at index {} must be positive, got {}", d, length_scales[d]);
                }
                inverse_length_scales_squared[d] = 1.0 / (length_scales[d] * length_scales[d]);
            }
        }

        double getEnergyScale() const { return energy_scale; }
        size_t getExpDimensions() const { return inverse_length_scales_squared.size(); }
        size_t getCutoffDimensions() const { return cutoff_dimensions; }
        size_t getTotalDimensions() const { return inverse_length_scales_squared.size() + cutoff_dimensions; }

        std::vector<double> getLengthScales() const {
            std::vector<double> result(inverse_length_scales_squared.size());
            for (size_t d = 0; d < inverse_length_scales_squared.size(); ++d) {
                result[d] = 1.0 / std::sqrt(inverse_length_scales_squared[d]);
            }
            return result;
        }

    protected:
        double computeSquaredScaledDist(const double* q1, const double* q2, size_t dim) const {
            const size_t exp_dim = inverse_length_scales_squared.size();
            assert(dim == exp_dim + cutoff_dimensions);
            double dist_sq = 0.0;
            for (size_t d = 0; d < exp_dim; ++d) {
                const double diff = q2[d] - q1[d];
                dist_sq += diff * diff * inverse_length_scales_squared[d];
            }
            return dist_sq;
        }

        double energy_scale{1.0};
        double prefactor{1.0};
        size_t cutoff_dimensions{0};
        std::vector<double> inverse_length_scales_squared{};
    };

    class DynamicSquaredExpKernel final : public DynamicDistanceKernelBase {
    public:
        using DynamicDistanceKernelBase::DynamicDistanceKernelBase;

        double value(const double* q1, const double* q2, size_t dim) const override {
            const size_t exp_dim = inverse_length_scales_squared.size();
            const double exp_arg = computeSquaredScaledDist(q1, q2, dim);
            double val = prefactor * std::exp(-0.5 * exp_arg);
            if (cutoff_dimensions == 1) {
                val *= q1[exp_dim] * q2[exp_dim];
            }
            return val;
        }

        double valueAndGradient(
            const double* sparse_point, const double* q, size_t dim, double* grad_out
        ) const override {
            const size_t exp_dim = inverse_length_scales_squared.size();
            const double exp_arg = computeSquaredScaledDist(sparse_point, q, dim);
            double val = prefactor * std::exp(-0.5 * exp_arg);
            if (cutoff_dimensions == 1) {
                grad_out[exp_dim] = val * sparse_point[exp_dim];
                val *= sparse_point[exp_dim] * q[exp_dim];
            }
            for (size_t d = 0; d < exp_dim; ++d) {
                grad_out[d] = val * (sparse_point[d] - q[d]) * inverse_length_scales_squared[d];
            }
            return val;
        }

        DynamicSquaredExpKernel* clone() const override { return new DynamicSquaredExpKernel(*this); }
    };

    class DynamicCauchyKernel final : public DynamicDistanceKernelBase {
    public:
        using DynamicDistanceKernelBase::DynamicDistanceKernelBase;

        double value(const double* q1, const double* q2, size_t dim) const override {
            const size_t exp_dim = inverse_length_scales_squared.size();
            const double dist_sq = computeSquaredScaledDist(q1, q2, dim);
            double val = prefactor / (1.0 + dist_sq);
            if (cutoff_dimensions == 1) {
                val *= q1[exp_dim] * q2[exp_dim];
            }
            return val;
        }

        double valueAndGradient(
            const double* sparse_point, const double* q, size_t dim, double* grad_out
        ) const override {
            const size_t exp_dim = inverse_length_scales_squared.size();
            const double dist_sq = computeSquaredScaledDist(sparse_point, q, dim);
            const double inv_denom = 1.0 / (1.0 + dist_sq);
            const double base_val = prefactor * inv_denom;
            double val = base_val;
            if (cutoff_dimensions == 1) {
                grad_out[exp_dim] = base_val * sparse_point[exp_dim];
                val = base_val * sparse_point[exp_dim] * q[exp_dim];
            }
            const double factor = val * inv_denom * 2.0;
            for (size_t d = 0; d < exp_dim; ++d) {
                grad_out[d] = factor * (sparse_point[d] - q[d]) * inverse_length_scales_squared[d];
            }
            return val;
        }

        DynamicCauchyKernel* clone() const override { return new DynamicCauchyKernel(*this); }
    };

    class DynamicWendlandKernel final : public DynamicDistanceKernelBase {
    public:
        using DynamicDistanceKernelBase::DynamicDistanceKernelBase;

        double value(const double* q1, const double* q2, size_t dim) const override {
            const size_t exp_dim = inverse_length_scales_squared.size();
            const double dist_sq = computeSquaredScaledDist(q1, q2, dim);
            if (dist_sq >= 1.0) {
                return 0.0;
            }
            const double r = std::sqrt(dist_sq);
            const double omr = 1.0 - r;
            const double omr2 = omr * omr;
            double val = prefactor * omr2 * omr2 * (1.0 + 4.0 * r);
            if (cutoff_dimensions == 1) {
                val *= q1[exp_dim] * q2[exp_dim];
            }
            return val;
        }

        double valueAndGradient(
            const double* sparse_point, const double* q, size_t dim, double* grad_out
        ) const override {
            const size_t exp_dim = inverse_length_scales_squared.size();
            const double dist_sq = computeSquaredScaledDist(sparse_point, q, dim);
            if (dist_sq >= 1.0) {
                std::fill_n(grad_out, dim, 0.0);
                return 0.0;
            }
            const double r = std::sqrt(dist_sq);
            const double omr = 1.0 - r;
            const double omr2 = omr * omr;
            const double omr3 = omr2 * omr;
            const double base_val = prefactor * omr2 * omr2 * (1.0 + 4.0 * r);
            double val = base_val;
            if (cutoff_dimensions == 1) {
                grad_out[exp_dim] = base_val * sparse_point[exp_dim];
                val = base_val * sparse_point[exp_dim] * q[exp_dim];
            }
            double factor = 20.0 * prefactor * omr3;
            if (cutoff_dimensions == 1) {
                factor *= sparse_point[exp_dim] * q[exp_dim];
            }
            for (size_t d = 0; d < exp_dim; ++d) {
                grad_out[d] = factor * (sparse_point[d] - q[d]) * inverse_length_scales_squared[d];
            }
            return val;
        }

        DynamicWendlandKernel* clone() const override { return new DynamicWendlandKernel(*this); }
    };

}

#endif

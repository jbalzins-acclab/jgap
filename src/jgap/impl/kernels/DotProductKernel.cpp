#include "DotProductKernel.hpp"

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <vector>

namespace jgap {

    namespace {
        using EigenMatrixRow = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
        using EigenVector = Eigen::Matrix<double, Eigen::Dynamic, 1>;

        inline double fastIntPow(double base, int exp) {
            double result = 1.0;
            while (exp > 0) {
                if (exp & 1) result *= base;
                base *= base;
                exp >>= 1;
            }
            return result;
        }

        inline void evalPowAndDeriv(double dot, double zeta, double& p_val, double& p_deriv) {
            if (zeta == 1.0) {
                p_val = dot;
                p_deriv = 1.0;
                return;
            }

            const double rounded = std::round(zeta);
            if (std::abs(zeta - rounded) < 1e-12 && rounded >= 1.0 && rounded <= 1024.0) {
                const int int_zeta = static_cast<int>(rounded);
                const double pow_zm1 = fastIntPow(dot, int_zeta - 1);
                p_val = pow_zm1 * dot;
                p_deriv = zeta * pow_zm1;
                return;
            }

            if (dot <= 0.0) {
                p_val = 0.0;
                p_deriv = 0.0;
                return;
            }

            const double pow_zm1 = std::pow(dot, zeta - 1.0);
            p_val = pow_zm1 * dot;
            p_deriv = zeta * pow_zm1;
        }
    }

    double DotProductKernel::value(const double* q1, const double* q2, size_t dim) const {
        Eigen::Map<const EigenVector> v1(q1, static_cast<Eigen::Index>(dim));
        Eigen::Map<const EigenVector> v2(q2, static_cast<Eigen::Index>(dim));
        double p_val = 0.0;
        double p_deriv = 0.0;
        evalPowAndDeriv(v1.dot(v2), zeta, p_val, p_deriv);
        return prefactor * p_val;
    }

    double DotProductKernel::valueAndGradient(
        const double* sparse_point, const double* q, size_t dim, double* grad_out
    ) const {
        Eigen::Map<const EigenVector> s(sparse_point, static_cast<Eigen::Index>(dim));
        Eigen::Map<const EigenVector> q_vec(q, static_cast<Eigen::Index>(dim));
        Eigen::Map<EigenVector> g_out(grad_out, static_cast<Eigen::Index>(dim));

        double p_val = 0.0;
        double p_deriv = 0.0;
        evalPowAndDeriv(s.dot(q_vec), zeta, p_val, p_deriv);

        g_out.noalias() = (prefactor * p_deriv) * s;
        return prefactor * p_val;
    }

    void DotProductKernel::computeK_MM(const DescriptorsView& sparse_points, Matrix<RowMajor>& out) const {
        const size_t M = sparse_points.getNumDescriptors();
        const size_t dim = sparse_points.getDim();
        assert(out.nRows() == M && out.nColumns() == M);
        if (M == 0) {
            return;
        }

        Eigen::Map<const EigenMatrixRow> S(
            sparse_points.rawData(), static_cast<Eigen::Index>(M), static_cast<Eigen::Index>(dim)
        );
        Eigen::Map<EigenMatrixRow> K(
            out.flatData().data(), static_cast<Eigen::Index>(M), static_cast<Eigen::Index>(M)
        );

        K.noalias() = S * S.transpose();

        for (size_t i = 0; i < M; ++i) {
            for (size_t j = i; j < M; ++j) {
                double p_val = 0.0;
                double p_deriv = 0.0;
                evalPowAndDeriv(K(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)), zeta, p_val, p_deriv);
                const double k_ij = prefactor * p_val;
                K(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = k_ij;
                K(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i)) = k_ij;
            }
        }
    }

    void DotProductKernel::batchValueAndGradient(
        const DescriptorsView& sparse_points, const double* q, double* k_out, double* grad_out_row_major
    ) const {
        const size_t M = sparse_points.getNumDescriptors();
        const size_t dim = sparse_points.getDim();
        if (M == 0) {
            return;
        }

        Eigen::Map<const EigenMatrixRow> S(
            sparse_points.rawData(), static_cast<Eigen::Index>(M), static_cast<Eigen::Index>(dim)
        );
        Eigen::Map<const EigenVector> q_vec(q, static_cast<Eigen::Index>(dim));
        Eigen::Map<EigenVector> k_vec(k_out, static_cast<Eigen::Index>(M));

        k_vec.noalias() = S * q_vec;

        Eigen::Map<EigenMatrixRow> G(
            grad_out_row_major, static_cast<Eigen::Index>(M), static_cast<Eigen::Index>(dim)
        );

        for (size_t m = 0; m < M; ++m) {
            double p_val = 0.0;
            double p_deriv = 0.0;
            evalPowAndDeriv(k_out[m], zeta, p_val, p_deriv);
            k_out[m] = prefactor * p_val;
            G.row(static_cast<Eigen::Index>(m)).noalias() = (prefactor * p_deriv) * S.row(static_cast<Eigen::Index>(m));
        }
    }

    void DotProductKernel::batchEnergyAndWeightedGrad(
        const DescriptorsView& sparse_points,
        const double* coeffs,
        const double* q,
        double& energy_out,
        double* weighted_grad_q_out
    ) const {
        const size_t M = sparse_points.getNumDescriptors();
        const size_t dim = sparse_points.getDim();
        if (M == 0) {
            energy_out = 0.0;
            std::fill_n(weighted_grad_q_out, dim, 0.0);
            return;
        }

        Eigen::Map<const EigenMatrixRow> S(
            sparse_points.rawData(), static_cast<Eigen::Index>(M), static_cast<Eigen::Index>(dim)
        );
        Eigen::Map<const EigenVector> q_vec(q, static_cast<Eigen::Index>(dim));
        Eigen::Map<EigenVector> w_out(weighted_grad_q_out, static_cast<Eigen::Index>(dim));

        EigenVector dots(static_cast<Eigen::Index>(M));
        dots.noalias() = S * q_vec;

        EigenVector alpha_scaled(static_cast<Eigen::Index>(M));
        double total_e = 0.0;
        for (size_t m = 0; m < M; ++m) {
            double p_val = 0.0;
            double p_deriv = 0.0;
            evalPowAndDeriv(dots[static_cast<Eigen::Index>(m)], zeta, p_val, p_deriv);
            const double c = coeffs[m];
            total_e += c * prefactor * p_val;
            alpha_scaled[static_cast<Eigen::Index>(m)] = c * prefactor * p_deriv;
        }
        energy_out = total_e;
        w_out.noalias() = S.transpose() * alpha_scaled;
    }

}

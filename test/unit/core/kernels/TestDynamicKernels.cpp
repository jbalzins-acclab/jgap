#include <cmath>
#include <gtest/gtest.h>
#include <numeric>
#include <vector>

#include "jgap/core/Matrix.hpp"
#include "jgap/core/atomic/descriptor/DescriptorsView.hpp"
#include "jgap/core/atomic/descriptor/DynamicDescriptors.hpp"
#include "jgap/impl/kernels/DotProductKernel.hpp"
#include "jgap/impl/kernels/DynamicDistanceKernels.hpp"

using namespace jgap;

namespace {
    void expectGradientMatchesFiniteDiff(const DynamicKernel& kernel, const std::vector<double>& s,
                                         const std::vector<double>& q, double tol = 1e-6) {
        const size_t dim = s.size();
        ASSERT_EQ(q.size(), dim);

        std::vector<double> grad(dim, 0.0);
        const double val = kernel.valueAndGradient(s.data(), q.data(), dim, grad.data());
        EXPECT_NEAR(val, kernel.value(s.data(), q.data(), dim), 1e-12);

        const double eps = 1e-6;
        for (size_t d = 0; d < dim; ++d) {
            std::vector<double> q_plus = q;
            std::vector<double> q_minus = q;
            q_plus[d] += eps;
            q_minus[d] -= eps;
            const double num_grad =
                (kernel.value(s.data(), q_plus.data(), dim) - kernel.value(s.data(), q_minus.data(), dim)) / (2.0 * eps);
            EXPECT_NEAR(grad[d], num_grad, tol) << "Gradient mismatch at dim " << d;
        }
    }
} // namespace

TEST(TestDynamicKernels, DotProductKernelValueAndGradient) {
    const std::vector<double> s = {0.5, -0.3, 0.8, 0.2};
    const std::vector<double> q = {0.4, 0.1, 0.7, -0.25};

    // Integer zetas >= 1
    for (double zeta : {1.0, 2.0, 3.0, 4.0}) {
        DotProductKernel kernel(1.5, zeta);
        const double dot = std::inner_product(s.begin(), s.end(), q.begin(), 0.0);
        const double expected = 1.5 * 1.5 * std::pow(dot, zeta);
        EXPECT_NEAR(kernel.value(s.data(), q.data(), s.size()), expected, 1e-12);
        expectGradientMatchesFiniteDiff(kernel, s, q, 1e-6);
    }

    // Fractional zeta (positive dot product)
    DotProductKernel frac_kernel(2.0, 2.5);
    expectGradientMatchesFiniteDiff(frac_kernel, {0.6, 0.4, 0.3}, {0.5, 0.5, 0.2}, 1e-6);

    // Invalid parameters throw
    EXPECT_THROW(DotProductKernel(-1.0, 2.0), std::runtime_error);
    EXPECT_THROW(DotProductKernel(1.0, 0.5), std::runtime_error);
}

TEST(TestDynamicKernels, DotProductKernelBatchAndKMM) {
    const size_t dim = 5;
    std::vector<double> sparse_raw = {
        0.9,  0.1,  0.2,  -0.1, 0.3,
        0.4,  0.8, -0.2,   0.1, 0.2,
        0.1,  0.3,  0.7,   0.4, -0.2
    };
    DynamicDescriptors sparse(std::move(sparse_raw), dim);
    const size_t M = sparse.getNumDescriptors();
    DescriptorsView view(sparse.getData().data(), M, dim);

    const std::vector<double> q = {0.6, 0.4, 0.5, 0.1, 0.2};
    const std::vector<double> coeffs = {1.2, -0.7, 0.45};

    DotProductKernel kernel(1.7, 3.0);

    // K_MM
    Matrix<RowMajor> K(M, M);
    kernel.computeK_MM(view, K);
    for (size_t i = 0; i < M; ++i) {
        for (size_t j = 0; j < M; ++j) {
            const double ref = kernel.value(view.rawData() + i * dim, view.rawData() + j * dim, dim);
            EXPECT_NEAR(K(i, j), ref, 1e-12);
        }
    }

    // batchValueAndGradient
    std::vector<double> k_out(M, 0.0);
    std::vector<double> grad_batch(M * dim, 0.0);
    kernel.batchValueAndGradient(view, q.data(), k_out.data(), grad_batch.data());

    std::vector<double> single_grad(dim, 0.0);
    for (size_t m = 0; m < M; ++m) {
        const double ref_k = kernel.valueAndGradient(view.rawData() + m * dim, q.data(), dim, single_grad.data());
        EXPECT_NEAR(k_out[m], ref_k, 1e-12);
        for (size_t d = 0; d < dim; ++d) {
            EXPECT_NEAR(grad_batch[m * dim + d], single_grad[d], 1e-12);
        }
    }

    // batchEnergyAndWeightedGrad
    double energy_out = 0.0;
    std::vector<double> wgrad_out(dim, 0.0);
    kernel.batchEnergyAndWeightedGrad(view, coeffs.data(), q.data(), energy_out, wgrad_out.data());

    double ref_energy = 0.0;
    std::vector<double> ref_wgrad(dim, 0.0);
    for (size_t m = 0; m < M; ++m) {
        ref_energy += coeffs[m] * k_out[m];
        for (size_t d = 0; d < dim; ++d) {
            ref_wgrad[d] += coeffs[m] * grad_batch[m * dim + d];
        }
    }
    EXPECT_NEAR(energy_out, ref_energy, 1e-12);
    for (size_t d = 0; d < dim; ++d) {
        EXPECT_NEAR(wgrad_out[d], ref_wgrad[d], 1e-12);
    }
}

TEST(TestDynamicKernels, DynamicDistanceKernelsWithAndWithoutCutoffDim) {
    const std::vector<double> ls = {1.2, 0.8, 1.5};
    const std::vector<double> s_no = {0.3, -0.4, 0.5};
    const std::vector<double> q_no = {0.5, -0.1, 0.2};

    const std::vector<double> s_cut = {0.3, -0.4, 0.5, 0.85};
    const std::vector<double> q_cut = {0.5, -0.1, 0.2, 0.6};

    {
        DynamicSquaredExpKernel se0(2.1, ls, 0);
        expectGradientMatchesFiniteDiff(se0, s_no, q_no);
        DynamicSquaredExpKernel se1(2.1, ls, 1);
        expectGradientMatchesFiniteDiff(se1, s_cut, q_cut);
    }
    {
        DynamicCauchyKernel c0(1.9, ls, 0);
        expectGradientMatchesFiniteDiff(c0, s_no, q_no);
        DynamicCauchyKernel c1(1.9, ls, 1);
        expectGradientMatchesFiniteDiff(c1, s_cut, q_cut);
    }
    {
        DynamicWendlandKernel w0(1.4, ls, 0);
        expectGradientMatchesFiniteDiff(w0, s_no, q_no);
        DynamicWendlandKernel w1(1.4, ls, 1);
        expectGradientMatchesFiniteDiff(w1, s_cut, q_cut);

        // Beyond scaled radius 1.0 -> strictly zero value and zero gradient
        const std::vector<double> q_far = {5.0, 5.0, 5.0};
        std::vector<double> g_far(3, 123.0);
        EXPECT_DOUBLE_EQ(w0.value(s_no.data(), q_far.data(), 3), 0.0);
        EXPECT_DOUBLE_EQ(w0.valueAndGradient(s_no.data(), q_far.data(), 3, g_far.data()), 0.0);
        for (double v : g_far) {
            EXPECT_DOUBLE_EQ(v, 0.0);
        }
    }
}

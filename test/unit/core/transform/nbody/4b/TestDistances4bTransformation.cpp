#include <gtest/gtest.h>
#include <cmath>
#include "jgap/impl/cutoff/CosCutoff.hpp"
#include "jgap/impl/transform/nbody/4b/Distances4bTransformation.hpp"

using namespace jgap;

namespace {
    Cluster4 buildCluster(
        const Vector3& r0,
        const Vector3& r1,
        const Vector3& r2,
        const Vector3& r3
    ) {
        return Cluster4{
            .idx0 = 0,
            .idx1 = 1,
            .idx2 = 2,
            .idx3 = 3,
            .separation01 = Separation(r0, r1),
            .separation02 = Separation(r0, r2),
            .separation03 = Separation(r0, r3),
            .separation12 = Separation(r1, r2),
            .separation13 = Separation(r1, r3),
            .separation23 = Separation(r2, r3),
        };
    }
}

TEST(TestDistances4bTransformation, PropertiesAndClone) {
    auto cutoff = ValuePtr<CutoffFunction>(CosCutoff(5.0, 1.0));
    Distances4bTransformation trans(cutoff);

    EXPECT_TRUE(trans.isRotationallyInvariant());
    EXPECT_FALSE(trans.isSwapInvariant(1, 2));
    EXPECT_DOUBLE_EQ(trans.getCutoffs().forDim(4), 5.0);

    std::unique_ptr<Distances4bTransformation> cloned(trans.clone());
    EXPECT_NE(cloned, nullptr);
    EXPECT_DOUBLE_EQ(cloned->getCutoffs().forDim(4), 5.0);
}

TEST(TestDistances4bTransformation, EvaluateMatchesEvaluateAndDifferentiate) {
    auto cutoff = ValuePtr<CutoffFunction>(CosCutoff(6.0, 1.5));
    Distances4bTransformation trans(cutoff);

    Vector3 r0{ 0.0, 0.0, 0.0 };
    Vector3 r1{ 1.2, 0.3, -0.4 };
    Vector3 r2{ -0.5, 1.8, 0.7 };
    Vector3 r3{ 0.2, -0.8, 2.1 };

    Cluster4 cluster = buildCluster(r0, r1, r2, r3);

    Descriptor<7> eval = trans.evaluate(cluster);
    FourBodyDescriptor<7> diff = trans.evaluateAndDifferentiate(cluster);

    for (size_t i = 0; i < 7; ++i) {
        EXPECT_DOUBLE_EQ(eval[i], diff.value[i]);
    }
}

TEST(TestDistances4bTransformation, NumericalGradients) {
    auto cutoff = ValuePtr<CutoffFunction>(CosCutoff(6.0, 1.5));
    Distances4bTransformation trans(cutoff);

    Vector3 r0{ 0.1, -0.2, 0.3 };
    Vector3 r1{ 1.4, 0.5, -0.6 };
    Vector3 r2{ -0.7, 1.9, 0.8 };
    Vector3 r3{ 0.3, -0.9, 2.2 };

    Cluster4 cluster = buildCluster(r0, r1, r2, r3);
    FourBodyDescriptor<7> diff = trans.evaluateAndDifferentiate(cluster);

    const double eps = 1e-7;

    // Check grad_r1, grad_r2, grad_r3 via central finite differences
    for (int axis = 0; axis < 3; ++axis) {
        Vector3 delta{ 0.0, 0.0, 0.0 };
        delta[axis] = eps;

        // Atom 1
        Cluster4 c1_plus = buildCluster(r0, r1 + delta, r2, r3);
        Cluster4 c1_minus = buildCluster(r0, r1 - delta, r2, r3);
        Descriptor<7> v1_plus = trans.evaluate(c1_plus);
        Descriptor<7> v1_minus = trans.evaluate(c1_minus);

        for (size_t d = 0; d < 7; ++d) {
            double num_grad = (v1_plus[d] - v1_minus[d]) / (2.0 * eps);
            double ana_grad = diff.grad_r1[d][axis];
            EXPECT_NEAR(ana_grad, num_grad, 1e-6) << "grad_r1 mismatch at dim " << d << " axis " << axis;
        }

        // Atom 2
        Cluster4 c2_plus = buildCluster(r0, r1, r2 + delta, r3);
        Cluster4 c2_minus = buildCluster(r0, r1, r2 - delta, r3);
        Descriptor<7> v2_plus = trans.evaluate(c2_plus);
        Descriptor<7> v2_minus = trans.evaluate(c2_minus);

        for (size_t d = 0; d < 7; ++d) {
            double num_grad = (v2_plus[d] - v2_minus[d]) / (2.0 * eps);
            double ana_grad = diff.grad_r2[d][axis];
            EXPECT_NEAR(ana_grad, num_grad, 1e-6) << "grad_r2 mismatch at dim " << d << " axis " << axis;
        }

        // Atom 3
        Cluster4 c3_plus = buildCluster(r0, r1, r2, r3 + delta);
        Cluster4 c3_minus = buildCluster(r0, r1, r2, r3 - delta);
        Descriptor<7> v3_plus = trans.evaluate(c3_plus);
        Descriptor<7> v3_minus = trans.evaluate(c3_minus);

        for (size_t d = 0; d < 7; ++d) {
            double num_grad = (v3_plus[d] - v3_minus[d]) / (2.0 * eps);
            double ana_grad = diff.grad_r3[d][axis];
            EXPECT_NEAR(ana_grad, num_grad, 1e-6) << "grad_r3 mismatch at dim " << d << " axis " << axis;
        }

        // Atom 0 (translational invariance test: grad_r0 = -(grad_r1 + grad_r2 + grad_r3))
        Cluster4 c0_plus = buildCluster(r0 + delta, r1, r2, r3);
        Cluster4 c0_minus = buildCluster(r0 - delta, r1, r2, r3);
        Descriptor<7> v0_plus = trans.evaluate(c0_plus);
        Descriptor<7> v0_minus = trans.evaluate(c0_minus);

        for (size_t d = 0; d < 7; ++d) {
            double num_grad_r0 = (v0_plus[d] - v0_minus[d]) / (2.0 * eps);
            double ana_grad_r0 = -(diff.grad_r1[d][axis] + diff.grad_r2[d][axis] + diff.grad_r3[d][axis]);
            EXPECT_NEAR(ana_grad_r0, num_grad_r0, 1e-6) << "grad_r0 mismatch at dim " << d << " axis " << axis;
        }
    }
}

#include <gtest/gtest.h>
#include "jgap/core/atomic/Atoms.hpp"
#include "jgap/core/fit/gap/regularization/PerConfigTypeRegularizationRules.hpp"
#include "jgap/core/fit/gap/regularization/PerConfigTypeSigmas.hpp"
#include "jgap/core/fit/gap/regularization/ScaledRegularizationRules.hpp"
#include "jgap/core/fit/gap/regularization/SimpleRegularizationRules.hpp"

using namespace jgap;

TEST(TestScaledRegularizationRules, NoForcesDefaultScale) {
    Atoms atoms(
        {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
        {Species("Fe"), Species("Fe")}
    );

    SimpleRegularizationRules base_rules(0.001, 0.05, 0.1, 0.02);
    ScaledRegularizationRules scaled_rules(base_rules, /*f=*/0.01, /*F_min=*/0.01);

    auto base_sig = base_rules.determine(atoms);
    auto scaled_sig = scaled_rules.determine(atoms);

    // Energy and virials remain as determined by base_rules
    ASSERT_TRUE(base_sig.energy.has_value());
    ASSERT_TRUE(scaled_sig.energy.has_value());
    EXPECT_DOUBLE_EQ(*scaled_sig.energy, *base_sig.energy);

    ASSERT_TRUE(base_sig.virials.has_value());
    ASSERT_TRUE(scaled_sig.virials.has_value());
    EXPECT_DOUBLE_EQ(scaled_sig.virials->xx, base_sig.virials->xx);

    // With no forces on atoms, fallback force sigma is f * F_min = 0.01 * 0.01 = 0.0001
    ASSERT_TRUE(scaled_sig.forces.has_value());
    EXPECT_DOUBLE_EQ((*scaled_sig.forces)[0].x, 0.0001);
}

TEST(TestScaledRegularizationRules, ScalesPerAtomWithForceMagnitude) {
    Atoms atoms(
        {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {2.0, 0.0, 0.0}},
        {Species("Fe"), Species("Fe"), Species("Fe")}
    );
    // Forces: atom 0 -> (3, 4, 0) magnitude 5.0; atom 1 -> (1, 0, 0) magnitude 1.0; atom 2 -> (0, 0, 0) magnitude 0.0
    atoms.setForces({{3.0, 4.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}});

    SimpleRegularizationRules base_rules(0.002, 0.05, 0.1, 0.02);
    const double f = 0.01;
    const double F_min = 0.01;
    // Per DOI: 10.1063/5.0013826:
    // atom 0: |F| = 5.0 > F_min => sigma_F = 0.01 * 5.0 = 0.05
    // atom 1: |F| = 1.0 > F_min => sigma_F = 0.01 * 1.0 = 0.01
    // atom 2: |F| = 0.0 <= F_min => sigma_F = 0.01 * 0.01 = 0.0001
    ScaledRegularizationRules scaled_rules(base_rules, f, F_min);

    auto scaled_sig = scaled_rules.determine(atoms);

    ASSERT_TRUE(scaled_sig.forces.has_value());
    EXPECT_NEAR((*scaled_sig.forces)[0].x, 0.05, 1e-12);
    EXPECT_NEAR((*scaled_sig.forces)[0].y, 0.05, 1e-12);
    EXPECT_NEAR((*scaled_sig.forces)[0].z, 0.05, 1e-12);

    EXPECT_NEAR((*scaled_sig.forces)[1].x, 0.01, 1e-12);
    EXPECT_NEAR((*scaled_sig.forces)[1].y, 0.01, 1e-12);
    EXPECT_NEAR((*scaled_sig.forces)[1].z, 0.01, 1e-12);

    EXPECT_NEAR((*scaled_sig.forces)[2].x, 0.0001, 1e-12);
    EXPECT_NEAR((*scaled_sig.forces)[2].y, 0.0001, 1e-12);
    EXPECT_NEAR((*scaled_sig.forces)[2].z, 0.0001, 1e-12);

    const double expected_rms = std::sqrt((25.0 + 1.0 + 0.0) / 3.0);
    const double expected_scale = expected_rms / F_min;
    ASSERT_TRUE(scaled_sig.energy.has_value());
    EXPECT_NEAR(*scaled_sig.energy, 0.002 * expected_scale, 1e-12);
    ASSERT_TRUE(scaled_sig.virials.has_value());
    EXPECT_NEAR(scaled_sig.virials->xx, 0.1 * expected_scale, 1e-12);
    EXPECT_NEAR(scaled_sig.virials->xy, 0.02 * expected_scale, 1e-12);
}

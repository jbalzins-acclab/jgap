#include <gtest/gtest.h>

#include "jgap/core/atomic/species/composition/Species3AtomicSorted.hpp"
#include "jgap/core/atomic/species/composition/Species4AtomicSorted.hpp"
#include "jgap/impl/cutoff/CosCutoff.hpp"
#include "jgap/impl/kernels/CauchyKernel.hpp"
#include "jgap/impl/kernels/SquaredExpKernel.hpp"
#include "jgap/impl/kernels/WendlandKernel.hpp"
#include "jgap/core/potentials/gap/component/ManyBodyGapComponent.hpp"
#include "jgap/core/potentials/gap/component/ThreeBodyGapComponent.hpp"
#include "jgap/core/potentials/gap/component/TwoBodyGapComponent.hpp"
#include "jgap/core/potentials/gap/component/FourBodyGapComponent.hpp"
#include "jgap/impl/transform/manybody/TwoBodySum.hpp"
#include "jgap/impl/transform/nbody/2b/PairDistanceTransformation.hpp"
#include "jgap/impl/transform/nbody/2b/eam/PolycutoffPairFunction.hpp"
#include "jgap/impl/transform/nbody/3b/Angle3bTransformation.hpp"
#include "jgap/impl/transform/nbody/4b/Distances4bTransformation.hpp"
#include "jgap/serialization/SerializationRegistry.hpp"

#include <algorithm>

using namespace jgap;

namespace {
    std::string tmpFile(const std::string& name) { return testing::TempDir() + "/" + name; }

    template<typename Obj>
    ValuePtr<GapComponent> roundTrip(const Obj& component, const std::string& file) {
        SerializationRegistry<GapComponent>::serialize(ValuePtr<GapComponent>(component), file);
        return SerializationRegistry<GapComponent>::deserialize(file);
    }

    void expectCoeffsEq(const std::vector<double>& a, const std::vector<double>& b) {
        ASSERT_EQ(a.size(), b.size());
        for (size_t i = 0; i < a.size(); ++i) {
            EXPECT_DOUBLE_EQ(a[i], b[i]);
        }
    }
}

TEST(TestComponentSerialization, NBodyTwoBody) {
    std::vector<Descriptor<2>> sparse_points = {Descriptor<2>{{2.0, 1.0}}, Descriptor<2>{{2.5, 0.5}}};
    std::vector<double> coefficients = {0.5, -0.3};

    auto transform_ptr = ValuePtr<TwoBodyTransformation<2>>(PairDistanceTransformation(CosCutoff(5.0, 1.0)));
    TwoBodyGapComponent<2, SquaredExpKernel<1, 1>> component(
        Species2Sorted(Species("Fe"), Species("Fe")), transform_ptr, SquaredExpKernel<1, 1>(10.0, {1.3}), sparse_points,
        coefficients
    );

    auto rt = roundTrip(component, tmpFile("nbody_2b.h5"));
    auto restored = rt.as<TwoBodyGapComponent<2, SquaredExpKernel<1, 1>>>();
    ASSERT_NE(restored, nullptr);

    EXPECT_DOUBLE_EQ(restored->getKernel().getEnergyScale(), 10.0);
    EXPECT_DOUBLE_EQ(restored->getKernel().getLengthScales()[0], 1.3);
    expectCoeffsEq(restored->getCoefficients(), coefficients);

    ASSERT_EQ(restored->getSparsePoints().size(), sparse_points.size());
    for (size_t i = 0; i < sparse_points.size(); ++i) {
        EXPECT_DOUBLE_EQ(restored->getSparsePoints()[i][0], sparse_points[i][0]);
        EXPECT_DOUBLE_EQ(restored->getSparsePoints()[i][1], sparse_points[i][1]);
    }
}

TEST(TestComponentSerialization, ManyBodyEam) {
    TwoBodySum<1> aggregator("Fe");
    aggregator.extend(
        Species2Atomic("Fe|Ni"), ValuePtr<TwoBodyTransformation<1>>(PolycutoffPairFunction(4.0, 1.0, 2.0))
    );

    std::vector<Descriptor<1>> sparse_points = {Descriptor<1>{{1.5}}};
    std::vector<double> coefficients = {0.42};

    ManyBodyGapComponent<1, SquaredExpKernel<1, 0>> component(
        aggregator, SquaredExpKernel<1, 0>(1.0, {1.0}), sparse_points, coefficients
    );

    auto rt = roundTrip(component, tmpFile("manybody_eam.h5"));
    auto restored = rt.as<ManyBodyGapComponent<1, SquaredExpKernel<1, 0>>>();
    ASSERT_NE(restored, nullptr);

    EXPECT_DOUBLE_EQ(restored->getKernel().getEnergyScale(), 1.0);
    expectCoeffsEq(restored->getCoefficients(), coefficients);
    ASSERT_EQ(restored->getSparsePoints().size(), sparse_points.size());
    EXPECT_DOUBLE_EQ(restored->getSparsePoints()[0][0], 1.5);

    auto restored_aggregator = restored->getAggregator().as<TwoBodySum<1>>();
    ASSERT_NE(restored_aggregator, nullptr);
    EXPECT_EQ(restored_aggregator->getCentralSpecies().symbol(), "Fe");
}

TEST(TestComponentSerialization, ThreeBody) {
    std::vector<Descriptor<4>> sparse_points = {
        Descriptor<4>{{6.0, 0.0, 3.0, 1.0}}, Descriptor<4>{{5.0, 0.5, 2.5, 0.8}}
    };
    std::vector<double> coefficients = {0.15, -0.25};

    auto transform_ptr = ValuePtr<ThreeBodyTransformation<4>>(Angle3bTransformation(CosCutoff(6.0, 1.0)));
    ThreeBodyGapComponent<4, SquaredExpKernel<3, 1>> component(
        Species3AtomicSorted("Fe|Fe,Ni"), transform_ptr, SquaredExpKernel<3, 1>(5.0, {1.0, 1.5, 2.0}), sparse_points,
        coefficients
    );

    auto rt = roundTrip(component, tmpFile("three_body.h5"));
    auto restored = rt.as<ThreeBodyGapComponent<4, SquaredExpKernel<3, 1>>>();
    ASSERT_NE(restored, nullptr);

    EXPECT_DOUBLE_EQ(restored->getKernel().getEnergyScale(), 5.0);
    EXPECT_DOUBLE_EQ(restored->getKernel().getLengthScales()[0], 1.0);
    EXPECT_DOUBLE_EQ(restored->getKernel().getLengthScales()[1], 1.5);
    EXPECT_DOUBLE_EQ(restored->getKernel().getLengthScales()[2], 2.0);
    expectCoeffsEq(restored->getCoefficients(), coefficients);

    ASSERT_EQ(restored->getSparsePoints().size(), sparse_points.size());
    for (size_t i = 0; i < sparse_points.size(); ++i) {
        for (size_t d = 0; d < 4; ++d) {
            EXPECT_DOUBLE_EQ(restored->getSparsePoints()[i][d], sparse_points[i][d]);
        }
    }
}

TEST(TestComponentSerialization, NBodyTwoBodyWendland) {
    std::vector<Descriptor<2>> sparse_points = {Descriptor<2>{{2.0, 1.0}}, Descriptor<2>{{2.5, 0.5}}};
    std::vector<double> coefficients = {0.7, -0.4};

    auto transform_ptr = ValuePtr<TwoBodyTransformation<2>>(PairDistanceTransformation(CosCutoff(5.0, 1.0)));
    TwoBodyGapComponent<2, WendlandKernel<1, 1>> component(
        Species2Sorted(Species("Fe"), Species("Ni")), transform_ptr, WendlandKernel<1, 1>(12.0, {1.5}), sparse_points,
        coefficients
    );

    auto rt = roundTrip(component, tmpFile("nbody_2b_wendland.h5"));
    auto restored = rt.as<TwoBodyGapComponent<2, WendlandKernel<1, 1>>>();
    ASSERT_NE(restored, nullptr);

    EXPECT_NEAR(restored->getKernel().getEnergyScale(), 12.0, 1e-9);
    EXPECT_NEAR(restored->getKernel().getLengthScales()[0], 1.5, 1e-9);
    expectCoeffsEq(restored->getCoefficients(), coefficients);
}

TEST(TestComponentSerialization, NBodyTwoBodyCauchy) {
    std::vector<Descriptor<2>> sparse_points = {Descriptor<2>{{2.0, 1.0}}};
    std::vector<double> coefficients = {0.8};

    auto transform_ptr = ValuePtr<TwoBodyTransformation<2>>(PairDistanceTransformation(CosCutoff(5.0, 1.0)));
    TwoBodyGapComponent<2, CauchyKernel<1, 1>> component(
        Species2Sorted(Species("Fe"), Species("Cu")), transform_ptr, CauchyKernel<1, 1>(8.0, {2.0}), sparse_points,
        coefficients
    );

    auto rt = roundTrip(component, tmpFile("nbody_2b_cauchy.h5"));
    auto restored = rt.as<TwoBodyGapComponent<2, CauchyKernel<1, 1>>>();
    ASSERT_NE(restored, nullptr);

    EXPECT_NEAR(restored->getKernel().getEnergyScale(), 8.0, 1e-9);
    EXPECT_NEAR(restored->getKernel().getLengthScales()[0], 2.0, 1e-9);
    expectCoeffsEq(restored->getCoefficients(), coefficients);
}

TEST(TestComponentSerialization, NBodyFourBody) {
    std::vector<Descriptor<7>> sparse_points = {
        Descriptor<7>{{2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 0.5}},
        Descriptor<7>{{2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 0.3}}
    };
    std::vector<double> coefficients = {0.6, -0.2};

    auto transform_ptr = ValuePtr<FourBodyTransformation<7>>(Distances4bTransformation(CosCutoff(3.2, 0.5)));
    FourBodyGapComponent<7, SquaredExpKernel<6, 1>> component(
        Species4AtomicSorted("Ni|Ni,Ni,Ni"), transform_ptr,
        SquaredExpKernel<6, 1>(1.0, {1.0, 1.0, 1.0, 1.0, 1.0, 1.0}),
        sparse_points, coefficients
    );

    auto rt = roundTrip(component, tmpFile("four_body.h5"));
    auto restored = rt.as<FourBodyGapComponent<7, SquaredExpKernel<6, 1>>>();
    ASSERT_NE(restored, nullptr);

    EXPECT_DOUBLE_EQ(restored->getKernel().getEnergyScale(), 1.0);
    for (size_t d = 0; d < 6; ++d) {
        EXPECT_DOUBLE_EQ(restored->getKernel().getLengthScales()[d], 1.0);
    }
    expectCoeffsEq(restored->getCoefficients(), coefficients);

    ASSERT_EQ(restored->getSparsePoints().size(), sparse_points.size());
    for (size_t i = 0; i < sparse_points.size(); ++i) {
        for (size_t d = 0; d < 7; ++d) {
            EXPECT_DOUBLE_EQ(restored->getSparsePoints()[i][d], sparse_points[i][d]);
        }
    }
}

TEST(TestComponentSerialization, DeserializationOrderInvariance) {
    // Verifies that deserialization is invariant to the registration order of
    // serializers in SerializationRegistry (which can vary across OSes/linkers).
    std::vector<Descriptor<2>> sparse_points = {Descriptor<2>{{2.0, 1.0}}};
    std::vector<double> coefficients = {0.5};

    auto transform_ptr = ValuePtr<TwoBodyTransformation<2>>(PairDistanceTransformation(CosCutoff(5.0, 1.0)));
    TwoBodyGapComponent<2, SquaredExpKernel<1, 1>> sq_comp(
        Species2Sorted(Species("Fe"), Species("Fe")), transform_ptr, SquaredExpKernel<1, 1>(10.0, {1.3}), sparse_points,
        coefficients
    );
    TwoBodyGapComponent<2, WendlandKernel<1, 1>> wend_comp(
        Species2Sorted(Species("Fe"), Species("Fe")), transform_ptr, WendlandKernel<1, 1>(10.0, {1.3}), sparse_points,
        coefficients
    );

    SerializationRegistry<GapComponent>::serialize(ValuePtr<GapComponent>(sq_comp), tmpFile("order_test_sq.h5"));
    SerializationRegistry<GapComponent>::serialize(ValuePtr<GapComponent>(wend_comp), tmpFile("order_test_wend.h5"));

    auto& registry = SerializationRegistry<GapComponent>::getRegistry();

    // 1. Deserialization with registry in original order
    auto d1 = SerializationRegistry<GapComponent>::deserialize(tmpFile("order_test_sq.h5"));
    auto* r1 = d1.as<TwoBodyGapComponent<2, SquaredExpKernel<1, 1>>>();
    EXPECT_NE(r1, nullptr);
    auto d2 = SerializationRegistry<GapComponent>::deserialize(tmpFile("order_test_wend.h5"));
    auto* r2 = d2.as<TwoBodyGapComponent<2, WendlandKernel<1, 1>>>();
    EXPECT_NE(r2, nullptr);

    // 2. Reverse registry order (putting Wendland before SquaredExp or vice versa)
    std::reverse(registry.begin(), registry.end());

    auto d3 = SerializationRegistry<GapComponent>::deserialize(tmpFile("order_test_sq.h5"));
    auto* r3 = d3.as<TwoBodyGapComponent<2, SquaredExpKernel<1, 1>>>();
    EXPECT_NE(r3, nullptr);
    auto d4 = SerializationRegistry<GapComponent>::deserialize(tmpFile("order_test_wend.h5"));
    auto* r4 = d4.as<TwoBodyGapComponent<2, WendlandKernel<1, 1>>>();
    EXPECT_NE(r4, nullptr);

    // 3. Restore original order
    std::reverse(registry.begin(), registry.end());
}

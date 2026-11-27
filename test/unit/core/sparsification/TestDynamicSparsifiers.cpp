#include <cmath>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <vector>

#include "jgap/core/atomic/descriptor/DynamicDescriptors.hpp"
#include "jgap/core/sparsification/DynamicFromFileSparsifier.hpp"
#include "jgap/impl/sparsification/CurSparsifier.hpp"
#include "jgap/impl/sparsification/FpsSparsifier.hpp"
#include "jgap/impl/sparsification/RandomSparsifier.hpp"

using namespace jgap;

namespace {
    DynamicDescriptors makeLowRankDescriptors(size_t n_pts, size_t dim) {
        std::vector<double> raw(n_pts * dim, 0.0);
        for (size_t i = 0; i < n_pts; ++i) {
            const double t = static_cast<double>(i) / static_cast<double>(n_pts);
            for (size_t d = 0; d < dim; ++d) {
                raw[i * dim + d] = std::sin((d % 3 + 1) * t + 0.1 * static_cast<double>(d))
                                 + 0.05 * std::cos(static_cast<double>(i + d));
            }
        }
        return DynamicDescriptors(std::move(raw), dim);
    }

    void expectAllRowsExistInSource(const DynamicDescriptors& selected, const DynamicDescriptors& source) {
        ASSERT_EQ(selected.getDim(), source.getDim());
        const size_t dim = source.getDim();
        for (size_t i = 0; i < selected.getNumDescriptors(); ++i) {
            bool found = false;
            for (size_t j = 0; j < source.getNumDescriptors(); ++j) {
                double max_diff = 0.0;
                for (size_t d = 0; d < dim; ++d) {
                    max_diff = std::max(max_diff, std::abs(selected(i, d) - source(j, d)));
                }
                if (max_diff < 1e-14) {
                    found = true;
                    break;
                }
            }
            EXPECT_TRUE(found) << "Selected sparse point " << i << " did not come from input pool";
        }
    }
} // namespace

TEST(TestDynamicSparsifiers, CurDeterministicAndProbabilistic) {
    DynamicDescriptors pool = makeLowRankDescriptors(30, 12);

    // Deterministic (n_iter == 0)
    CurSparsifier cur_det(42, 8, 4, 0);
    DynamicDescriptors s_det1 = cur_det.selectSparsePoints(pool);
    DynamicDescriptors s_det2 = cur_det.selectSparsePoints(pool);
    EXPECT_EQ(s_det1.getNumDescriptors(), 8);
    EXPECT_EQ(s_det1.getDim(), 12);
    expectAllRowsExistInSource(s_det1, pool);
    for (size_t i = 0; i < 8 * 12; ++i) {
        EXPECT_DOUBLE_EQ(s_det1.getData()[i], s_det2.getData()[i]);
    }

    // Probabilistic (n_iter > 0), reproducible with same seed
    CurSparsifier cur_prob1(7, 8, std::nullopt, 5);
    CurSparsifier cur_prob2(7, 8, std::nullopt, 5);
    DynamicDescriptors s_p1 = cur_prob1.selectSparsePoints(pool);
    DynamicDescriptors s_p2 = cur_prob2.selectSparsePoints(pool);
    EXPECT_EQ(s_p1.getNumDescriptors(), 8);
    expectAllRowsExistInSource(s_p1, pool);
    for (size_t i = 0; i < 8 * 12; ++i) {
        EXPECT_DOUBLE_EQ(s_p1.getData()[i], s_p2.getData()[i]);
    }

    // Requesting >= pool size returns all points
    CurSparsifier cur_all(42, 50, std::nullopt, 0);
    EXPECT_EQ(cur_all.selectSparsePoints(pool).getNumDescriptors(), 30);
}

TEST(TestDynamicSparsifiers, FpsSparsifierSelectsSpreadPoints) {
    // 2D points along a square + cluster near origin
    std::vector<double> raw = {
        0.0, 0.0,
        0.01, 0.01,
        10.0, 0.0,
        0.0, 10.0,
        10.0, 10.0
    };
    DynamicDescriptors pool(std::move(raw), 2);
    FpsSparsifier fps(0, 4);
    DynamicDescriptors out = fps.selectSparsePoints(pool);
    EXPECT_EQ(out.getNumDescriptors(), 4);
    expectAllRowsExistInSource(out, pool);

    // Ensure the tight duplicate (0.01, 0.01) is skipped in favor of the 4 corners (0,0), (10,10), (10,0), (0,10)
    double min_pairwise_dist = 1e9;
    for (size_t i = 0; i < 4; ++i) {
        for (size_t j = i + 1; j < 4; ++j) {
            const double dx = out(i, 0) - out(j, 0);
            const double dy = out(i, 1) - out(j, 1);
            min_pairwise_dist = std::min(min_pairwise_dist, std::hypot(dx, dy));
        }
    }
    EXPECT_GT(min_pairwise_dist, 9.0);
}

TEST(TestDynamicSparsifiers, RandomSparsifierReproducible) {
    DynamicDescriptors pool = makeLowRankDescriptors(25, 6);
    RandomSparsifier r1(123, 7);
    RandomSparsifier r2(123, 7);
    DynamicDescriptors out1 = r1.selectSparsePoints(pool);
    DynamicDescriptors out2 = r2.selectSparsePoints(pool);
    EXPECT_EQ(out1.getNumDescriptors(), 7);
    expectAllRowsExistInSource(out1, pool);
    for (size_t i = 0; i < 7 * 6; ++i) {
        EXPECT_DOUBLE_EQ(out1.getData()[i], out2.getData()[i]);
    }
}

TEST(TestDynamicSparsifiers, DynamicFromFileSparsifier) {
    const std::string path = testing::TempDir() + "/sparse_dynamic_test.dat";
    {
        std::ofstream os(path);
        os << "1.0 2.0 3.0\n4.0 5.0 6.0\n";
    }
    DynamicDescriptors pool(std::vector<double>(3, 0.0), 3);
    DynamicFromFileSparsifier loader(path);
    DynamicDescriptors loaded = loader.selectSparsePoints(pool);
    EXPECT_EQ(loaded.getNumDescriptors(), 2);
    EXPECT_EQ(loaded.getDim(), 3);
    EXPECT_DOUBLE_EQ(loaded(0, 0), 1.0);
    EXPECT_DOUBLE_EQ(loaded(1, 2), 6.0);

    // Malformed row count throws
    const std::string bad_path = testing::TempDir() + "/sparse_dynamic_bad.dat";
    {
        std::ofstream os(bad_path);
        os << "1.0 2.0 3.0 4.0\n";
    }
    EXPECT_THROW(DynamicFromFileSparsifier::loadFromFile(bad_path, 3), std::runtime_error);
}

#include <cmath>
#include <gtest/gtest.h>
#include <vector>

#include "jgap/core/atomic/Atoms.hpp"
#include "jgap/core/atomic/geometry/Lattice.hpp"
#include "jgap/core/atomic/neighbours/NeighbourLists.hpp"
#include "jgap/core/fit/gap/regularization/Regularization.hpp"
#include "jgap/core/potentials/gap/GapPotential.hpp"
#include "jgap/core/potentials/gap/component/DynamicGapComponent.hpp"
#include "jgap/core/tabulation/TabulationData.hpp"
#include "jgap/impl/fit/gap/ElementIncrementalQRGapFit.hpp"
#include "jgap/impl/fit/gap/QRGapFit.hpp"
#include "jgap/impl/kernels/DotProductKernel.hpp"
#include "jgap/impl/sparsification/CurSparsifier.hpp"
#include "jgap/impl/sparsification/FpsSparsifier.hpp"
#include "jgap/impl/transform/manybody/SoapDescriptor.hpp"

using namespace jgap;

namespace {
    Atoms makeCluster(const std::vector<Vector3>& pos, const std::vector<Species>& spec,
                      const Lattice& lat, double fake_energy) {
        Atoms a(pos, spec, lat, {true, true, true});
        a.setEnergy(fake_energy);
        std::vector<Vector3> forces(pos.size(), {0.01, -0.02, 0.015});
        a.setForces(forces);
        return a;
    }

    std::vector<Atoms> makeMultiElementDataset() {
        const Lattice lat{{4.6, 0.0, 0.0}, {0.0, 4.6, 0.0}, {0.0, 0.0, 4.6}};
        const Species fe("Fe");
        const Species ni("Ni");
        return {
            makeCluster({{0.0, 0.0, 0.0}, {2.3, 2.3, 2.3}}, {fe, fe}, lat, -8.4),
            makeCluster({{0.1, 0.0, 0.0}, {2.3, 2.25, 2.35}}, {fe, fe}, lat, -8.2),
            makeCluster({{0.0, 0.0, 0.0}, {2.3, 2.3, 2.3}}, {ni, ni}, lat, -7.6),
            makeCluster({{0.0, 0.1, 0.0}, {2.28, 2.35, 2.3}}, {ni, ni}, lat, -7.4),
            makeCluster({{0.0, 0.0, 0.0}, {2.3, 2.3, 2.3}}, {fe, ni}, lat, -8.1),
            makeCluster({{0.05, -0.05, 0.0}, {2.32, 2.28, 2.31}}, {ni, fe}, lat, -8.05)
        };
    }
} // namespace

TEST(TestDynamicGapComponent, FastEnergyMatchesCovariateReduceAndFiniteDifferences) {
    const auto data = makeMultiElementDataset();

    SoapParams sp;
    sp.cutoff = 4.0;
    sp.cutoff_transition_width = 0.5;
    sp.n_max = 3;
    sp.l_max = 2;
    sp.atom_sigma = 0.5;
    sp.radial_basis = SoapRadialBasis::GTO;
    sp.central_species = {Species("Fe")};
    sp.neighbour_species = {Species("Fe"), Species("Ni")};

    ValuePtr<DynamicDescriptorGenerator> desc{SoapDescriptor(sp)};
    ValuePtr<DynamicKernel> kernel{DotProductKernel(1.2, 4.0)};

    FpsSparsifier fps(42, 4);
    DynamicGapComponent comp(desc, kernel, fps, data);
    ASSERT_EQ(comp.nSparsePoints(), 4);

    const std::vector<double> coeffs = {0.4, -0.25, 0.8, -0.15};
    comp.setCoefficients(coeffs);

    // K_MM positive semi-definite & symmetric
    const auto K = comp.K_MM();
    ASSERT_EQ(K.nRows(), 4);
    ASSERT_EQ(K.nColumns(), 4);
    for (size_t i = 0; i < 4; ++i) {
        EXPECT_GT(K(i, i), 0.0);
        for (size_t j = 0; j < 4; ++j) {
            EXPECT_NEAR(K(i, j), K(j, i), 1e-12);
        }
    }

    // Compare fast energy() path with covariate() + reduce()
    const Atoms& probe = data[4];
    NeighbourLists nl(probe, comp.getCutoffs().maxOverall());
    const AtomicQuantity e_fast = comp.energy(nl);
    const auto cov = comp.covariate(nl);
    ASSERT_TRUE(cov.has_value());
    const AtomicQuantity e_cov = cov->reduce(coeffs);

    EXPECT_NEAR(e_fast.value, e_cov.value, 1e-12);
    ASSERT_EQ(e_fast.forces.size(), probe.nAtoms());
    for (size_t a = 0; a < probe.nAtoms(); ++a) {
        EXPECT_NEAR(e_fast.forces[a].x, e_cov.forces[a].x, 1e-12);
        EXPECT_NEAR(e_fast.forces[a].y, e_cov.forces[a].y, 1e-12);
        EXPECT_NEAR(e_fast.forces[a].z, e_cov.forces[a].z, 1e-12);
    }
    EXPECT_NEAR(e_fast.virials.xx, e_cov.virials.xx, 1e-12);
    EXPECT_NEAR(e_fast.virials.xy, e_cov.virials.xy, 1e-12);
    EXPECT_NEAR(e_fast.virials.xz, e_cov.virials.xz, 1e-12);
    EXPECT_NEAR(e_fast.virials.yy, e_cov.virials.yy, 1e-12);
    EXPECT_NEAR(e_fast.virials.yz, e_cov.virials.yz, 1e-12);
    EXPECT_NEAR(e_fast.virials.zz, e_cov.virials.zz, 1e-12);

    // Finite-difference check on GapPotential forces & virials
    GapPotential pot;
    pot.addComponent(ValuePtr<GapComponent>(comp));
    const auto pred = pot.calculateEnergy(probe);
    const double eps = 1e-6;
    for (size_t a = 0; a < probe.nAtoms(); ++a) {
        for (size_t axis = 0; axis < 3; ++axis) {
            Atoms ap = probe;
            Atoms am = probe;
            ap.getPositions()[a][axis] += eps;
            am.getPositions()[a][axis] -= eps;
            const double num_f = -(pot.calculateEnergy(ap).value - pot.calculateEnergy(am).value) / (2.0 * eps);
            EXPECT_NEAR(pred.forces[a][axis], num_f, 1e-6);
        }
    }

    // tabulate() explicitly throws unsupported
    TabulationParams tp;
    tp.max_cutoffs = comp.getCutoffs();
    TabulationData tables(tp);
    EXPECT_THROW(comp.tabulate(tables), std::runtime_error);
}

TEST(TestDynamicGapComponent, ElementIncrementalQREqualsFullQR) {
    const auto data = makeMultiElementDataset();
    const std::vector<Species> all_sp = {Species("Fe"), Species("Ni")};

    auto makeComp = [&](const Species& central) {
        SoapParams sp;
        sp.cutoff = 4.0;
        sp.cutoff_transition_width = 0.5;
        sp.n_max = 3;
        sp.l_max = 2;
        sp.atom_sigma = 0.5;
        sp.radial_basis = SoapRadialBasis::EquispacedGauss;
        sp.central_species = {central};
        sp.neighbour_species = all_sp;

        ValuePtr<DynamicDescriptorGenerator> desc{SoapDescriptor(sp)};
        ValuePtr<DynamicKernel> kernel{DotProductKernel(1.0, 2.0)};
        CurSparsifier cur(42, 4, std::nullopt, 0);
        return ValuePtr<GapComponent>(DynamicGapComponent(desc, kernel, cur, data));
    };

    GapPotential pot_full;
    pot_full.addComponent(makeComp(Species("Fe")));
    pot_full.addComponent(makeComp(Species("Ni")));
    GapPotential pot_inc = pot_full;

    std::vector<Regularization> regs(data.size());
    for (size_t i = 0; i < data.size(); ++i) {
        regs[i].energy = 0.01;
        regs[i].forces = std::vector<Vector3>(data[i].nAtoms(), {0.1, 0.1, 0.1});
    }

    QRGapFit full_qr(1e-6);
    full_qr.fit(pot_full, data, regs);

    ElementIncrementalQRGapFit inc_qr(1e-6, 1.0);
    inc_qr.fit(pot_inc, data, regs);

    for (const auto& frame : data) {
        EXPECT_NEAR(pot_full.calculateEnergy(frame).value, pot_inc.calculateEnergy(frame).value, 1e-6);
    }
}

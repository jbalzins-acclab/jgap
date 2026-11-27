#include <cmath>
#include <gtest/gtest.h>
#include <vector>

#include "jgap/core/atomic/Atoms.hpp"
#include "jgap/core/atomic/energy/Virials.hpp"
#include "jgap/core/atomic/geometry/Lattice.hpp"
#include "jgap/core/atomic/neighbours/NeighbourLists.hpp"
#include "jgap/impl/transform/manybody/SoapDescriptor.hpp"

using namespace jgap;

namespace {
    Atoms makeFromScaled(
        const Lattice& lat,
        const std::vector<Vector3>& scaled_pos,
        const std::vector<int>& atomic_numbers,
        bool pbc = false
    ) {
        std::vector<Vector3> cart;
        cart.reserve(scaled_pos.size());
        std::vector<Species> specs;
        specs.reserve(atomic_numbers.size());
        for (size_t i = 0; i < scaled_pos.size(); ++i) {
            const Vector3& s = scaled_pos[i];
            cart.push_back(lat.a * s.x + lat.b * s.y + lat.c * s.z);
            specs.push_back(Species::fromAtomicNumber(static_cast<size_t>(atomic_numbers[i])));
        }
        return Atoms(cart, specs, lat, {pbc, pbc, pbc});
    }

    // Dataset `mono_3` from QUIP tests/test_SOAP.py (pbc=false in ASE default)
    std::vector<Atoms> makeQuipMono3(bool pbc = false) {
        Lattice lat0{
            {3.7804574864992735, 0.6403753687764577, 0.06556849361402822},
            {0.467610144212817, 5.856308497134963, 0.5393972906163427},
            {0.1079500911769212, 0.4621354535312472, 7.714439709469615}
        };
        Atoms a0 = makeFromScaled(lat0, {
            {0.7378151104962647, 0.05620457452483585, 0.9350680241759733},
            {0.020110292391504636, 0.7424420259364064, 0.00978213247240678},
            {0.9703792428315547, 0.3795969541230244, 0.915752525406077},
            {0.46758128804998556, 0.5185019454280103, 0.34666952214277347},
            {0.21097003378217005, 0.6272781261534615, 0.5628044828510753}
        }, {6, 6, 6, 6, 6}, pbc);

        Lattice lat1{
            {4.450031624880567, 0.44191565330149124, 0.2926819547583543},
            {0.6459309497491833, 7.267216668605509, 0.3690387771710094},
            {0.1609005330846019, 0.7124139189445902, 9.451086529465591}
        };
        Atoms a1 = makeFromScaled(lat1, {
            {0.32210944380314066, 0.1680898299705127, 0.4725754777692006},
            {0.15505261694269568, 0.8787718738799598, 0.4541108209136845},
            {0.2106943609868661, 0.12940703304200218, 0.40414273086642727},
            {0.18405190100266178, 0.0908581972642355, 0.2271246754887397},
            {0.21279351593456897, 0.8672601121928283, 0.48341958734757295},
            {0.1599065485309451, 0.9062662645188113, 0.2907088519892115},
            {0.6561420976591963, 0.650844357907304, 0.1674709288240801},
            {0.14242953896980537, 0.6045824148409813, 0.9945622169985299},
            {0.47403863943072444, 0.3449864890870252, 0.02899651119372415}
        }, {6, 6, 6, 6, 6, 6, 6, 6, 6}, pbc);

        return {a0, a1};
    }

    // Dataset `quad_3` from QUIP tests/test_SOAP.py (pbc=false in ASE default)
    std::vector<Atoms> makeQuipQuad3(bool pbc = false) {
        Lattice lat0{
            {4.055942622188628, 0.13207233700302512, 0.6067857412564778},
            {0.16824976872312936, 5.920153106710241, 0.21203133143454475},
            {0.19613602103069652, 0.010185982826157155, 8.410681981048068}
        };
        Atoms a0 = makeFromScaled(lat0, {
            {0.1930743794636407, 0.22734956973439524, 0.881159498645289},
            {0.7751703118703634, 0.35558431268770585, 0.9761925368104483},
            {0.903139163703848, 0.3252229091987914, 0.00671330848933438},
            {0.5421022347910625, 0.7347194582172755, 0.0026140563965344477},
            {0.42766598017125135, 0.453787751883989, 0.761078396325939},
            {0.2268049609796886, 0.4164573629734901, 0.7103189098803314}
        }, {23, 41, 42, 73, 23, 41}, pbc);

        Lattice lat1{
            {4.348362703400225, 0.6846534550136543, 0.0254398960906846},
            {0.6298732134242532, 6.219171229074671, 0.016044807810003413},
            {0.6315662638257906, 0.5752111640102692, 8.819195831794705}
        };
        Atoms a1 = makeFromScaled(lat1, {
            {0.2679416792604502, 0.583432685101674, 0.00016986803978757958},
            {0.010799695114256935, 0.6518424978536462, 0.8299083342195709},
            {0.6841300929400939, 0.9728741418400548, 0.1969614354611774},
            {0.4128838414741375, 0.12488824994497827, 0.7901527721438402},
            {0.583175074397211, 0.9031099036172244, 0.023452563642577973},
            {0.10184636893500787, 0.8614619364783734, 0.3965732498362363},
            {0.6657454941896441, 0.6128976214386175, 0.18892742410172425}
        }, {23, 41, 42, 73, 23, 41, 42}, pbc);

        return {a0, a1};
    }

    Vector3 findGrad(const DynamicManyBodyDescriptors& mb, size_t desc_idx, size_t atom_j, size_t d) {
        const size_t begin = mb.atom_grad_ranges[desc_idx];
        const size_t end = mb.atom_grad_ranges[desc_idx + 1];
        for (size_t e = begin; e < end; ++e) {
            if (mb.atom_gradients[e].atom_index == atom_j) {
                return mb.entryForces(e)[d];
            }
        }
        return Vector3{0.0, 0.0, 0.0};
    }
} // namespace

TEST(TestSoapDescriptor, QuipReferenceMonoEquispacedGtoPoly) {
    const auto mono = makeQuipMono3(false);
    SoapParams p;
    p.cutoff = 5.0;
    p.cutoff_transition_width = 0.5;
    p.n_max = 4;
    p.l_max = 2;
    p.atom_sigma = 0.4;
    p.central_weight = 1.0;
    p.central_species = {Species("C")};
    p.neighbour_species = {Species("C")};

    // EquispacedGauss: perm[0] = 3 (frame 0, atom 3); grad gi0b[0] = [4, 4]
    {
        p.radial_basis = SoapRadialBasis::EquispacedGauss;
        SoapDescriptor soap(p);
        ASSERT_EQ(soap.getDim(), 31);
        NeighbourLists nl(mono[0], soap.getCutoffs().maxOverall());
        const auto mb = soap.computeValuesAndGradients(nl);

        const std::vector<double> ref_x0 = {
            0.9580921027393554, 3.502126238511413e-06, 3.826042439484293e-06, 0.2680785513383496,
            0.0006389914467593341, 0.0006980861177653068, 0.03750480224301513, 0.05829460206556162
        };
        for (size_t d = 0; d < ref_x0.size(); ++d) {
            EXPECT_NEAR(mb.values(3, d), ref_x0[d], 1e-8) << "EquispacedGauss X mismatch at d=" << d;
        }
        // Check QUIP grad_data[0] for pair [4, 4] (DynamicManyBodyDescriptors stores -dq/dr)
        const std::vector<double> ref_gx = {-0.07079634844780247, 2.74405307577273e-06, 2.854609945968533e-06, 0.09636709644432623, 0.0004995847446046912};
        for (size_t d = 0; d < ref_gx.size(); ++d) {
            EXPECT_NEAR(-findGrad(mb, 4, 4, d).x, ref_gx[d], 1e-7) << "EquispacedGauss dX/dx mismatch at d=" << d;
        }
    }

    // GTO: perm[0] = 1 (frame 0, atom 1); grad gi0b[0] = [2, 4]
    {
        p.radial_basis = SoapRadialBasis::GTO;
        SoapDescriptor soap(p);
        ASSERT_EQ(soap.getDim(), 31);
        NeighbourLists nl(mono[0], soap.getCutoffs().maxOverall());
        const auto mb = soap.computeValuesAndGradients(nl);

        const std::vector<double> ref_x0 = {
            0.6165012494897772, 6.779324175264126e-07, 3.0791585784774e-06, -0.2484212132732531,
            -1.833882173943838e-05, -4.894135206711624e-05, 0.05005107390717331, 0.0004572143592856027
        };
        for (size_t d = 0; d < ref_x0.size(); ++d) {
            EXPECT_NEAR(mb.values(1, d), ref_x0[d], 1e-7) << "GTO X mismatch at d=" << d;
        }
        const std::vector<double> ref_gx = {0.002403973915744778, -2.798423996155957e-06, -2.42283362819698e-09, 0.003844078714130086, -1.084117376529434e-05};
        for (size_t d = 0; d < ref_gx.size(); ++d) {
            EXPECT_NEAR(-findGrad(mb, 2, 4, d).x, ref_gx[d], 1e-7) << "GTO dX/dx mismatch at d=" << d;
        }
    }

    // Poly: perm[0] = 13 -> frame 1, atom 8 (13 - 5 = 8); grad on frame 0 pair [2, 4]
    {
        p.radial_basis = SoapRadialBasis::Poly;
        SoapDescriptor soap(p);
        ASSERT_EQ(soap.getDim(), 31);

        NeighbourLists nl1(mono[1], soap.getCutoffs().maxOverall());
        const auto v1 = soap.computeValues(nl1);
        const std::vector<double> ref_x0 = {
            0.1788547505358329, 0.02975733592701596, 0.02433963116351488, 0.111864585320208,
            -0.04123448597743631, -0.03076934921843074, 0.03498281541690169, 0.02866779240863903
        };
        for (size_t d = 0; d < ref_x0.size(); ++d) {
            EXPECT_NEAR(v1(8, d), ref_x0[d], 1e-7) << "Poly X mismatch at d=" << d;
        }

        NeighbourLists nl0(mono[0], soap.getCutoffs().maxOverall());
        const auto mb0 = soap.computeValuesAndGradients(nl0);
        const std::vector<double> ref_gx = {0.01071696878480271, 0.002201738876007229, -0.0008808534380772446, 0.001125325962384381, -0.002713521361369147};
        for (size_t d = 0; d < ref_gx.size(); ++d) {
            EXPECT_NEAR(-findGrad(mb0, 2, 4, d).x, ref_gx[d], 1e-7) << "Poly dX/dx mismatch at d=" << d;
        }
    }
}

TEST(TestSoapDescriptor, QuipReferenceQuadMultiSpeciesAndDiagonalRadial) {
    const auto quad = makeQuipQuad3(false);
    const std::vector<Species> quad_species = {
        Species::fromAtomicNumber(23),
        Species::fromAtomicNumber(41),
        Species::fromAtomicNumber(42),
        Species::fromAtomicNumber(73)
    };

    SoapParams p;
    p.cutoff = 5.0;
    p.cutoff_transition_width = 0.5;
    p.n_max = 4;
    p.l_max = 2;
    p.atom_sigma = 0.4;
    p.central_weight = 1.0;
    p.central_species = quad_species;
    p.neighbour_species = quad_species;

    // EquispacedGauss full power spectrum (dim = 409): perm[0] = 8 -> frame 1 atom 2 (8 - 6 = 2)
    {
        p.radial_basis = SoapRadialBasis::EquispacedGauss;
        p.diagonal_radial = false;
        SoapDescriptor soap(p);
        ASSERT_EQ(soap.getDim(), 409);

        NeighbourLists nl1(quad[1], soap.getCutoffs().maxOverall());
        const auto v1 = soap.computeValues(nl1);
        const std::vector<double> ref_x0 = {
            2.650422621777674e-06, 3.834136444051743e-06, 4.077528779752602e-06, 0.0004646983758264773,
            0.0007005674554198427, 0.0007447070339222969, 0.04073776361577554, 0.06400335404336742
        };
        for (size_t d = 0; d < ref_x0.size(); ++d) {
            EXPECT_NEAR(v1(2, d), ref_x0[d], 1e-8) << "Quad Equispaced X mismatch at d=" << d;
        }

        // Frame 0 gradient pair [5, 4]
        NeighbourLists nl0(quad[0], soap.getCutoffs().maxOverall());
        const auto mb0 = soap.computeValuesAndGradients(nl0);
        const std::vector<double> ref_gx = {-0.01339482002119662, 1.072647386015184e-06, -1.673675421941395e-06, -0.05477319522213615, 0.0001957345562848507};
        for (size_t d = 0; d < ref_gx.size(); ++d) {
            EXPECT_NEAR(-findGrad(mb0, 5, 4, d).x, ref_gx[d], 1e-7) << "Quad Equispaced dX/dx mismatch at d=" << d;
        }
    }

    // diagonal_radial = true (dim = 121): perm[0] = 1 -> frame 0 atom 1
    {
        p.radial_basis = SoapRadialBasis::EquispacedGauss;
        p.diagonal_radial = true;
        SoapDescriptor soap(p);
        ASSERT_EQ(soap.getDim(), 121);
        NeighbourLists nl0(quad[0], soap.getCutoffs().maxOverall());
        const auto mb0 = soap.computeValuesAndGradients(nl0);

        const std::vector<double> ref_x0 = {
            2.727771959906117e-07, 4.087704157820156e-07, 3.999405939545643e-07, 0.004543728261910221,
            0.006808755540825057, 0.006661009809762169, 2.529225092305687e-05, 4.039839021247534e-05
        };
        for (size_t d = 0; d < ref_x0.size(); ++d) {
            EXPECT_NEAR(mb0.values(1, d), ref_x0[d], 1e-8) << "Quad diag X mismatch at d=" << d;
        }
        const std::vector<double> ref_gx = {-0.001155412806434906, 5.245228289424366e-07, 3.294092250547212e-07, 0.006676120897121642, 0.00873282656581892};
        for (size_t d = 0; d < ref_gx.size(); ++d) {
            EXPECT_NEAR(-findGrad(mb0, 0, 0, d).x, ref_gx[d], 1e-7) << "Quad diag dX/dx mismatch at d=" << d;
        }
    }
}

TEST(TestSoapDescriptor, FiniteDifferenceForcesVirialsAndInvariances) {
    // Periodic diamond/disordered multi-species box with radial cutoff decay + covariance_sigma0
    Lattice lat{
        {4.8, 0.2, 0.1},
        {-0.1, 5.1, 0.15},
        {0.2, -0.1, 5.4}
    };
    const std::vector<Vector3> pos = {
        {0.5, 0.5, 0.5},
        {2.1, 1.3, 1.8},
        {3.2, 3.6, 2.7},
        {1.1, 3.9, 4.1},
        {3.7, 1.4, 3.8}
    };
    const std::vector<Species> spec = {
        Species("Fe"), Species("Ni"), Species("Fe"), Species("Ni"), Species("Fe")
    };
    Atoms atoms(pos, spec, lat, {true, true, true});

    for (SoapRadialBasis basis : {SoapRadialBasis::EquispacedGauss, SoapRadialBasis::GTO, SoapRadialBasis::Poly}) {
        SoapParams p;
        p.cutoff = 4.2;
        p.cutoff_transition_width = 0.6;
        p.cutoff_dexp = 2;
        p.cutoff_scale = 1.1;
        p.cutoff_rate = 1.2;
        p.n_max = 4;
        p.l_max = 3;
        p.atom_sigma = 0.45;
        p.radial_basis = basis;
        p.covariance_sigma0 = 1e-2;
        p.central_reference_all_species = true;
        p.central_species = {Species("Fe")};
        p.neighbour_species = {Species("Fe"), Species("Ni")};

        SoapDescriptor soap(p);
        NeighbourLists nl(atoms, soap.getCutoffs().maxOverall());
        const auto mb = soap.computeValuesAndGradients(nl);
        const size_t dim = soap.getDim();
        ASSERT_EQ(mb.getNumDescriptors(), 3); // 3 Fe atoms

        // Verify computeValues == mb.values
        const auto vals_only = soap.computeValues(nl);
        ASSERT_EQ(vals_only.getNumDescriptors(), mb.getNumDescriptors());
        for (size_t i = 0; i < mb.getNumDescriptors(); ++i) {
            for (size_t d = 0; d < dim; ++d) {
                EXPECT_NEAR(vals_only(i, d), mb.values(i, d), 1e-13);
            }
        }

        // Check normalized norm^2 (when normalise == true, sigma0 is appended after normalising so ||q||^2 = 1 + sigma0^2)
        for (size_t i = 0; i < mb.getNumDescriptors(); ++i) {
            double norm_sq = 0.0;
            for (size_t d = 0; d < dim; ++d) {
                norm_sq += mb.values(i, d) * mb.values(i, d);
            }
            EXPECT_NEAR(norm_sq, 1.0 + p.covariance_sigma0 * p.covariance_sigma0, 1e-12);
        }

        // Force finite-difference check on atom 1 (Ni neighbour) and atom 0 (Fe central)
        const double eps = 1e-6;
        for (size_t atom_j : {size_t{0}, size_t{1}}) {
            for (size_t axis = 0; axis < 3; ++axis) {
                Atoms a_plus = atoms;
                Atoms a_minus = atoms;
                a_plus.getPositions()[atom_j][axis] += eps;
                a_minus.getPositions()[atom_j][axis] -= eps;
                const auto v_plus = soap.computeValues(NeighbourLists(a_plus, soap.getCutoffs().maxOverall()));
                const auto v_minus = soap.computeValues(NeighbourLists(a_minus, soap.getCutoffs().maxOverall()));
                for (size_t i = 0; i < mb.getNumDescriptors(); ++i) {
                    for (size_t d = 0; d < dim; ++d) {
                        const double num_force = -(v_plus(i, d) - v_minus(i, d)) / (2.0 * eps);
                        EXPECT_NEAR(findGrad(mb, i, atom_j, d)[axis], num_force, 5e-6)
                            << "Force FD mismatch at basis=" << static_cast<int>(basis)
                            << " desc=" << i << " atom=" << atom_j << " axis=" << axis << " d=" << d;
                    }
                }
            }
        }

        // Virial finite-difference check: V_ab = -d q / d eps_ab where r' = (I + eps) r, H' = (I + eps) H
        const double veps = 1e-6;
        auto virialComp = [](const Virials& v, size_t a, size_t b) {
            if (a > b) std::swap(a, b);
            if (a == 0 && b == 0) return v.xx;
            if (a == 0 && b == 1) return v.xy;
            if (a == 0 && b == 2) return v.xz;
            if (a == 1 && b == 1) return v.yy;
            if (a == 1 && b == 2) return v.yz;
            return v.zz;
        };
        for (size_t a = 0; a < 3; ++a) {
            for (size_t b = a; b < 3; ++b) {
                auto deform = [&](double s) {
                    auto apply = [&](const Vector3& v) {
                        Vector3 out = v;
                        out[a] += s * v[b];
                        return out;
                    };
                    std::vector<Vector3> np;
                    for (const auto& x : pos) {
                        np.push_back(apply(x));
                    }
                    Lattice nlat{apply(lat.a), apply(lat.b), apply(lat.c)};
                    return Atoms(np, spec, nlat, {true, true, true});
                };
                const auto v_plus = soap.computeValues(NeighbourLists(deform(veps), soap.getCutoffs().maxOverall()));
                const auto v_minus = soap.computeValues(NeighbourLists(deform(-veps), soap.getCutoffs().maxOverall()));
                for (size_t i = 0; i < mb.getNumDescriptors(); ++i) {
                    for (size_t d = 0; d < dim; ++d) {
                        const double num_v = -(v_plus(i, d) - v_minus(i, d)) / (2.0 * veps);
                        EXPECT_NEAR(virialComp(mb.virial(i, d), a, b), num_v, 1e-5)
                            << "Virial FD mismatch at (" << a << "," << b << ") d=" << d;
                    }
                }
            }
        }

        // SO(3) rotation + translation invariance
        const double theta = 0.63;
        const double ct = std::cos(theta);
        const double st = std::sin(theta);
        const double phi = -0.41;
        const double cp = std::cos(phi);
        const double sp = std::sin(phi);
        auto rotateAndShift = [&](const Vector3& v, bool add_shift) {
            // Rz(theta) * Rx(phi)
            const Vector3 r1{v.x, cp * v.y - sp * v.z, sp * v.y + cp * v.z};
            const Vector3 r2{ct * r1.x - st * r1.y, st * r1.x + ct * r1.y, r1.z};
            return add_shift ? (r2 + Vector3{1.3, -0.7, 2.2}) : r2;
        };
        std::vector<Vector3> rpos;
        for (const auto& x : pos) {
            rpos.push_back(rotateAndShift(x, true));
        }
        Lattice rlat{
            rotateAndShift(lat.a, false),
            rotateAndShift(lat.b, false),
            rotateAndShift(lat.c, false)
        };
        Atoms ratoms(rpos, spec, rlat, {true, true, true});
        const auto rvals = soap.computeValues(NeighbourLists(ratoms, soap.getCutoffs().maxOverall()));
        for (size_t i = 0; i < mb.getNumDescriptors(); ++i) {
            for (size_t d = 0; d < dim; ++d) {
                EXPECT_NEAR(rvals(i, d), mb.values(i, d), 1e-11);
            }
        }
    }
}

#include <cmath>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <iomanip>
#include <vector>

#include "jgap/core/atomic/Atoms.hpp"
#include "jgap/core/atomic/geometry/Lattice.hpp"
#include "jgap/core/atomic/neighbours/NeighbourLists.hpp"
#include "jgap/core/kernels/DynamicKernel.hpp"
#include "jgap/core/potentials/CompositePotential.hpp"
#include "jgap/core/potentials/Potential.hpp"
#include "jgap/core/potentials/gap/GapPotential.hpp"
#include "jgap/core/potentials/gap/component/DynamicGapComponent.hpp"
#include "jgap/core/transform/manybody/DynamicDescriptorGenerator.hpp"
#include "jgap/io/convert/QuipXmlConverter.hpp"
#include "jgap/impl/kernels/DotProductKernel.hpp"
#include "jgap/impl/kernels/DynamicDistanceKernels.hpp"
#include "jgap/impl/sparsification/FpsSparsifier.hpp"
#include "jgap/impl/transform/manybody/SoapDescriptor.hpp"
#include "jgap/serialization/SerializationRegistry.hpp"
#include "jgap/utils/Utils.hpp"

using namespace jgap;

namespace {
    std::string tmpPath(const std::string& name) { return testing::TempDir() + "/" + name; }
} // namespace

TEST(TestDynamicSerialization, KernelsAndSoapRoundTrip) {
    // DotProductKernel
    {
        const std::string path = tmpPath("dot_kernel.h5");
        DotProductKernel orig(1.75, 4.0);
        SerializationRegistry<DynamicKernel>::serialize(ValuePtr<DynamicKernel>(orig), path);
        auto loaded = SerializationRegistry<DynamicKernel>::deserialize(path);
        auto* k = loaded.as<DotProductKernel>();
        ASSERT_NE(k, nullptr);
        EXPECT_DOUBLE_EQ(k->getEnergyScale(), 1.75);
        EXPECT_DOUBLE_EQ(k->getZeta(), 4.0);
    }

    // DynamicSquaredExpKernel
    {
        const std::string path = tmpPath("dyn_se_kernel.h5");
        DynamicSquaredExpKernel orig(2.3, {0.5, 0.7, 0.9}, 1);
        SerializationRegistry<DynamicKernel>::serialize(ValuePtr<DynamicKernel>(orig), path);
        auto loaded = SerializationRegistry<DynamicKernel>::deserialize(path);
        auto* k = loaded.as<DynamicSquaredExpKernel>();
        ASSERT_NE(k, nullptr);
        EXPECT_DOUBLE_EQ(k->getEnergyScale(), 2.3);
        EXPECT_EQ(k->getCutoffDimensions(), 1);
        ASSERT_EQ(k->getLengthScales().size(), 3);
        EXPECT_DOUBLE_EQ(k->getLengthScales()[1], 0.7);
    }

    // SoapDescriptor
    {
        const std::string path = tmpPath("soap_desc.h5");
        SoapParams sp;
        sp.cutoff = 4.7;
        sp.cutoff_transition_width = 0.6;
        sp.cutoff_dexp = 2;
        sp.cutoff_scale = 1.1;
        sp.cutoff_rate = 0.9;
        sp.n_max = 4;
        sp.l_max = 3;
        sp.atom_sigma = 0.42;
        sp.radial_basis = SoapRadialBasis::Poly;
        sp.central_weight = 0.8;
        sp.central_reference_all_species = true;
        sp.diagonal_radial = true;
        sp.normalise = true;
        sp.covariance_sigma0 = 1e-3;
        sp.basis_error_exponent = 8.0;
        sp.do_two_l_plus_one = false;
        sp.central_species = {Species("Fe")};
        sp.neighbour_species = {Species("Fe"), Species("Ni")};

        SoapDescriptor orig(sp);
        SerializationRegistry<DynamicDescriptorGenerator>::serialize(
            ValuePtr<DynamicDescriptorGenerator>(orig), path
        );
        auto loaded = SerializationRegistry<DynamicDescriptorGenerator>::deserialize(path);
        auto* s = loaded.as<SoapDescriptor>();
        ASSERT_NE(s, nullptr);
        EXPECT_EQ(s->getDim(), orig.getDim());
        EXPECT_EQ(s->getParams(), sp);
    }
}

TEST(TestDynamicSerialization, DynamicGapComponentAndPotentialRoundTrip) {
    const Lattice lat{{4.5, 0.0, 0.0}, {0.0, 4.5, 0.0}, {0.0, 0.0, 4.5}};
    Atoms probe({{0.0, 0.0, 0.0}, {2.2, 2.2, 2.2}}, {Species("C"), Species("C")}, lat, {true, true, true});

    SoapParams sp;
    sp.cutoff = 4.0;
    sp.n_max = 3;
    sp.l_max = 2;
    sp.atom_sigma = 0.5;
    sp.radial_basis = SoapRadialBasis::GTO;
    sp.central_species = {Species("C")};
    sp.neighbour_species = {Species("C")};

    ValuePtr<DynamicDescriptorGenerator> desc{SoapDescriptor(sp)};
    ValuePtr<DynamicKernel> kernel{DotProductKernel(0.9, 4.0)};
    DynamicGapComponent comp(desc, kernel, FpsSparsifier(1, 2), {probe}, {0.4, -0.3});

    GapPotential pot;
    pot.addComponent(ValuePtr<GapComponent>(comp));
    const auto pred_before = pot.calculateEnergy(probe);

    const std::string h5_path = tmpPath("soap_gap_pot.h5");
    SerializationRegistry<Potential>::serialize(ValuePtr<Potential>(pot), h5_path);
    auto pot_loaded = SerializationRegistry<Potential>::deserialize(h5_path);
    ASSERT_NE(pot_loaded.get(), nullptr);

    const auto pred_after = pot_loaded->calculateEnergy(probe);
    EXPECT_NEAR(pred_after.value, pred_before.value, 1e-12);
    EXPECT_NEAR(pred_after.forces[0].x, pred_before.forces[0].x, 1e-12);
    EXPECT_NEAR(pred_after.forces[1].z, pred_before.forces[1].z, 1e-12);
}

TEST(TestDynamicSerialization, UtilsBraceHeaderAndQuipXmlSoapImport) {
    // 1. Test braced multi-token header parsing in utils::parseHeaderLine
    const auto tokens = utils::parseHeaderLine(
        "Properties=species:S:1:pos:R:3 species_Z={23 41 42 73} Lattice=\"4.0 0.0 0.0 0.0 4.0 0.0 0.0 0.0 4.0\""
    );
    ASSERT_EQ(tokens.at("species_Z"), "23 41 42 73");

    // 2. Test QuipXmlConverter with inline <sparseX> and external sparseX_filename
    SoapParams sp;
    sp.cutoff = 4.0;
    sp.cutoff_transition_width = 0.5;
    sp.n_max = 2;
    sp.l_max = 1;
    sp.atom_sigma = 0.5;
    sp.radial_basis = SoapRadialBasis::GTO;
    sp.central_species = {Species::fromAtomicNumber(6)};
    sp.neighbour_species = {Species::fromAtomicNumber(6)};

    SoapDescriptor soap(sp);
    const size_t dim = soap.getDim();
    ASSERT_EQ(dim, 7);

    Atoms probe({{0.0, 0.0, 0.0}, {1.6, 0.0, 0.0}}, {Species("C"), Species("C")});
    const auto vals = soap.computeValues(NeighbourLists(probe, soap.getCutoffs().maxOverall()));

    const std::string xml_dir = tmpPath("quip_soap_xml_test");
    std::filesystem::create_directories(xml_dir);

    // Inline <sparseX> with <sparseX_slice> XML (matching QUIP gpCoordinates_printXML)
    {
        const std::string xml_path = xml_dir + "/inline_soap.xml";
        std::ofstream xml(xml_path);
        xml << std::setprecision(16);
        xml << "<Potential>\n"
            << "<GAP_params>\n"
            << "<GAP_data do_e0=\"T\"><e0 Z=\"6\" value=\"-1.5\"/></GAP_data>\n"
            << "<gpSparse n_coordinates=\"1\">\n"
            << "<gpCoordinates sparseX_filename=\"\" dimensions=\"" << dim << "\" n_sparseX=\"1\" "
            << "covariance_type=\"2\" zeta=\"4\" signal_variance=\"0.8\">\n"
            << "<descriptor>soap l_max=1 n_max=2 cutoff=4.0 cutoff_transition_width=0.5 atom_sigma=0.5 "
            << "radial_basis=GTO central_weight=1.0 n_Z=1 Z={6} n_species=1 species_Z={6}</descriptor>\n"
            << "<sparseX i=\"1\" alpha=\"0.25\" sparseCutoff=\"1.0\" sliced=\"T\">\n"
            << "<sparseX_slice start=\"1\" end=\"4\">";
        for (size_t d = 0; d < 4; ++d) {
            xml << vals(0, d) << (d + 1 < 4 ? " " : "");
        }
        xml << "</sparseX_slice>\n<sparseX_slice start=\"5\" end=\"" << dim << "\">";
        for (size_t d = 4; d < dim; ++d) {
            xml << vals(0, d) << (d + 1 < dim ? " " : "");
        }
        xml << "</sparseX_slice>\n</sparseX>\n"
            << "</gpCoordinates>\n"
            << "</gpSparse>\n"
            << "</GAP_params>\n"
            << "</Potential>\n";
        xml.close();

        auto pot = QuipXmlConverter::transform(xml_path);
        ASSERT_NE(pot.get(), nullptr);
        // Expected energy: 2 * (-1.5) e0 + 2 * 0.25 * (0.8)^2 * (q . q)^4
        double norm2_0 = 0.0;
        for (size_t d = 0; d < dim; ++d) {
            norm2_0 += vals(0, d) * vals(0, d);
        }
        const double expected_e = 2.0 * (-1.5) + 2.0 * 0.25 * 0.64 * std::pow(norm2_0, 4.0);
        EXPECT_NEAR(pot->calculateEnergy(probe).value, expected_e, 1e-8);
    }

    // External sparseX_filename XML
    {
        const std::string sparse_file = "soap.sparseX";
        {
            std::ofstream sf(xml_dir + "/" + sparse_file);
            sf << std::setprecision(16);
            for (size_t d = 0; d < dim; ++d) {
                sf << vals(0, d) << "\n";
            }
        }
        const std::string xml_path = xml_dir + "/file_soap.xml";
        std::ofstream xml(xml_path);
        xml << "<Potential>\n"
            << "<GAP_params>\n"
            << "<GAP_data do_e0=\"F\"/>\n"
            << "<gpSparse n_coordinates=\"1\">\n"
            << "<gpCoordinates sparseX_filename=\"" << sparse_file << "\" dimensions=\"" << dim << "\" n_sparseX=\"1\" "
            << "covariance_type=\"dot_product\" zeta=\"2\" signal_variance=\"1.2\">\n"
            << "<descriptor>soap l_max=1 n_max=2 cutoff=4.0 cutoff_transition_width=0.5 atom_sigma=0.5 "
            << "radial_basis=GTO central_weight=1.0 n_Z=1 Z={6} n_species=1 species_Z={6}</descriptor>\n"
            << "<sparseX i=\"1\" alpha=\"0.5\" sparseCutoff=\"1.0\"/>\n"
            << "</gpCoordinates>\n"
            << "</gpSparse>\n"
            << "</GAP_params>\n"
            << "</Potential>\n";
        xml.close();

        auto pot = QuipXmlConverter::transform(xml_path);
        ASSERT_NE(pot.get(), nullptr);
        double norm2_0 = 0.0;
        for (size_t d = 0; d < dim; ++d) {
            norm2_0 += vals(0, d) * vals(0, d);
        }
        const double expected_e = 2.0 * 0.5 * 1.44 * std::pow(norm2_0, 2.0);
        EXPECT_NEAR(pot->calculateEnergy(probe).value, expected_e, 1e-8);
    }
}

#include "QuipXmlConverter.hpp"

#include <pugixml.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include "../../core/io/log/CurrentLogger.hpp"
#include "jgap/core/atomic/species/Species.hpp"
#include "jgap/core/potentials/CompositePotential.hpp"
#include "jgap/core/potentials/gap/component/DynamicGapComponent.hpp"
#include "jgap/core/potentials/gap/component/ManyBodyGapComponent.hpp"
#include "jgap/core/potentials/gap/component/ThreeBodyGapComponent.hpp"
#include "jgap/core/potentials/gap/component/TwoBodyGapComponent.hpp"
#include "jgap/impl/cutoff/CosCutoff.hpp"
#include "jgap/impl/kernels/DotProductKernel.hpp"
#include "jgap/impl/kernels/DynamicDistanceKernels.hpp"
#include "jgap/impl/kernels/SquaredExpKernel.hpp"
#include "jgap/impl/transform/manybody/SoapDescriptor.hpp"

#include "jgap/core/atomic/species/composition/Species2Sorted.hpp"
#include "jgap/core/atomic/species/composition/Species3AtomicSorted.hpp"
#include "jgap/core/potentials/spline/SplinePairPotential.hpp"
#include "jgap/impl/transform/manybody/TwoBodySum.hpp"
#include "jgap/impl/transform/nbody/2b/PairDistanceTransformation.hpp"
#include "jgap/impl/transform/nbody/2b/eam/CoscutoffPairFunction.hpp"
#include "jgap/impl/transform/nbody/2b/eam/FSGenPairFunction.hpp"
#include "jgap/impl/transform/nbody/2b/eam/PolycutoffPairFunction.hpp"
#include "jgap/impl/transform/nbody/3b/Angle3bTransformation.hpp"

namespace jgap {
    ValuePtr<Potential> QuipXmlConverter::transform(const std::filesystem::path& xml_filename) {
        pugi::xml_document doc;
        const pugi::xml_parse_result parsed = doc.load_file(xml_filename.c_str());
        if (!parsed) {
            JGAP_LOG_AND_THROW("Failed to parse '{}': {}", xml_filename.string(), parsed.description());
        }
        // sparseX filenames in the .xml are relative to the .xml's own directory.
        return transform(doc.document_element(), xml_filename.parent_path());
    }

    ValuePtr<Potential> QuipXmlConverter::transform(
        const pugi::xml_node& quip_potential_encoded, const std::filesystem::path& base_dir
    ) {
        if (quip_potential_encoded.name() == std::string("GAP_params")) {
            return transformGapParams(quip_potential_encoded, base_dir);
        }

        if (quip_potential_encoded.name() == std::string("pairpot")) {
            return transformPairpot(quip_potential_encoded);
        }

        ValuePtr<Potential> gap_or_isolated = nullptr;
        if (quip_potential_encoded.child("GAP_params")) {
            gap_or_isolated = transformGapParams(quip_potential_encoded.child("GAP_params"), base_dir);
        }

        ValuePtr<Potential> pairpot = nullptr;
        if (quip_potential_encoded.child("pairpot")) {
            pairpot = transformPairpot(quip_potential_encoded.child("pairpot"));
        }

        if (gap_or_isolated.get() == nullptr && pairpot.get() == nullptr) {
            JGAP_LOG_AND_THROW("No potential(s) found in XML node");
        }

        if (gap_or_isolated.get() == nullptr) {
            return pairpot;
        }

        if (pairpot.get() == nullptr) {
            return gap_or_isolated;
        }

        if (auto* gap = dynamic_cast<GapPotential*>(gap_or_isolated.get())) {
            if (gap->optional_external_potential.get() != nullptr) {
                gap->optional_external_potential =
                    CompositePotential(std::move(gap->optional_external_potential), std::move(pairpot));

            } else {
                gap->optional_external_potential = std::move(pairpot);
            }

            return gap_or_isolated;
        }

        return CompositePotential(std::move(gap_or_isolated), std::move(pairpot));
    }

    ValuePtr<Potential> QuipXmlConverter::transformPairpot(const pugi::xml_node& quip_pairpot) {
        if (quip_pairpot.child("Potential").attribute("init_args").as_string() != std::string("IP Glue")) {
            JGAP_LOG_WARN("Strange 'init_args'");
        }
        if (!quip_pairpot.child("Glue_params")) {
            JGAP_LOG_AND_THROW("Non 'Glue' pairpot");
        }

        std::map<std::string, Species> type_to_species{};
        for (pugi::xml_node perTypeNode: quip_pairpot.child("Glue_params").children("per_type_data")) {
            Species species = Species::fromAtomicNumber(perTypeNode.attribute("atomic_num").as_uint());
            std::string type_str = perTypeNode.attribute("type").as_string();

            type_to_species.emplace(type_str, species);
        }

        auto result = SplinePairPotential();
        for (pugi::xml_node perPairNode: quip_pairpot.child("Glue_params").children("per_pair_data")) {
            Species species1 = type_to_species.at(perPairNode.attribute("type1").as_string());
            Species species2 = type_to_species.at(perPairNode.attribute("type2").as_string());

            std::vector<double> r, E;
            for (pugi::xml_node pointNode: perPairNode.child("potential_pair").children("point")) {
                r.push_back(pointNode.attribute("r").as_double());
                E.push_back(pointNode.attribute("E").as_double());
            }

            result.extend(species1, species2, r, E);
        }

        return result;
    }

    ValuePtr<Potential> QuipXmlConverter::transformGapParams(
        const pugi::xml_node& quip_gap_params, const std::filesystem::path& base_dir
    ) {
        ValuePtr<Potential> isolated_atom_pot = nullptr;
        if (!quip_gap_params.child("GAP_data").empty()) {
            isolated_atom_pot = transformIsolatedAtomParams(quip_gap_params.child("GAP_data"));
        }
        if (quip_gap_params.child("gpSparse").empty()) {
            return isolated_atom_pot;
        }

        std::optional<long> gap_version;
        if (auto attr = quip_gap_params.attribute("gap_version")) {
            gap_version = std::stol(attr.as_string());
        }

        auto gap_potential = transformSparseData(quip_gap_params.child("gpSparse"), base_dir, gap_version);

        gap_potential.optional_external_potential = std::move(isolated_atom_pot);

        return gap_potential;
    }

    IsolatedAtomPotential QuipXmlConverter::transformIsolatedAtomParams(
        const pugi::xml_node& quip_isolated_atom_params
    ) {
        std::map<Species, double> isolated_atom_energies;

        for (pugi::xml_node isolated_atom_node: quip_isolated_atom_params.children("e0")) {
            if (isolated_atom_node.attribute("value").as_double() != 0.0) {
                const size_t Z = isolated_atom_node.attribute("Z").as_uint();
                isolated_atom_energies[Species::fromAtomicNumber(Z)] =
                    isolated_atom_node.attribute("value").as_double();
            }
        }

        return IsolatedAtomPotential(isolated_atom_energies);
    }

    GapPotential QuipXmlConverter::transformSparseData(
        const pugi::xml_node& quip_sparse_data,
        const std::filesystem::path& base_dir,
        std::optional<long> gap_version
    ) {
        GapPotential result;

        std::set<Species> species_encountered;
        for (pugi::xml_node sparse_node: quip_sparse_data.children("gpCoordinates")) {
            std::string descriptor_param_string = sparse_node.child("descriptor").first_child().value();
            if (descriptor_param_string.find("eam_density") == std::string::npos) continue;

            auto property_map = utils::parseHeaderLine(descriptor_param_string);

            if (property_map.contains("Z")) {
                species_encountered.insert(Species::fromAtomicNumber(std::stoi(property_map["Z"])));
            }
        }

        for (pugi::xml_node sparse_node: quip_sparse_data.children("gpCoordinates")) {
            std::string descriptor_param_string = sparse_node.child("descriptor").first_child().value();

            auto property_map = utils::parseHeaderLine(descriptor_param_string);

            if (property_map.contains("soap")) {
                result.addComponent(transformSoap(sparse_node, base_dir, gap_version));
                continue;
            }
            if (property_map.contains("soap_turbo") || property_map.contains("soap_express")) {
                JGAP_LOG_AND_THROW("Unsupported SOAP variant in QUIP XML: {}", descriptor_param_string);
            }

            std::string type;
            if (descriptor_param_string.find("eam_density") != std::string::npos) {
                type = "eam_density";
            } else if (descriptor_param_string.find("distance_2b") != std::string::npos) {
                type = "distance_2b";
            } else if (descriptor_param_string.find("angle_3b") != std::string::npos) {
                type = "angle_3b";
            } else {
                JGAP_LOG_AND_THROW("Unknown descriptor type {}", descriptor_param_string);
            }

            if (descriptor_param_string.find("covariance_type=ard_se") == std::string::npos) {
                JGAP_LOG_AND_THROW("covariance_type must be ard_se: {}", descriptor_param_string);
            }

            double delta = std::stod(property_map["delta"]);
            double theta = std::stod(property_map["theta_uniform"]);
            double cutoff = std::stod(property_map["cutoff"]);

            std::optional<double> rMin;
            if (property_map.contains("rmin")) {
                rMin = std::stod(property_map["rmin"]);
            }

            std::optional<double> cutoffTransitionWidth;
            if (property_map.contains("cutoff_transition_width")) {
                cutoffTransitionWidth = std::stod(property_map["cutoff_transition_width"]);
            }

            std::optional<std::string> pairFunction;
            if (property_map.contains("pair_function")) {
                pairFunction = property_map["pair_function"];
            }

            std::optional<std::string> mode;
            if (property_map.contains("mode")) {
                mode = property_map["mode"];
            }

            std::optional<double> order;
            if (property_map.contains("order")) {
                order = std::stod(property_map["order"]);
            }

            QuipDescriptorData main_data = {
                .type = type,
                .delta = delta,
                .theta = theta,
                .cutoff = cutoff,
                .r_min = rMin,
                .cutoff_transition_width = cutoffTransitionWidth,
                .pair_function = pairFunction,
                .order = order,
                .mode = mode,
            };

            ValuePtr<GapComponent> new_comp;
            if (main_data.type == "distance_2b") {
                new_comp = transformDistance2b(main_data, sparse_node, base_dir);
            } else if (main_data.type == "angle_3b") {
                new_comp = transformAngle3b(main_data, sparse_node, base_dir);
            } else if (main_data.type == "eam_density") {
                new_comp = transformEam(main_data, sparse_node, species_encountered, base_dir);
            } else {
                JGAP_LOG_AND_THROW("Unknown descriptor type");
            }
            result.addComponent(std::move(new_comp));
        }

        return result;
    }

    std::string QuipXmlConverter::resolveSparseX(const std::filesystem::path& base_dir, const std::string& filename) {
        const std::filesystem::path p(filename);
        if (p.is_absolute() || base_dir.empty()) {
            return filename;
        }
        return (base_dir / p).string();
    }

    ValuePtr<GapComponent> QuipXmlConverter::transformDistance2b(
        const QuipDescriptorData& main_data,
        const pugi::xml_node& distance_2b_node,
        const std::filesystem::path& base_dir
    ) {
        double cutoff_transition_width = main_data.cutoff_transition_width.value_or(0.5);
        if (main_data.r_min.has_value()) cutoff_transition_width = main_data.cutoff - main_data.r_min.value();

        std::string descriptor_param_string = distance_2b_node.child("descriptor").first_child().value();
        auto param_map = utils::parseHeaderLine(descriptor_param_string);

        Species species1 = Species::fromAtomicNumber(std::stoi(param_map["Z1"]));

        Species species2 = Species::fromAtomicNumber(std::stoi(param_map["Z2"]));

        Species2Sorted species_set(species1, species2);

        auto trans = PairDistanceTransformation(CosCutoff(main_data.cutoff, cutoff_transition_width));
        auto kernel = SquaredExpKernel<1, 1>(main_data.delta, std::array<double, 1>{main_data.theta});

        std::vector<Descriptor<2>> sparse_points;
        std::vector<double> coeffs;

        double r;
        std::string points_filename =
            resolveSparseX(base_dir, distance_2b_node.attribute("sparseX_filename").as_string());
        std::ifstream fin(points_filename);
        if (!fin.is_open()) {
            JGAP_LOG_AND_THROW("Could not open file {}", points_filename);
        }
        CosCutoff precalc_cutoff(main_data.cutoff, cutoff_transition_width);
        for (pugi::xml_node pt: distance_2b_node.children("sparseX")) {
            fin >> r;
            double coeff = pt.attribute("alpha").as_double();
            double sparse_cutoff = pt.attribute("sparseCutoff").as_double();
            sparse_points.push_back({r, sparse_cutoff});
            coeffs.push_back(coeff);
        }
        fin.close();

        return TwoBodyGapComponent<2, SquaredExpKernel<1, 1>>(species_set, trans, kernel, sparse_points, coeffs);
    }

    ValuePtr<GapComponent> QuipXmlConverter::transformAngle3b(
        const QuipDescriptorData& mainData, const pugi::xml_node& angle3b_node, const std::filesystem::path& base_dir
    ) {
        double r_min = mainData.cutoff - mainData.cutoff_transition_width.value_or(0.5);
        if (mainData.r_min.has_value()) r_min = mainData.r_min.value();

        std::string descriptor_param_string = angle3b_node.child("descriptor").first_child().value();
        auto param_map = utils::parseHeaderLine(descriptor_param_string);

        Species root_species = Species::fromAtomicNumber(std::stoi(param_map["Z"]));

        Species species1 = Species::fromAtomicNumber(std::stoi(param_map["Z1"]));

        Species species2 = Species::fromAtomicNumber(std::stoi(param_map["Z2"]));

        Species3AtomicSorted species_set(root_species, species1, species2);

        auto trans = Angle3bTransformation(CosCutoff(mainData.cutoff, mainData.cutoff - r_min));
        auto kernel =
            SquaredExpKernel<3, 1>(mainData.delta, std::array{mainData.theta, mainData.theta, mainData.theta});

        std::vector<Descriptor<4>> sparse_points;
        std::vector<double> coeffs;

        Vector3 q{};
        std::string pointsFilename = resolveSparseX(base_dir, angle3b_node.attribute("sparseX_filename").as_string());
        std::ifstream fin(pointsFilename);
        if (!fin.is_open()) {
            JGAP_LOG_AND_THROW("Could not open file {}", pointsFilename);
        }
        CosCutoff precalc_cutoff(mainData.cutoff, mainData.cutoff - r_min);
        for (pugi::xml_node pt: angle3b_node.children("sparseX")) {
            double coeff = pt.attribute("alpha").as_double();
            double f_cut_prod = pt.attribute("sparseCutoff").as_double();

            fin >> q.x >> q.y >> q.z;

            sparse_points.push_back({q.x, q.y, q.z, f_cut_prod});
            coeffs.push_back(coeff);
        }
        fin.close();

        return ThreeBodyGapComponent<4, SquaredExpKernel<3, 1>>(species_set, trans, kernel, sparse_points, coeffs);
    }

    ValuePtr<GapComponent> QuipXmlConverter::transformEam(
        const QuipDescriptorData& main_data,
        const pugi::xml_node& eam_node,
        const std::set<Species>& species_encountered,
        const std::filesystem::path& base_dir
    ) {
        std::optional<double> rMin =
            main_data.cutoff_transition_width.transform([&](double val) -> double { return main_data.cutoff - val; });
        if (main_data.r_min.has_value()) rMin = main_data.r_min.value();

        if (!main_data.pair_function.has_value()) {
            JGAP_LOG_AND_THROW("pair_function not specified in eam_density");
        }

        if ((main_data.pair_function.value() == "coscutoff" || main_data.pair_function.value() == "polycutoff")
            && !rMin.has_value()) {
            JGAP_LOG_AND_THROW("rmin is required for coscutoff/polycutoff eam pair_function");
        }

        if (main_data.pair_function.value() == "FSgen" && !main_data.order.has_value()) {
            JGAP_LOG_AND_THROW("order is required for FSGen eam pair_function");
        }

        std::string descriptor_param_string = eam_node.child("descriptor").first_child().value();
        auto param_map = utils::parseHeaderLine(descriptor_param_string);
        size_t Z_center = std::stoull(param_map["Z"]);

        Species central_species = Species::fromAtomicNumber(Z_center);

        auto aggregator = TwoBodySum<1>(central_species);

        for (Species contributor_species: species_encountered) {
            double prefactor = 1.0;
            if (main_data.mode.value_or("blind") == "FSsym") {
                prefactor = std::sqrt(Z_center * contributor_species.atomicNumber().value()) / 40.0;
            } else if (main_data.mode.value_or("blind") == "FSgen") {
                prefactor = std::pow(Z_center, 0.1) * std::sqrt(contributor_species.atomicNumber().value()) / 10.0;
            } else if (main_data.mode.value_or("blind") == "EAM") {
                prefactor = std::sqrt(contributor_species.atomicNumber().value()) / 10.0;
            }

            auto pf = selectPairFunction(main_data, rMin, prefactor);

            Species2Atomic sp(central_species, contributor_species);
            aggregator.extend(sp, pf);
        }

        auto kernel = SquaredExpKernel<1, 0>(main_data.delta, std::array{main_data.theta});

        std::vector<Descriptor<1>> sparse_points;
        std::vector<double> coeffs;

        std::string points_filename = resolveSparseX(base_dir, eam_node.attribute("sparseX_filename").as_string());
        std::ifstream fin(points_filename);
        if (!fin.is_open()) {
            JGAP_LOG_AND_THROW("Could not open file " + points_filename);
        }

        double density;
        for (auto point_node: eam_node.children("sparseX")) {
            fin >> density;

            double coeff = point_node.attribute("alpha").as_double();

            sparse_points.push_back({density});
            coeffs.push_back(coeff);
        }
        fin.close();

        return ManyBodyGapComponent<1, SquaredExpKernel<1, 0>>(aggregator, kernel, sparse_points, coeffs);
    }

    ValuePtr<EamPairFunction> QuipXmlConverter::selectPairFunction(
        const QuipDescriptorData& main_data, std::optional<double> r_min, double prefactor
    ) {
        if (main_data.pair_function.value() == "FSgen") {
            return FSGenPairFunction(main_data.cutoff, main_data.order.value(), prefactor);
        }
        if (main_data.pair_function.value() == "polycutoff") {
            return PolycutoffPairFunction(main_data.cutoff, r_min.value(), prefactor);
        }
        if (main_data.pair_function.value() == "coscutoff") {
            return CoscutoffPairFunction(main_data.cutoff, r_min.value(), prefactor);
        }

        JGAP_LOG_AND_THROW("Unknown pair_function: " + main_data.pair_function.value());
    }

    namespace {
        std::string toLowerCopy(std::string s) {
            std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
            return s;
        }
    }

    ValuePtr<GapComponent> QuipXmlConverter::transformSoap(
        const pugi::xml_node& soap_node,
        const std::filesystem::path& base_dir,
        std::optional<long> gap_version
    ) {
        std::string descriptor_param_string = soap_node.child("descriptor").first_child().value();
        auto param_map = utils::parseHeaderLine(descriptor_param_string);

        SoapParams p = parseQuipSoapParams(descriptor_param_string, gap_version);

        SoapDescriptor soap_desc(std::move(p));
        const size_t dim = soap_desc.getDim();
        if (auto dim_attr = soap_node.attribute("dimensions"); dim_attr && dim_attr.as_ullong() != dim) {
            JGAP_LOG_AND_THROW(
                "QUIP XML SOAP dimensions mismatch: XML has {}, SoapDescriptor computed {}", dim_attr.as_ullong(), dim
            );
        }

        // Kernel parsing
        const double delta = soap_node.attribute("signal_variance") ? soap_node.attribute("signal_variance").as_double()
                                                                    : std::stod(param_map.at("delta"));

        const int cov_type_int = soap_node.attribute("covariance_type").as_int(0);
        std::string cov_type_str =
            param_map.contains("covariance_type") ? toLowerCopy(param_map["covariance_type"]) : "";
        if (cov_type_str.empty() && soap_node.attribute("covariance_type")) {
            cov_type_str = toLowerCopy(soap_node.attribute("covariance_type").as_string());
        }

        ValuePtr<DynamicKernel> kernel;
        if (cov_type_int == 2 || cov_type_str == "dot_product") {
            double zeta = 1.0;
            if (soap_node.attribute("zeta")) {
                zeta = soap_node.attribute("zeta").as_double();
            } else if (param_map.contains("zeta")) {
                zeta = std::stod(param_map["zeta"]);
            } else if (param_map.contains("soap_exponent")) {
                zeta = std::stod(param_map["soap_exponent"]);
            } else if (soap_node.child("theta")) {
                std::istringstream iss(soap_node.child("theta").first_child().value());
                iss >> zeta;
            }
            kernel = DotProductKernel(delta, zeta);
        } else if (cov_type_int == 1 || cov_type_str == "ard_se") {
            double theta = 1.0;
            if (param_map.contains("theta_uniform")) {
                theta = std::stod(param_map["theta_uniform"]);
            } else if (soap_node.child("theta")) {
                std::istringstream iss(soap_node.child("theta").first_child().value());
                iss >> theta;
            }
            kernel = DynamicSquaredExpKernel(delta, std::vector<double>(dim, theta), 0);
        } else {
            JGAP_LOG_AND_THROW(
                "Unsupported covariance_type for SOAP in QUIP XML (int={}, str='{}')", cov_type_int, cov_type_str
            );
        }

        // Sparse points and coefficients
        std::vector<double> coeffs;
        std::vector<double> flat_sparse;
        const bool has_external_file = soap_node.attribute("sparseX_filename")
                                       && std::string(soap_node.attribute("sparseX_filename").as_string()) != "";

        for (pugi::xml_node pt: soap_node.children("sparseX")) {
            const double alpha_val = pt.attribute("alpha").as_double();
            const double sparse_cutoff =
                pt.attribute("sparseCutoff") ? pt.attribute("sparseCutoff").as_double(1.0) : 1.0;
            coeffs.push_back(alpha_val * sparse_cutoff);

            if (!has_external_file) {
                const size_t base_offset = flat_sparse.size();
                flat_sparse.resize(base_offset + dim, 0.0);

                if (pt.child("sparseX_slice")) {
                    for (pugi::xml_node slice: pt.children("sparseX_slice")) {
                        const size_t start = slice.attribute("start").as_ullong();
                        const size_t end = slice.attribute("end").as_ullong();
                        std::istringstream iss(slice.first_child().value());
                        for (size_t idx = start; idx <= end; ++idx) {
                            if (idx < 1 || idx > dim) {
                                JGAP_LOG_AND_THROW("sparseX_slice index {} out of range [1, {}]", idx, dim);
                            }
                            if (!(iss >> flat_sparse[base_offset + idx - 1])) {
                                JGAP_LOG_AND_THROW("Failed reading sparseX_slice value at index {}", idx);
                            }
                        }
                    }
                } else {
                    std::istringstream iss(pt.first_child().value());
                    for (size_t d = 0; d < dim; ++d) {
                        if (!(iss >> flat_sparse[base_offset + d])) {
                            JGAP_LOG_AND_THROW("Failed reading inline sparseX value at dim {}", d);
                        }
                    }
                }
            }
        }

        if (has_external_file) {
            const std::string points_filename =
                resolveSparseX(base_dir, soap_node.attribute("sparseX_filename").as_string());
            std::ifstream fin(points_filename);
            if (!fin.is_open()) {
                JGAP_LOG_AND_THROW("Could not open SOAP sparseX file {}", points_filename);
            }
            flat_sparse.resize(coeffs.size() * dim);
            for (size_t i = 0; i < flat_sparse.size(); ++i) {
                if (!(fin >> flat_sparse[i])) {
                    JGAP_LOG_AND_THROW(
                        "Unexpected EOF reading SOAP sparseX file '{}' at element {} / {}",
                        points_filename,
                        i,
                        flat_sparse.size()
                    );
                }
            }
        }

        DynamicDescriptors sparse_points(std::move(flat_sparse), dim);
        return DynamicGapComponent(std::move(soap_desc), std::move(kernel), std::move(sparse_points), coeffs);
    }
}

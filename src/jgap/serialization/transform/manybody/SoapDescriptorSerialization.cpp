#include "SoapDescriptorSerialization.hpp"

#include <string>
#include <vector>

#include "jgap/core/io/log/CurrentLogger.hpp"
#include "jgap/impl/transform/manybody/SoapDescriptor.hpp"
#include "jgap/serialization/SerializationRegistry.hpp"

namespace jgap {

    namespace {
        std::string radialBasisToString(SoapRadialBasis basis) {
            switch (basis) {
                case SoapRadialBasis::EquispacedGauss:
                    return "EQUISPACED_GAUSS";
                case SoapRadialBasis::GTO:
                    return "GTO";
                case SoapRadialBasis::Poly:
                    return "POLY";
            }
            std::unreachable();
        }

        SoapRadialBasis stringToRadialBasis(const std::string& str) {
            if (str == "EQUISPACED_GAUSS") return SoapRadialBasis::EquispacedGauss;
            if (str == "GTO") return SoapRadialBasis::GTO;
            if (str == "POLY") return SoapRadialBasis::Poly;
            JGAP_LOG_AND_THROW("Unknown SOAP radial_basis '{}'", str);
        }
    }

    bool SoapDescriptorSerialization::serialize(
        const ValuePtr<DynamicDescriptorGenerator>& obj, SerializationNode& node
    ) const {
        const auto derived = obj.as<SoapDescriptor>();
        if (!derived) {
            return false;
        }
        const auto& p = derived->getParams();

        node.writeAttribute("name", "SoapDescriptor");
        node.writeAttribute("cutoff", p.cutoff);
        node.writeAttribute("cutoff_transition_width", p.cutoff_transition_width);
        node.writeAttribute("cutoff_dexp", p.cutoff_dexp);
        node.writeAttribute("cutoff_scale", p.cutoff_scale);
        node.writeAttribute("cutoff_rate", p.cutoff_rate);
        node.writeAttribute("l_max", p.l_max);
        node.writeAttribute("n_max", p.n_max);
        node.writeAttribute("atom_sigma", p.atom_sigma);
        node.writeAttribute("radial_basis", radialBasisToString(p.radial_basis));
        node.writeAttribute("central_weight", p.central_weight);
        node.writeAttribute("central_reference_all_species", p.central_reference_all_species);
        node.writeAttribute("diagonal_radial", p.diagonal_radial);
        node.writeAttribute("normalise", p.normalise);
        node.writeAttribute("covariance_sigma0", p.covariance_sigma0);
        node.writeAttribute("basis_error_exponent", p.basis_error_exponent);
        node.writeAttribute("do_two_l_plus_one", p.do_two_l_plus_one);

        std::vector<std::string> central_syms;
        central_syms.reserve(p.central_species.size());
        for (const auto& s : p.central_species) {
            central_syms.push_back(s.symbol());
        }
        node.writeDataSet("central_species", central_syms);

        std::vector<std::string> neigh_syms;
        neigh_syms.reserve(p.neighbour_species.size());
        for (const auto& s : p.neighbour_species) {
            neigh_syms.push_back(s.symbol());
        }
        node.writeDataSet("neighbour_species", neigh_syms);

        return true;
    }

    ValuePtr<DynamicDescriptorGenerator> SoapDescriptorSerialization::deserialize(
        const SerializationNode& node
    ) const {
        if (node.readOptionalStringAttribute("name") != "SoapDescriptor") {
            return nullptr;
        }

        SoapParams p;
        p.cutoff = node.readDoubleAttribute("cutoff");
        p.cutoff_transition_width = node.readDoubleAttribute("cutoff_transition_width");
        p.cutoff_dexp = node.readOptionalIntAttribute("cutoff_dexp").value_or(0);
        p.cutoff_scale = node.readOptionalDoubleAttribute("cutoff_scale").value_or(1.0);
        p.cutoff_rate = node.readOptionalDoubleAttribute("cutoff_rate").value_or(1.0);
        p.l_max = node.readSizeAttribute("l_max");
        p.n_max = node.readSizeAttribute("n_max");
        p.atom_sigma = node.readDoubleAttribute("atom_sigma");
        p.radial_basis = stringToRadialBasis(node.readStringAttribute("radial_basis"));
        p.central_weight = node.readDoubleAttribute("central_weight");
        p.central_reference_all_species = node.readBoolAttribute("central_reference_all_species");
        p.diagonal_radial = node.readBoolAttribute("diagonal_radial");
        p.normalise = node.readBoolAttribute("normalise");
        p.covariance_sigma0 = node.readDoubleAttribute("covariance_sigma0");
        p.basis_error_exponent = node.readOptionalDoubleAttribute("basis_error_exponent").value_or(10.0);
        p.do_two_l_plus_one = node.readOptionalBoolAttribute("do_two_l_plus_one").value_or(true);

        if (auto central_syms = node.readOptionalStringVectorDataSet("central_species")) {
            for (const auto& sym : *central_syms) {
                p.central_species.emplace_back(sym);
            }
        }
        for (const auto& sym : node.readStringVectorDataSet("neighbour_species")) {
            p.neighbour_species.emplace_back(sym);
        }

        return ValuePtr<DynamicDescriptorGenerator>(SoapDescriptor(std::move(p)));
    }

    REGISTER_SERIALIZATION(SoapDescriptorSerialization, DynamicDescriptorGenerator);

}

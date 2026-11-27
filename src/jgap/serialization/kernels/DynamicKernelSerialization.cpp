#include "DynamicKernelSerialization.hpp"

#include "jgap/impl/kernels/DotProductKernel.hpp"
#include "jgap/impl/kernels/DynamicDistanceKernels.hpp"
#include "jgap/serialization/SerializationRegistry.hpp"

namespace jgap {

    bool DotProductKernelSerialization::serialize(const ValuePtr<DynamicKernel>& obj, SerializationNode& node) const {
        const auto derived = obj.as<DotProductKernel>();
        if (!derived) {
            return false;
        }
        node.writeAttribute("name", "DotProductKernel");
        node.writeAttribute("energy_scale", derived->getEnergyScale());
        node.writeAttribute("zeta", derived->getZeta());
        return true;
    }

    ValuePtr<DynamicKernel> DotProductKernelSerialization::deserialize(const SerializationNode& node) const {
        if (node.readOptionalStringAttribute("name") != "DotProductKernel") {
            return nullptr;
        }
        const double energy_scale = node.readDoubleAttribute("energy_scale");
        const double zeta = node.readDoubleAttribute("zeta");
        return ValuePtr<DynamicKernel>(DotProductKernel(energy_scale, zeta));
    }

    namespace {
        template<typename TKernel>
        bool serializeDistanceKernel(
            const ValuePtr<DynamicKernel>& obj, SerializationNode& node, const char* name
        ) {
            const auto derived = obj.as<TKernel>();
            if (!derived) {
                return false;
            }
            node.writeAttribute("name", name);
            node.writeAttribute("exp_dimensions", derived->getExpDimensions());
            node.writeAttribute("cutoff_dimensions", derived->getCutoffDimensions());
            node.writeAttribute("energy_scale", derived->getEnergyScale());
            node.writeDataSet("length_scales", derived->getLengthScales());
            return true;
        }

        template<typename TKernel>
        ValuePtr<DynamicKernel> deserializeDistanceKernel(const SerializationNode& node, const char* name) {
            if (node.readOptionalStringAttribute("name") != name) {
                return nullptr;
            }
            const size_t cutoff_dim = node.readSizeAttribute("cutoff_dimensions");
            const double energy_scale = node.readDoubleAttribute("energy_scale");
            const auto length_scales = node.readRealVectorDataSet("length_scales");
            return ValuePtr<DynamicKernel>(TKernel(energy_scale, length_scales, cutoff_dim));
        }
    }

    bool DynamicSquaredExpKernelSerialization::serialize(
        const ValuePtr<DynamicKernel>& obj, SerializationNode& node
    ) const {
        return serializeDistanceKernel<DynamicSquaredExpKernel>(obj, node, "DynamicSquaredExpKernel");
    }

    ValuePtr<DynamicKernel> DynamicSquaredExpKernelSerialization::deserialize(const SerializationNode& node) const {
        return deserializeDistanceKernel<DynamicSquaredExpKernel>(node, "DynamicSquaredExpKernel");
    }

    bool DynamicCauchyKernelSerialization::serialize(
        const ValuePtr<DynamicKernel>& obj, SerializationNode& node
    ) const {
        return serializeDistanceKernel<DynamicCauchyKernel>(obj, node, "DynamicCauchyKernel");
    }

    ValuePtr<DynamicKernel> DynamicCauchyKernelSerialization::deserialize(const SerializationNode& node) const {
        return deserializeDistanceKernel<DynamicCauchyKernel>(node, "DynamicCauchyKernel");
    }

    bool DynamicWendlandKernelSerialization::serialize(
        const ValuePtr<DynamicKernel>& obj, SerializationNode& node
    ) const {
        return serializeDistanceKernel<DynamicWendlandKernel>(obj, node, "DynamicWendlandKernel");
    }

    ValuePtr<DynamicKernel> DynamicWendlandKernelSerialization::deserialize(const SerializationNode& node) const {
        return deserializeDistanceKernel<DynamicWendlandKernel>(node, "DynamicWendlandKernel");
    }

    REGISTER_SERIALIZATION(DotProductKernelSerialization, DynamicKernel);
    REGISTER_SERIALIZATION(DynamicSquaredExpKernelSerialization, DynamicKernel);
    REGISTER_SERIALIZATION(DynamicCauchyKernelSerialization, DynamicKernel);
    REGISTER_SERIALIZATION(DynamicWendlandKernelSerialization, DynamicKernel);

}

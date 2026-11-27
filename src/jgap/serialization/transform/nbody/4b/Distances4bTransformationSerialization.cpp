#include "Distances4bTransformationSerialization.hpp"
#include "jgap/core/cutoff/CutoffFunction.hpp"
#include "jgap/impl/transform/nbody/4b/Distances4bTransformation.hpp"
#include "../../../../core/io/log/CurrentLogger.hpp"
#include "jgap/serialization/SerializationNode.hpp"
#include "jgap/serialization/SerializationRegistry.hpp"

namespace jgap {

    bool Distances4bTransformationSerialization::serialize(
        const ValuePtr<FourBodyTransformation<7>>& obj,
        SerializationNode& node
    ) const {
        if (auto derived = obj.as<Distances4bTransformation>()) {
            node.writeAttribute("name", "Distances4bTransformation");
            auto cutoff_node = node.createGroup("cutoff");
            SerializationRegistry<CutoffFunction>::serialize(derived->getCutoffFunction(), cutoff_node);
            return true;
        }
        return false;
    }

    ValuePtr<FourBodyTransformation<7>> Distances4bTransformationSerialization::deserialize(
        const SerializationNode& node
    ) const {
        if (node.readOptionalStringAttribute("name") != "Distances4bTransformation") {
            return nullptr;
        }
        auto cutoff_node_opt = node.getGroup("cutoff");
        if (!cutoff_node_opt) {
            JGAP_LOG_AND_THROW("Missing 'cutoff' group in Distances4bTransformation serialization");
        }
        auto cutoff = SerializationRegistry<CutoffFunction>::deserialize(cutoff_node_opt.value());
        return ValuePtr<FourBodyTransformation<7>>(Distances4bTransformation(cutoff));
    }

    REGISTER_SERIALIZATION(Distances4bTransformationSerialization, FourBodyTransformation<7>);
}

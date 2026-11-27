#ifndef JGAP_DISTANCES4BTRANSFORMATIONSERIALIZATION_HPP
#define JGAP_DISTANCES4BTRANSFORMATIONSERIALIZATION_HPP

#include "jgap/core/ValuePtr.hpp"
#include "jgap/core/transform/nbody/4b/FourBodyTransformation.hpp"
#include "jgap/serialization/Serialization.hpp"
#include "jgap/serialization/SerializationNode.hpp"

namespace jgap {

    class Distances4bTransformationSerialization : public Serialization<FourBodyTransformation<7>> {
    public:
        bool serialize(const ValuePtr<FourBodyTransformation<7>>& obj, SerializationNode& node) const override;
        ValuePtr<FourBodyTransformation<7>> deserialize(const SerializationNode& node) const override;
    };

}

#endif

#ifndef JGAP_DYNAMICGAPCOMPONENTSERIALIZATION_HPP
#define JGAP_DYNAMICGAPCOMPONENTSERIALIZATION_HPP

#include "jgap/core/potentials/gap/component/GapComponent.hpp"
#include "jgap/serialization/Serialization.hpp"
#include "jgap/serialization/SerializationNode.hpp"

namespace jgap {

    class DynamicGapComponentSerialization final : public Serialization<GapComponent> {
    public:
        bool serialize(const ValuePtr<GapComponent>& obj, SerializationNode& node) const override;
        ValuePtr<GapComponent> deserialize(const SerializationNode& node) const override;
    };

}

#endif

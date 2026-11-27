#ifndef JGAP_SOAPDESCRIPTORSERIALIZATION_HPP
#define JGAP_SOAPDESCRIPTORSERIALIZATION_HPP

#include "jgap/core/transform/manybody/DynamicDescriptorGenerator.hpp"
#include "jgap/serialization/Serialization.hpp"
#include "jgap/serialization/SerializationNode.hpp"

namespace jgap {

    class SoapDescriptorSerialization final : public Serialization<DynamicDescriptorGenerator> {
    public:
        bool serialize(const ValuePtr<DynamicDescriptorGenerator>& obj, SerializationNode& node) const override;
        ValuePtr<DynamicDescriptorGenerator> deserialize(const SerializationNode& node) const override;
    };

}

#endif

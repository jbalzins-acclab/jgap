#ifndef JGAP_DYNAMICKERNELSERIALIZATION_HPP
#define JGAP_DYNAMICKERNELSERIALIZATION_HPP

#include "jgap/core/kernels/DynamicKernel.hpp"
#include "jgap/serialization/Serialization.hpp"
#include "jgap/serialization/SerializationNode.hpp"

namespace jgap {

    class DotProductKernelSerialization final : public Serialization<DynamicKernel> {
    public:
        bool serialize(const ValuePtr<DynamicKernel>& obj, SerializationNode& node) const override;
        ValuePtr<DynamicKernel> deserialize(const SerializationNode& node) const override;
    };

    class DynamicSquaredExpKernelSerialization final : public Serialization<DynamicKernel> {
    public:
        bool serialize(const ValuePtr<DynamicKernel>& obj, SerializationNode& node) const override;
        ValuePtr<DynamicKernel> deserialize(const SerializationNode& node) const override;
    };

    class DynamicCauchyKernelSerialization final : public Serialization<DynamicKernel> {
    public:
        bool serialize(const ValuePtr<DynamicKernel>& obj, SerializationNode& node) const override;
        ValuePtr<DynamicKernel> deserialize(const SerializationNode& node) const override;
    };

    class DynamicWendlandKernelSerialization final : public Serialization<DynamicKernel> {
    public:
        bool serialize(const ValuePtr<DynamicKernel>& obj, SerializationNode& node) const override;
        ValuePtr<DynamicKernel> deserialize(const SerializationNode& node) const override;
    };

}

#endif

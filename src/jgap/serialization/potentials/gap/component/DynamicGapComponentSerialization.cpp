#include "DynamicGapComponentSerialization.hpp"

#include "jgap/core/atomic/descriptor/DescriptorsView.hpp"
#include "jgap/core/io/log/CurrentLogger.hpp"
#include "jgap/core/potentials/gap/component/DynamicGapComponent.hpp"
#include "jgap/serialization/SerializationRegistry.hpp"

namespace jgap {

    bool DynamicGapComponentSerialization::serialize(const ValuePtr<GapComponent>& obj, SerializationNode& node) const {
        const auto derived = obj.as<DynamicGapComponent>();
        if (!derived) {
            return false;
        }

        const size_t dim = derived->getDescriptorGenerator()->getDim();
        node.writeAttribute("name", "DynamicGapComponent");
        node.writeAttribute("dim", dim);

        auto kernel_group = node.createGroup("kernel");
        SerializationRegistry<DynamicKernel>::serialize(derived->getKernel(), kernel_group);

        auto descriptor_group = node.createGroup("descriptor");
        SerializationRegistry<DynamicDescriptorGenerator>::serialize(
            derived->getDescriptorGenerator(), descriptor_group
        );

        const auto& sparse = derived->getSparsePoints();
        node.writeDescriptors(
            "sparse_points", DescriptorsView(sparse.getData().data(), sparse.getNumDescriptors(), sparse.getDim())
        );

        const auto& coefficients = derived->getCoefficients();
        if (!coefficients.empty()) {
            node.writeDataSet("coefficients", coefficients);
        }

        return true;
    }

    ValuePtr<GapComponent> DynamicGapComponentSerialization::deserialize(const SerializationNode& node) const {
        if (node.readOptionalStringAttribute("name") != "DynamicGapComponent") {
            return nullptr;
        }

        const size_t dim = node.readSizeAttribute("dim");

        auto kernel_group_opt = node.getGroup("kernel");
        if (!kernel_group_opt) {
            JGAP_LOG_AND_THROW("Missing 'kernel' group in DynamicGapComponent serialization");
        }
        auto kernel = SerializationRegistry<DynamicKernel>::deserialize(kernel_group_opt.value());

        auto descriptor_group_opt = node.getGroup("descriptor");
        if (!descriptor_group_opt) {
            JGAP_LOG_AND_THROW("Missing 'descriptor' group in DynamicGapComponent serialization");
        }
        auto descriptor = SerializationRegistry<DynamicDescriptorGenerator>::deserialize(descriptor_group_opt.value());

        auto sparse_points = node.readDescriptors("sparse_points", dim);
        auto coefficients = node.readOptionalRealVectorDataSet("coefficients").value_or(std::vector<double>{});

        return ValuePtr<GapComponent>(
            DynamicGapComponent(std::move(descriptor), std::move(kernel), std::move(sparse_points), coefficients)
        );
    }

    REGISTER_SERIALIZATION(DynamicGapComponentSerialization, GapComponent);

}

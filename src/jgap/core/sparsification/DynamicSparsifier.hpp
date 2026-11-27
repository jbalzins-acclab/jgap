#ifndef JGAP_DYNAMICSPARSIFIER_HPP
#define JGAP_DYNAMICSPARSIFIER_HPP

#include "jgap/core/atomic/descriptor/DynamicDescriptors.hpp"

namespace jgap {

    /// @brief Abstract sparsifier for runtime-dimension descriptor sets.
    class DynamicSparsifier {
    public:
        virtual ~DynamicSparsifier() = default;
        virtual DynamicDescriptors selectSparsePoints(const DynamicDescriptors& descriptors) const = 0;
    };

}

#endif

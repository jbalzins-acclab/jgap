#ifndef JGAP_CLUSTER4_HPP
#define JGAP_CLUSTER4_HPP

#include <concepts>
#include <cstddef>
#include "jgap/core/atomic/geometry/Separation.hpp"

namespace jgap {
    struct Cluster4 {
        size_t idx0{};
        size_t idx1{};
        size_t idx2{};
        size_t idx3{};
        Separation separation01{};
        Separation separation02{};
        Separation separation03{};
        Separation separation12{};
        Separation separation13{};
        Separation separation23{};
    };

    template<typename Func>
    concept Cluster4Callback = std::invocable<Func, const Cluster4&>;
}

#endif

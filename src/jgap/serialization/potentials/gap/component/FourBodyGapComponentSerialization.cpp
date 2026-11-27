#include "FourBodyGapComponentSerialization.hpp"
#include "jgap/impl/kernels/SquaredExpKernel.hpp"
#include "jgap/impl/kernels/CauchyKernel.hpp"
#include "jgap/impl/kernels/WendlandKernel.hpp"
#include "jgap/serialization/SerializationRegistry.hpp"

namespace jgap {

    using FourBodySerialization1 = FourBodyGapComponentSerialization<7, SquaredExpKernel<6, 1>>;
    using FourBodySerialization2 = FourBodyGapComponentSerialization<7, SquaredExpKernel<7, 0>>;
    using FourBodyCauchySerialization1 = FourBodyGapComponentSerialization<7, CauchyKernel<6, 1>>;
    using FourBodyCauchySerialization2 = FourBodyGapComponentSerialization<7, CauchyKernel<7, 0>>;
    using FourBodyWendlandSerialization1 = FourBodyGapComponentSerialization<7, WendlandKernel<6, 1>>;
    using FourBodyWendlandSerialization2 = FourBodyGapComponentSerialization<7, WendlandKernel<7, 0>>;

    template class FourBodyGapComponentSerialization<7, SquaredExpKernel<6, 1>>;
    template class FourBodyGapComponentSerialization<7, SquaredExpKernel<7, 0>>;
    template class FourBodyGapComponentSerialization<7, CauchyKernel<6, 1>>;
    template class FourBodyGapComponentSerialization<7, CauchyKernel<7, 0>>;
    template class FourBodyGapComponentSerialization<7, WendlandKernel<6, 1>>;
    template class FourBodyGapComponentSerialization<7, WendlandKernel<7, 0>>;

    REGISTER_SERIALIZATION(FourBodySerialization1, GapComponent);
    REGISTER_SERIALIZATION(FourBodySerialization2, GapComponent);
    REGISTER_SERIALIZATION(FourBodyCauchySerialization1, GapComponent);
    REGISTER_SERIALIZATION(FourBodyCauchySerialization2, GapComponent);
    REGISTER_SERIALIZATION(FourBodyWendlandSerialization1, GapComponent);
    REGISTER_SERIALIZATION(FourBodyWendlandSerialization2, GapComponent);

}

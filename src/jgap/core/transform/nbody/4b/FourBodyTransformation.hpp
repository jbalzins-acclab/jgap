#ifndef JGAP_FOURBODYTRANSFORMATION_HPP
#define JGAP_FOURBODYTRANSFORMATION_HPP

#include "jgap/core/ValuePtr.hpp"
#include "jgap/core/atomic/descriptor/FourBodyDescriptor.hpp"
#include "jgap/core/atomic/geometry/Cluster4.hpp"
#include "jgap/core/potentials/Cutoffs.hpp"

namespace jgap {
    template<size_t Dim>
    class FourBodyTransformation {
    public:
        virtual ~FourBodyTransformation() = default;

        /// @note In derived classes, overriding evaluate by calling FourBodyTransformation::evaluate(cluster)
        /// (e.g. `Descriptor<Dim> evaluate(const Cluster4& cluster) const override { return FourBodyTransformation::evaluate(cluster); }`)
        /// forces devirtualization of evaluateAndDifferentiate for compiler optimizations.
        virtual Descriptor<Dim> evaluate(const Cluster4& cluster) const {
            return evaluateAndDifferentiate(cluster).value;
        }

        virtual FourBodyDescriptor<Dim> evaluateAndDifferentiate(const Cluster4& cluster) const = 0;
        virtual Cutoffs getCutoffs() const = 0;
        virtual bool isRotationallyInvariant() const = 0;
        virtual bool isSwapInvariant(size_t idx1, size_t idx2) const = 0;
        virtual FourBodyTransformation<Dim>* clone() const = 0;
    };

    static_assert(Cloneable<FourBodyTransformation<1>>);
    static_assert(Cloneable<FourBodyTransformation<7>>);
}

#endif

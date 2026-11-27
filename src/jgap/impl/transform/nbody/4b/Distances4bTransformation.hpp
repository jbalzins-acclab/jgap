#ifndef JGAP_DISTANCES4BTRANSFORMATION_HPP
#define JGAP_DISTANCES4BTRANSFORMATION_HPP

#include "jgap/core/transform/nbody/4b/FourBodyTransformation.hpp"
#include "jgap/core/cutoff/CutoffFunction.hpp"

namespace jgap {

    class Distances4bTransformation final : public FourBodyTransformation<7> {
    public:
        Distances4bTransformation(const ValuePtr<CutoffFunction>& cutoff) : cutoff(cutoff) {}

        Descriptor<7> evaluate(const Cluster4& cluster) const override {
            return FourBodyTransformation<7>::evaluate(cluster);
        }

        FourBodyDescriptor<7> evaluateAndDifferentiate(const Cluster4& cluster) const override final {
            double r01 = cluster.separation01.magnitude;
            double r02 = cluster.separation02.magnitude;
            double r03 = cluster.separation03.magnitude;
            double r12 = cluster.separation12.magnitude;
            double r13 = cluster.separation13.magnitude;
            double r23 = cluster.separation23.magnitude;

            auto [f_cut_01, df_cut_01] = cutoff->evaluateAndDifferentiate(r01);
            auto [f_cut_02, df_cut_02] = cutoff->evaluateAndDifferentiate(r02);
            auto [f_cut_03, df_cut_03] = cutoff->evaluateAndDifferentiate(r03);

            const auto& dir01 = cluster.separation01.direction;
            const auto& dir02 = cluster.separation02.direction;
            const auto& dir03 = cluster.separation03.direction;
            const auto& dir12 = cluster.separation12.direction;
            const auto& dir13 = cluster.separation13.direction;
            const auto& dir23 = cluster.separation23.direction;

            return {
                .value = {
                    r01,
                    r02,
                    r03,
                    r12,
                    r13,
                    r23,
                    f_cut_01 * f_cut_02 * f_cut_03,
                },
                .grad_r1 = {
                    dir01,
                    Vector3{},
                    Vector3{},
                    -dir12,
                    -dir13,
                    Vector3{},
                    (df_cut_01 * f_cut_02 * f_cut_03) * dir01,
                },
                .grad_r2 = {
                    Vector3{},
                    dir02,
                    Vector3{},
                    dir12,
                    Vector3{},
                    -dir23,
                    (f_cut_01 * df_cut_02 * f_cut_03) * dir02,
                },
                .grad_r3 = {
                    Vector3{},
                    Vector3{},
                    dir03,
                    Vector3{},
                    dir13,
                    dir23,
                    (f_cut_01 * f_cut_02 * df_cut_03) * dir03,
                }
            };
        }

        Cutoffs getCutoffs() const override { return Cutoffs{ { 4, cutoff->getCutoff() } }; }
        bool isRotationallyInvariant() const override { return true; }

        ValuePtr<CutoffFunction> getCutoffFunction() const { return cutoff; }

        Distances4bTransformation* clone() const override { return new Distances4bTransformation(*this); }

        bool isSwapInvariant(size_t idx1, size_t idx2) const override { return false; }

    private:
        ValuePtr<CutoffFunction> cutoff;
    };

}

#endif

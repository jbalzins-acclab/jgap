#include "ScaledRegularizationRules.hpp"
#include <algorithm>
#include <cmath>
#include "PerConfigTypeRegularizationRules.hpp"
#include "SimpleRegularizationRules.hpp"

namespace jgap {

    ScaledRegularizationRules::ScaledRegularizationRules(
        std::shared_ptr<RegularizationRules> base_rules,
        const double f,
        const double F_min
    ) :
        base_rules(std::move(base_rules)),
        f(f),
        F_min(F_min) {}

    ScaledRegularizationRules::ScaledRegularizationRules(
        const RegularizationRules& base_rules,
        const double f,
        const double F_min
    ) :
        base_rules(base_rules.clone()),
        f(f),
        F_min(F_min) {}

    ScaledRegularizationRules::ScaledRegularizationRules(
        PerConfigTypeSigmas base_sigmas,
        const double f,
        const double F_min
    ) :
        base_rules(std::make_shared<PerConfigTypeRegularizationRules>(std::move(base_sigmas))),
        f(f),
        F_min(F_min) {}

    ScaledRegularizationRules::ScaledRegularizationRules(
        const double energy_sigma_per_atom,
        const double force_component_sigma,
        const double virials_iso_sigma_per_atom,
        const double virials_aniso_sigmas_per_atom,
        const double f,
        const double F_min
    ) :
        base_rules(std::make_shared<SimpleRegularizationRules>(
            energy_sigma_per_atom,
            force_component_sigma,
            virials_iso_sigma_per_atom,
            virials_aniso_sigmas_per_atom
        )),
        f(f),
        F_min(F_min) {}

    Regularization ScaledRegularizationRules::determine(const Atoms& atoms) const {
        Regularization sigmas = base_rules ? base_rules->determine(atoms) : Regularization{};

        // 1. Per-atom force scaling (DOI: 10.1063/5.0013826):
        //    \sigma_F^{(i)} = f * |F_i|      if |F_i| > F_min
        //                   = f * F_min      else
        double F_rms = 0.0;
        if (const auto& forces = atoms.getForces(); forces.has_value() && !forces->empty()) {
            double sum_sq = 0.0;
            std::vector<Vector3> force_sigmas;
            force_sigmas.reserve(forces->size());

            for (const auto& F_i: *forces) {
                const double norm = F_i.norm();
                sum_sq += norm * norm;
                const double sigma_F = (norm > F_min) ? (f * norm) : (f * F_min);
                force_sigmas.emplace_back(sigma_F, sigma_F, sigma_F);
            }
            sigmas.forces = std::move(force_sigmas);
            F_rms = std::sqrt(sum_sq / forces->size());
        } else if (sigmas.forces.has_value()) {
            const double sigma_F = f * F_min;
            for (auto& s: *sigmas.forces) {
                s = Vector3(sigma_F, sigma_F, sigma_F);
            }
        }

        // 2. Energy and virials scaling with RMS of force magnitudes:
        //    scale = (F_rms > F_min) ? (F_rms / F_min) : 1.0
        const double scale = (F_rms > F_min) ? (F_rms / F_min) : 1.0;

        if (sigmas.energy.has_value()) {
            *sigmas.energy *= scale;
        }

        if (sigmas.virials.has_value()) {
            *sigmas.virials = *sigmas.virials * scale;
        }

        return sigmas;
    }

} // namespace jgap

#ifndef JGAP_SCALEDREGULARIZATIONRULES_HPP
#define JGAP_SCALEDREGULARIZATIONRULES_HPP

#include <memory>
#include "PerConfigTypeSigmas.hpp"
#include "RegularizationRules.hpp"

namespace jgap {

    /// \brief Force-dependent adaptive regularization rules scaling per-atom force uncertainties
    /// and structure-level energy/virials uncertainties.
    ///
    /// Implements the adaptive force noise scheme described in:
    ///   J. George, G. Hautier, A. P. Bartók, G. Csányi, and V. L. Deringer,
    ///   "Combining phonon accuracy with high transferability in Gaussian approximation potential models",
    ///   J. Chem. Phys. 153, 044104 (2020). DOI: 10.1063/5.0013826
    ///
    /// Per-atom force uncertainty:
    ///   \sigma_F^{(i)} = f * |F_i|      if |F_i| > F_min
    ///                  = f * F_min      else
    ///
    /// Energy and virial uncertainties scale with the RMS force magnitude:
    ///   F_RMS = sqrt( (1/N) * sum_i |F_i|^2 )
    ///   scale = (F_RMS > F_min) ? (F_RMS / F_min) : 1.0
    ///   \sigma_E = \sigma_{E,min} * scale
    ///   \sigma_V = \sigma_{V,min} * scale
    class ScaledRegularizationRules : public RegularizationRules {
    public:
        explicit ScaledRegularizationRules(
            std::shared_ptr<RegularizationRules> base_rules,
            double f = 0.01,
            double F_min = 0.01
        );

        explicit ScaledRegularizationRules(
            const RegularizationRules& base_rules,
            double f = 0.01,
            double F_min = 0.01
        );

        explicit ScaledRegularizationRules(
            PerConfigTypeSigmas base_sigmas,
            double f = 0.01,
            double F_min = 0.01
        );

        explicit ScaledRegularizationRules(
            double energy_sigma_per_atom = 0.001,
            double force_component_sigma = 0.0001,
            double virials_iso_sigma_per_atom = 0.02,
            double virials_aniso_sigmas_per_atom = 0.002,
            double f = 0.01,
            double F_min = 0.01
        );

        Regularization determine(const Atoms& atoms) const override;

        ScaledRegularizationRules* clone() const override {
            return new ScaledRegularizationRules(*this);
        }

        double getF() const { return f; }
        double getFMin() const { return F_min; }

        // Aliases for backward compatibility
        double getForceScale() const { return f; }
        double getMinScale() const { return F_min; }

        const RegularizationRules* getBaseRules() const { return base_rules.get(); }

    private:
        std::shared_ptr<RegularizationRules> base_rules;
        double f;
        double F_min;
    };

} // namespace jgap

#endif

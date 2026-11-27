#ifndef JGAP_SOAPMATH_HPP
#define JGAP_SOAPMATH_HPP

#include <complex>
#include <cstddef>
#include <vector>

#include "jgap/core/Vector3.hpp"

namespace jgap::soap_math {

    /// @brief Lower incomplete gamma function $\gamma(a, x) = \int_0^x t^{a-1} e^{-t}\,dt$ for $a > 0, x \ge 0$.
    double lowerIncompleteGamma(double a, double x);

    /// @brief Precomputed factorial table and evaluation buffer for Cartesian spherical harmonics up to `l_max`.
    class SphericalHarmonicsWorkspace {
    public:
        explicit SphericalHarmonicsWorkspace(size_t l_max);

        size_t getLMax() const { return l_max; }

        /// @brief Computes $Y_{lm}(\vec{r})$ for all $l \in [0, l_{\max}], m \in [-l, l]$.
        /// Stored in flat array of size $(l_{\max} + 1)^2$ indexed by $l^2 + (l + m)$.
        /// Matches QUIP's `SphericalYCartesian_all` Condon-Shortley phase convention.
        void evaluate(const Vector3& vec, std::vector<std::complex<double>>& y_out) const;

        /// @brief Zero-allocation evaluation of $Y_{lm}(\hat{u})$ for $0 \le m \le l \le l_{\max}$
        /// given a unit direction vector $\hat{u} = (u_x, u_y, u_z)$.
        /// Writes `n_lm_plus = (l_max + 1) * (l_max + 2) / 2` entries indexed by `lmPlusIndex(l, m)`.
        void evaluateUnitUpperTriangle(
            double ux, double uy, double uz, double* yr_out, double* yi_out
        ) const;

        /// @brief Computes $Y_{lm}(\vec{r})$ and $\nabla_{\vec{r}} Y_{lm}(\vec{r})$ (x, y, z) for all $l, m$.
        /// `grad_y_out` has size $3 \cdot (l_{\max} + 1)^2$, indexed by `c * n_lm + (l*l + l + m)` for $c \in \{0, 1, 2\}$.
        void evaluateAndDifferentiate(
            const Vector3& vec,
            std::vector<std::complex<double>>& y_out,
            std::vector<std::complex<double>>& grad_y_out
        ) const;

        static inline size_t lmIndex(size_t l, int m) {
            return l * l + static_cast<size_t>(static_cast<int>(l) + m);
        }

        static constexpr size_t lmPlusIndex(size_t l, size_t m) {
            return (l * (l + 1)) / 2 + m;
        }

        size_t numUpperTriangle() const { return ((l_max + 1) * (l_max + 2)) / 2; }

    private:
        size_t l_max;
        std::vector<double> factorials;
        std::vector<double> norm_factors; // sqrt((2l+1)/(4*pi)) * sqrt((l+m)!(l-m)!)
        std::vector<double> sectoral_scales;       // size l_max + 1
        std::vector<double> first_off_diag_scales; // size l_max + 1
        std::vector<double> rec_a;                 // indexed by lmPlusIndex(l, m)
        std::vector<double> rec_b;                 // indexed by lmPlusIndex(l, m)
    };

}

#endif

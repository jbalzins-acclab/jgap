#include "SoapMath.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

#include "jgap/core/io/log/CurrentLogger.hpp"

namespace jgap::soap_math {

    double lowerIncompleteGamma(double a, double x) {
        if (a <= 0.0 || x < 0.0) {
            JGAP_LOG_AND_THROW("Invalid arguments to lowerIncompleteGamma(a={}, x={})", a, x);
        }
        if (x == 0.0) {
            return 0.0;
        }

        constexpr int max_iter = 200;
        constexpr double eps = 1e-14;
        constexpr double fp_min = 1e-300;
        const double gln = std::lgamma(a);

        if (x < a + 1.0) {
            // Series representation for regularized P(a, x)
            double ap = a;
            double sum = 1.0 / a;
            double del = sum;
            for (int i = 0; i < max_iter; ++i) {
                ap += 1.0;
                del *= x / ap;
                sum += del;
                if (std::abs(del) < std::abs(sum) * eps) {
                    const double p_reg = sum * std::exp(-x + a * std::log(x) - gln);
                    return p_reg * std::exp(gln);
                }
            }
            const double p_reg = sum * std::exp(-x + a * std::log(x) - gln);
            return p_reg * std::exp(gln);
        } else {
            // Modified Lentz continued fraction for Q(a, x), then gamma(a, x) = (1 - Q(a, x)) * Gamma(a)
            double b = x + 1.0 - a;
            double c = 1.0 / fp_min;
            double d = 1.0 / b;
            double h = d;
            for (int i = 1; i <= max_iter; ++i) {
                const double an = -static_cast<double>(i) * (static_cast<double>(i) - a);
                b += 2.0;
                d = an * d + b;
                if (std::abs(d) < fp_min) d = fp_min;
                c = b + an / c;
                if (std::abs(c) < fp_min) c = fp_min;
                d = 1.0 / d;
                const double del = d * c;
                h *= del;
                if (std::abs(del - 1.0) < eps) {
                    break;
                }
            }
            const double q_reg = std::exp(-x + a * std::log(x) - gln) * h;
            return (1.0 - q_reg) * std::exp(gln);
        }
    }

    SphericalHarmonicsWorkspace::SphericalHarmonicsWorkspace(size_t l_max) : l_max(l_max) {
        const size_t max_fact = 2 * l_max + 1;
        factorials.resize(max_fact + 1, 1.0);
        for (size_t i = 2; i <= max_fact; ++i) {
            factorials[i] = factorials[i - 1] * static_cast<double>(i);
        }

        const size_t n_lm = (l_max + 1) * (l_max + 1);
        norm_factors.resize(n_lm, 0.0);
        for (size_t l = 0; l <= l_max; ++l) {
            const double pre = (2.0 * static_cast<double>(l) + 1.0) / (4.0 * std::numbers::pi);
            for (int m = -static_cast<int>(l); m <= static_cast<int>(l); ++m) {
                const size_t lp = static_cast<size_t>(static_cast<int>(l) + m);
                const size_t lm = static_cast<size_t>(static_cast<int>(l) - m);
                norm_factors[lmIndex(l, m)] = std::sqrt(pre * factorials[lp] * factorials[lm]);
            }
        }

        sectoral_scales.resize(l_max + 1, 0.0);
        first_off_diag_scales.resize(l_max + 1, 0.0);
        sectoral_scales[0] = 1.0 / std::sqrt(4.0 * std::numbers::pi);
        first_off_diag_scales[0] = std::sqrt(3.0);
        for (size_t m = 1; m <= l_max; ++m) {
            const double dm = static_cast<double>(m);
            sectoral_scales[m] = -std::sqrt((2.0 * dm + 1.0) / (2.0 * dm));
            first_off_diag_scales[m] = std::sqrt(2.0 * dm + 3.0);
        }

        const size_t n_lm_plus = ((l_max + 1) * (l_max + 2)) / 2;
        rec_a.resize(n_lm_plus, 0.0);
        rec_b.resize(n_lm_plus, 0.0);
        for (size_t m = 0; m <= l_max; ++m) {
            const double mm = static_cast<double>(m * m);
            for (size_t l = m + 2; l <= l_max; ++l) {
                const double ll = static_cast<double>(l * l);
                const double lm1_sq = static_cast<double>((l - 1) * (l - 1));
                const double two_l_p1 = 2.0 * static_cast<double>(l) + 1.0;
                const double two_l_m3 = 2.0 * static_cast<double>(l) - 3.0;
                const size_t idx = lmPlusIndex(l, m);
                rec_a[idx] = std::sqrt((4.0 * ll - 1.0) / (ll - mm));
                rec_b[idx] = std::sqrt((two_l_p1 * (lm1_sq - mm)) / (two_l_m3 * (ll - mm)));
            }
        }
    }

    void SphericalHarmonicsWorkspace::evaluateUnitUpperTriangle(
        double ux, double uy, double uz, double* yr_out, double* yi_out
    ) const {
        const double y00 = sectoral_scales[0];
        yr_out[0] = y00;
        yi_out[0] = 0.0;
        if (l_max == 0) {
            return;
        }

        double y_mm_r = y00;
        double y_mm_i = 0.0;

        for (size_t m = 0; m <= l_max; ++m) {
            if (m > 0) {
                const double s = sectoral_scales[m];
                const double next_r = s * (ux * y_mm_r - uy * y_mm_i);
                const double next_i = s * (ux * y_mm_i + uy * y_mm_r);
                y_mm_r = next_r;
                y_mm_i = next_i;
                const size_t mm_idx = lmPlusIndex(m, m);
                yr_out[mm_idx] = y_mm_r;
                yi_out[mm_idx] = y_mm_i;
            }

            if (m + 1 <= l_max) {
                const double c1 = first_off_diag_scales[m] * uz;
                const size_t idx1 = lmPlusIndex(m + 1, m);
                double y_lm1_r = c1 * y_mm_r;
                double y_lm1_i = c1 * y_mm_i;
                double y_lm2_r = y_mm_r;
                double y_lm2_i = y_mm_i;
                yr_out[idx1] = y_lm1_r;
                yi_out[idx1] = (m == 0) ? 0.0 : y_lm1_i;

                for (size_t l = m + 2; l <= l_max; ++l) {
                    const size_t idx = lmPlusIndex(l, m);
                    const double a = rec_a[idx] * uz;
                    const double b = rec_b[idx];
                    const double y_l_r = a * y_lm1_r - b * y_lm2_r;
                    const double y_l_i = (m == 0) ? 0.0 : (a * y_lm1_i - b * y_lm2_i);
                    yr_out[idx] = y_l_r;
                    yi_out[idx] = y_l_i;
                    y_lm2_r = y_lm1_r;
                    y_lm2_i = y_lm1_i;
                    y_lm1_r = y_l_r;
                    y_lm1_i = y_l_i;
                }
            }
        }
    }

    void SphericalHarmonicsWorkspace::evaluate(
        const Vector3& vec, std::vector<std::complex<double>>& y_out
    ) const {
        const size_t n_lm = (l_max + 1) * (l_max + 1);
        y_out.resize(n_lm);

        const double normsq_x = vec.x * vec.x + vec.y * vec.y + vec.z * vec.z;
        if (normsq_x == 0.0) {
            std::fill(y_out.begin(), y_out.end(), std::complex<double>{0.0, 0.0});
            y_out[0] = std::complex<double>{sectoral_scales[0], 0.0};
            return;
        }

        const double inv_r = 1.0 / std::sqrt(normsq_x);
        const size_t n_lm_plus = ((l_max + 1) * (l_max + 2)) / 2;

        double stack_r[256];
        double stack_i[256];
        std::vector<double> heap_r;
        std::vector<double> heap_i;
        double* yr = stack_r;
        double* yi = stack_i;
        if (n_lm_plus > 256) {
            heap_r.resize(n_lm_plus);
            heap_i.resize(n_lm_plus);
            yr = heap_r.data();
            yi = heap_i.data();
        }

        evaluateUnitUpperTriangle(vec.x * inv_r, vec.y * inv_r, vec.z * inv_r, yr, yi);

        for (size_t l = 0; l <= l_max; ++l) {
            y_out[lmIndex(l, 0)] = std::complex<double>{yr[lmPlusIndex(l, 0)], 0.0};
            for (size_t m = 1; m <= l; ++m) {
                const size_t p_idx = lmPlusIndex(l, m);
                const double re = yr[p_idx];
                const double im = yi[p_idx];
                y_out[lmIndex(l, static_cast<int>(m))] = std::complex<double>{re, im};
                const double sign = (m & 1U) ? -1.0 : 1.0;
                y_out[lmIndex(l, -static_cast<int>(m))] = std::complex<double>{sign * re, -sign * im};
            }
        }
    }

    void SphericalHarmonicsWorkspace::evaluateAndDifferentiate(
        const Vector3& vec,
        std::vector<std::complex<double>>& y_out,
        std::vector<std::complex<double>>& grad_y_out
    ) const {
        const size_t n_lm = (l_max + 1) * (l_max + 1);
        y_out.assign(n_lm, std::complex<double>{0.0, 0.0});
        grad_y_out.assign(3 * n_lm, std::complex<double>{0.0, 0.0});

        const double normsq_x = vec.x * vec.x + vec.y * vec.y + vec.z * vec.z;
        if (normsq_x == 0.0) {
            y_out[0] = std::complex<double>{1.0 / std::sqrt(4.0 * std::numbers::pi), 0.0};
            return;
        }

        const std::complex<double> cm(-0.5 * vec.x, -0.5 * vec.y);
        const std::complex<double> cp(0.5 * vec.x, -0.5 * vec.y);
        constexpr std::complex<double> imag_i(0.0, 1.0);

        std::vector<std::complex<double>> cm_pow(l_max + 1, std::complex<double>{1.0, 0.0});
        for (size_t p = 1; p <= l_max; ++p) {
            cm_pow[p] = cm_pow[p - 1] * cm;
        }

        const size_t max_qs = 2 * l_max + 1;
        std::vector<std::complex<double>> cp_pow(max_qs, std::complex<double>{1.0, 0.0});
        std::vector<double> z_pow(max_qs, 1.0);
        for (size_t q = 1; q < max_qs; ++q) {
            cp_pow[q] = cp_pow[q - 1] * cp;
            z_pow[q] = z_pow[q - 1] * vec.z;
        }

        const double inv_r2 = 1.0 / normsq_x;
        const double inv_r = std::sqrt(inv_r2);
        double inv_r_pow_l = 1.0;

        for (size_t l = 0; l <= l_max; ++l) {
            const double dl = static_cast<double>(l);
            for (int m = -static_cast<int>(l); m <= static_cast<int>(l); ++m) {
                std::complex<double> val_sum{0.0, 0.0};
                std::complex<double> gx_sum{0.0, 0.0};
                std::complex<double> gy_sum{0.0, 0.0};
                std::complex<double> gz_sum{0.0, 0.0};

                for (int p = 0; p <= static_cast<int>(l); ++p) {
                    const int q = p - m;
                    const int s = static_cast<int>(l) - p - q;
                    if (q < 0 || s < 0) {
                        continue;
                    }

                    const size_t sp = static_cast<size_t>(p);
                    const size_t sq = static_cast<size_t>(q);
                    const size_t ss = static_cast<size_t>(s);

                    const double denom_val = factorials[sp] * factorials[sq] * factorials[ss];
                    val_sum += (cm_pow[sp] * cp_pow[sq] * z_pow[ss]) / denom_val;

                    if (p >= 1) {
                        const double denom_p = factorials[sp - 1] * factorials[sq] * factorials[ss];
                        const std::complex<double> tt =
                            (cm_pow[sp - 1] * cp_pow[sq] * z_pow[ss]) * (0.5 / denom_p);
                        gx_sum -= tt;
                        gy_sum -= tt * imag_i;
                    }
                    if (q >= 1) {
                        const double denom_q = factorials[sp] * factorials[sq - 1] * factorials[ss];
                        const std::complex<double> tt =
                            (cm_pow[sp] * cp_pow[sq - 1] * z_pow[ss]) * (0.5 / denom_q);
                        gx_sum += tt;
                        gy_sum -= tt * imag_i;
                    }
                    if (s >= 1) {
                        const double denom_s = factorials[sp] * factorials[sq] * factorials[ss - 1];
                        gz_sum += (cm_pow[sp] * cp_pow[sq] * z_pow[ss - 1]) / denom_s;
                    }
                }

                const size_t idx = lmIndex(l, m);
                const double scale = norm_factors[idx] * inv_r_pow_l;
                const std::complex<double> y_lm = val_sum * scale;
                y_out[idx] = y_lm;

                grad_y_out[0 * n_lm + idx] = gx_sum * scale - (dl * vec.x * inv_r2) * y_lm;
                grad_y_out[1 * n_lm + idx] = gy_sum * scale - (dl * vec.y * inv_r2) * y_lm;
                grad_y_out[2 * n_lm + idx] = gz_sum * scale - (dl * vec.z * inv_r2) * y_lm;
            }
            inv_r_pow_l *= inv_r;
        }
    }

}

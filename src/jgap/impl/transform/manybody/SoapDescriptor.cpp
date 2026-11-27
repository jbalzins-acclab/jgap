#include "SoapDescriptor.hpp"

#include <Eigen/Cholesky>
#include <Eigen/Dense>
#include <Eigen/QR>
#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <complex>
#include <mutex>
#include <numbers>
#include <sstream>

#include "jgap/core/UnseqFor.hpp"
#include "jgap/core/io/log/CurrentLogger.hpp"
#include "jgap/utils/Utils.hpp"

namespace jgap {

    namespace {
        using EigenMatrixCol = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>;
        using EigenMatrixRow = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

        Matrix<RowMajor> toJgapMatrix(const EigenMatrixRow& src) {
            Matrix<RowMajor> out(static_cast<size_t>(src.rows()), static_cast<size_t>(src.cols()));
            std::copy(src.data(), src.data() + src.size(), out.data());
            return out;
        }

        bool parseQuipBool(const std::string& val) {
            return val == "T" || val == "t" || val == "true" || val == "TRUE" || val == "1";
        }

        std::string toLowerCopy(std::string s) {
            std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
            return s;
        }

        std::vector<int> parseIntList(const std::string& str) {
            std::vector<int> res;
            std::string cleaned = str;
            std::replace(cleaned.begin(), cleaned.end(), ',', ' ');
            std::istringstream iss(cleaned);
            int val = 0;
            while (iss >> val) {
                res.push_back(val);
            }
            return res;
        }

        std::string stripStandaloneSoapToken(const std::string& str) {
            // Drop standalone "soap" descriptor name token (e.g. "soap cutoff=...") without
            // disturbing key=value pairs, braces, or quotes.
            size_t pos = 0;
            const size_t n = str.size();
            while (pos < n && std::isspace(static_cast<unsigned char>(str[pos]))) {
                ++pos;
            }
            if (n - pos >= 4 && str.compare(pos, 4, "soap") == 0
                && (pos + 4 == n || std::isspace(static_cast<unsigned char>(str[pos + 4])))) {
                return str.substr(pos + 4);
            }
            return str;
        }
    } // namespace

    SoapParams parseQuipSoapParams(const std::string& quip_soap_str, std::optional<long> gap_version) {
        auto param_map = utils::parseHeaderLine(stripStandaloneSoapToken(quip_soap_str));

        SoapParams p;
        if (!param_map.contains("cutoff")) {
            JGAP_LOG_AND_THROW("SOAP descriptor missing mandatory 'cutoff': {}", quip_soap_str);
        }
        p.cutoff = std::stod(param_map["cutoff"]);
        p.cutoff_transition_width =
            param_map.contains("cutoff_transition_width") ? std::stod(param_map["cutoff_transition_width"]) : 0.5;
        if (param_map.contains("cutoff_dexp")) p.cutoff_dexp = std::stoi(param_map["cutoff_dexp"]);
        if (param_map.contains("cutoff_scale")) p.cutoff_scale = std::stod(param_map["cutoff_scale"]);
        if (param_map.contains("cutoff_rate")) p.cutoff_rate = std::stod(param_map["cutoff_rate"]);

        if (!param_map.contains("l_max") || !param_map.contains("n_max")) {
            JGAP_LOG_AND_THROW("SOAP descriptor missing mandatory l_max/n_max: {}", quip_soap_str);
        }
        p.l_max = std::stoull(param_map["l_max"]);
        p.n_max = std::stoull(param_map["n_max"]);

        if (param_map.contains("atom_sigma")) {
            p.atom_sigma = std::stod(param_map["atom_sigma"]);
        } else if (param_map.contains("atom_gaussian_width")) {
            p.atom_sigma = std::stod(param_map["atom_gaussian_width"]);
        } else {
            JGAP_LOG_AND_THROW("SOAP descriptor missing atom_sigma/atom_gaussian_width: {}", quip_soap_str);
        }

        // Legacy QUIP XMLs and QUIP descriptors without radial_basis default to EQUISPACED_GAUSS.
        if (param_map.contains("radial_basis") && !param_map["radial_basis"].empty()) {
            const std::string rb = toLowerCopy(param_map["radial_basis"]);
            if (rb == "equispaced_gauss" || rb == "equispacedgauss") {
                p.radial_basis = SoapRadialBasis::EquispacedGauss;
            } else if (rb == "gto") {
                p.radial_basis = SoapRadialBasis::GTO;
            } else if (rb == "poly") {
                p.radial_basis = SoapRadialBasis::Poly;
            } else {
                JGAP_LOG_AND_THROW("Unknown SOAP radial_basis '{}' in descriptor string", param_map["radial_basis"]);
            }
        } else {
            p.radial_basis = SoapRadialBasis::EquispacedGauss;
        }

        if (param_map.contains("central_weight")) p.central_weight = std::stod(param_map["central_weight"]);
        if (param_map.contains("diagonal_radial")) p.diagonal_radial = parseQuipBool(param_map["diagonal_radial"]);
        if (param_map.contains("normalise")) {
            p.normalise = parseQuipBool(param_map["normalise"]);
        } else if (param_map.contains("normalize")) {
            p.normalise = parseQuipBool(param_map["normalize"]);
        }
        if (param_map.contains("covariance_sigma0")) p.covariance_sigma0 = std::stod(param_map["covariance_sigma0"]);
        if (param_map.contains("basis_error_exponent")) {
            p.basis_error_exponent = std::stod(param_map["basis_error_exponent"]);
        }

        const long xml_version = param_map.contains("xml_version")
                                     ? std::stol(param_map["xml_version"])
                                     : gap_version.value_or(1426512068L);
        if (param_map.contains("do_two_l_plus_one")) {
            p.do_two_l_plus_one = parseQuipBool(param_map["do_two_l_plus_one"]);
        } else {
            p.do_two_l_plus_one = (xml_version >= 1423143769L);
        }

        if (param_map.contains("Z")) {
            for (int z : parseIntList(param_map["Z"])) {
                if (z != 0) {
                    p.central_species.push_back(Species::fromAtomicNumber(static_cast<size_t>(z)));
                }
            }
        }

        if (param_map.contains("species_Z")) {
            for (int z : parseIntList(param_map["species_Z"])) {
                if (z != 0) {
                    p.neighbour_species.push_back(Species::fromAtomicNumber(static_cast<size_t>(z)));
                }
            }
        }
        if (p.neighbour_species.empty()) {
            p.neighbour_species = p.central_species;
        }
        if (p.neighbour_species.empty()) {
            JGAP_LOG_AND_THROW("SOAP descriptor has no concrete species in species_Z or Z: {}", quip_soap_str);
        }

        if (param_map.contains("central_reference_all_species")) {
            p.central_reference_all_species = parseQuipBool(param_map["central_reference_all_species"]);
        } else if (xml_version < 1426512068L || p.neighbour_species.size() == 1) {
            p.central_reference_all_species = true;
        } else {
            p.central_reference_all_species = false;
        }

        return p;
    }

    struct SoapDescriptor::SingleCenterWorkspace {
        struct FilteredNeigh {
            double r_sq{};
            double dx{};
            double dy{};
            double dz{};
            uint16_t s_idx{};
        };

        std::vector<FilteredNeigh> neighbors;
        std::vector<double> radial_fun; // (l_max + 1) * n_basis
        std::vector<double> bess_vals;  // l_max + 2
        std::vector<double> bess_miller;// l_max + 32
        std::vector<double> y_r;        // n_lm_plus
        std::vector<double> y_i;        // n_lm_plus
        std::vector<double> X_raw_r;    // n_species * n_lm_plus * n_basis
        std::vector<double> X_raw_i;    // n_species * n_lm_plus * n_basis
        std::vector<double> X_r;        // sum_l (n_channels * (l + 1))
        std::vector<double> X_i;        // sum_l (n_channels * (l + 1))
        std::vector<size_t> l_offsets;  // size l_max + 1

        explicit SingleCenterWorkspace(const SoapDescriptor& desc) {
            const size_t l_max = desc.params.l_max;
            const size_t n_basis = desc.r_basis.size();
            const size_t n_channels = desc.n_channels;
            const size_t n_lm_plus = desc.n_lm_plus;

            neighbors.reserve(256);
            radial_fun.resize((l_max + 1) * n_basis, 0.0);
            bess_vals.resize(l_max + 2, 0.0);
            bess_miller.resize(l_max + 32, 0.0);
            y_r.resize(n_lm_plus, 0.0);
            y_i.resize(n_lm_plus, 0.0);
            X_raw_r.resize(desc.n_species * n_lm_plus * n_basis, 0.0);
            X_raw_i.resize(desc.n_species * n_lm_plus * n_basis, 0.0);

            l_offsets.resize(l_max + 1);
            size_t total_x = 0;
            for (size_t l = 0; l <= l_max; ++l) {
                l_offsets[l] = total_x;
                total_x += n_channels * (l + 1);
            }
            X_r.resize(total_x, 0.0);
            X_i.resize(total_x, 0.0);
        }
    };

    void SoapDescriptor::WorkspaceDeleter::operator()(SingleCenterWorkspace* ptr) const {
        delete ptr;
    }

    SoapDescriptor::SingleCenterWorkspacePtr SoapDescriptor::createSingleCenterWorkspace() const {
        return SingleCenterWorkspacePtr(new SingleCenterWorkspace(*this));
    }

    struct SoapDescriptor::Scratch {
        std::vector<EigenMatrixCol> X_r;
        std::vector<EigenMatrixCol> X_i;
        std::vector<EigenMatrixCol> P_l;
        std::vector<EigenMatrixCol> dX_r; // per l: (2l+1) x (3 * n_max)
        std::vector<EigenMatrixCol> dX_i;
        std::vector<EigenMatrixCol> Pl_g1; // K x (3 * n_max)

        EigenMatrixRow radial_fun;       // (l_max + 1) x n_basis
        EigenMatrixRow grad_radial_fun;  // (l_max + 1) x n_basis
        EigenMatrixRow radial_coeff;     // (l_max + 1) x n_max
        EigenMatrixRow grad_radial_coeff;// (l_max + 1) x n_max

        std::vector<double> bess_vals;
        std::vector<double> bess_miller;

        std::vector<std::complex<double>> y_lm;
        std::vector<std::complex<double>> grad_y_lm;

        struct NeighCache {
            size_t atom_index{};
            size_t species_idx{};
            double r_ij{};
            Vector3 u_ij{};
            Vector3 r_ij_vec{};
            double f_cut{};
            double df_cut{};
            EigenMatrixRow radial_coeff;
            EigenMatrixRow grad_radial_coeff;
            std::vector<std::complex<double>> y_lm;
            std::vector<std::complex<double>> grad_y_lm;
        };
        std::vector<NeighCache> neigh_cache;

        void ensureInitialized(size_t l_max, size_t n_max, size_t n_channels, size_t n_basis) {
            if (X_r.size() == l_max + 1 && !X_r.empty()
                && static_cast<size_t>(X_r[0].cols()) == n_channels
                && static_cast<size_t>(radial_fun.cols()) == n_basis) {
                return;
            }
            X_r.resize(l_max + 1);
            X_i.resize(l_max + 1);
            P_l.resize(l_max + 1);
            dX_r.resize(l_max + 1);
            dX_i.resize(l_max + 1);
            Pl_g1.resize(l_max + 1);
            for (size_t l = 0; l <= l_max; ++l) {
                const Eigen::Index m_dim = static_cast<Eigen::Index>(2 * l + 1);
                X_r[l].resize(m_dim, static_cast<Eigen::Index>(n_channels));
                X_i[l].resize(m_dim, static_cast<Eigen::Index>(n_channels));
                P_l[l].resize(static_cast<Eigen::Index>(n_channels), static_cast<Eigen::Index>(n_channels));
                dX_r[l].resize(m_dim, static_cast<Eigen::Index>(3 * n_max));
                dX_i[l].resize(m_dim, static_cast<Eigen::Index>(3 * n_max));
                Pl_g1[l].resize(static_cast<Eigen::Index>(n_channels), static_cast<Eigen::Index>(3 * n_max));
            }
            radial_fun.resize(static_cast<Eigen::Index>(l_max + 1), static_cast<Eigen::Index>(n_basis));
            grad_radial_fun.resize(static_cast<Eigen::Index>(l_max + 1), static_cast<Eigen::Index>(n_basis));
            radial_coeff.resize(static_cast<Eigen::Index>(l_max + 1), static_cast<Eigen::Index>(n_max));
            grad_radial_coeff.resize(static_cast<Eigen::Index>(l_max + 1), static_cast<Eigen::Index>(n_max));
            bess_vals.resize(l_max + 2);
            bess_miller.resize(l_max + 32);
        }
    };

    SoapDescriptor::SoapDescriptor(SoapParams params_in)
        : params(std::move(params_in)),
          cos_cutoff(params.cutoff, params.cutoff_transition_width),
          sh_workspace(params.l_max) {
        if (params.cutoff <= 0.0) {
            JGAP_LOG_AND_THROW("SOAP cutoff must be positive, got {}", params.cutoff);
        }
        if (params.cutoff_transition_width <= 0.0) {
            JGAP_LOG_AND_THROW(
                "SOAP cutoff_transition_width must be positive, got {}", params.cutoff_transition_width
            );
        }
        if (params.n_max == 0) {
            JGAP_LOG_AND_THROW("SOAP n_max must be >= 1");
        }
        if (params.atom_sigma <= 0.0) {
            JGAP_LOG_AND_THROW("SOAP atom_sigma must be positive, got {}", params.atom_sigma);
        }
        if (params.cutoff_dexp < 0) {
            JGAP_LOG_AND_THROW("SOAP cutoff_dexp must be >= 0, got {}", params.cutoff_dexp);
        }
        if (params.cutoff_scale <= 0.0) {
            JGAP_LOG_AND_THROW("SOAP cutoff_scale must be > 0, got {}", params.cutoff_scale);
        }
        if (params.cutoff_rate < 0.0) {
            JGAP_LOG_AND_THROW("SOAP cutoff_rate must be >= 0, got {}", params.cutoff_rate);
        }
        if (params.neighbour_species.empty()) {
            JGAP_LOG_AND_THROW("SOAP neighbour_species must contain at least one species");
        }

        alpha = 0.5 / (params.atom_sigma * params.atom_sigma);
        cutoff_sq = params.cutoff * params.cutoff;
        n_lm_plus = sh_workspace.numUpperTriangle();
        if (params.cutoff_dexp > 0) {
            norm_radial_decay =
                (params.cutoff_rate == 0.0) ? 1.0 : (params.cutoff_rate / (1.0 + params.cutoff_rate));
        } else {
            norm_radial_decay = 1.0;
        }

        n_species = params.neighbour_species.size();
        n_channels = params.n_max * n_species;
        z_to_species_idx.fill(-1);
        neighbour_species_z.clear();
        neighbour_species_z.reserve(n_species);
        for (size_t s = 0; s < n_species; ++s) {
            species_id_to_idx[params.neighbour_species[s].getId()] = s;
            int z_val = -1;
            if (const auto z_opt = params.neighbour_species[s].atomicNumber(); z_opt.has_value()) {
                z_val = static_cast<int>(*z_opt);
            }
            neighbour_species_z.push_back(z_val);
            if (z_val >= 0 && z_val < static_cast<int>(z_to_species_idx.size()) && z_to_species_idx[static_cast<size_t>(z_val)] < 0) {
                z_to_species_idx[static_cast<size_t>(z_val)] = static_cast<int>(s);
            }
        }
        for (const auto& sp : params.central_species) {
            central_species_ids.insert(sp.getId());
        }

        tlpo_weights.resize(params.l_max + 1, 1.0);
        if (params.do_two_l_plus_one) {
            for (size_t l = 0; l <= params.l_max; ++l) {
                tlpo_weights[l] = 1.0 / std::sqrt(2.0 * static_cast<double>(l) + 1.0);
            }
        }

        initRadialBasis();
        initPairMetadata();
    }

    void SoapDescriptor::initRadialBasis() {
        const size_t n_max = params.n_max;
        const size_t l_max = params.l_max;
        const double cutoff_basis =
            params.cutoff + params.atom_sigma * std::sqrt(2.0 * params.basis_error_exponent * std::log(10.0));

        if (params.radial_basis == SoapRadialBasis::EquispacedGauss) {
            const double spacing = cutoff_basis / static_cast<double>(n_max);
            r_basis.resize(n_max);
            r_basis[0] = 0.0;
            for (size_t i = 1; i < n_max; ++i) {
                r_basis[i] = r_basis[i - 1] + spacing;
            }

            EigenMatrixCol cov(n_max, n_max);
            EigenMatrixCol overlap(n_max, n_max);
            const double inv_sqrt_128a5 = 1.0 / std::sqrt(128.0 * std::pow(alpha, 5));
            const double sqrt_pi = std::sqrt(std::numbers::pi);
            const double sqrt_2_a15 = std::sqrt(2.0) * std::pow(alpha, 1.5);
            const double sqrt_a_over_2 = std::sqrt(0.5 * alpha);

            for (size_t i = 0; i < n_max; ++i) {
                for (size_t j = 0; j < n_max; ++j) {
                    const double ri = r_basis[i];
                    const double rj = r_basis[j];
                    const double diff = ri - rj;
                    const double sum = ri + rj;
                    cov(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i)) = std::exp(-alpha * diff * diff);

                    const double term1 = std::exp(-alpha * (ri * ri + rj * rj)) * sqrt_2_a15 * sum;
                    const double term2 = alpha * std::exp(-0.5 * alpha * diff * diff) * sqrt_pi
                                         * (1.0 + alpha * sum * sum) * (1.0 + std::erf(sqrt_a_over_2 * sum));
                    overlap(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i)) =
                        (term1 + term2) * inv_sqrt_128a5;
                }
            }

            Eigen::LLT<EigenMatrixCol> llt_overlap(overlap);
            if (llt_overlap.info() != Eigen::Success) {
                JGAP_LOG_AND_THROW("SOAP EquispacedGauss overlap matrix Cholesky decomposition failed");
            }
            EigenMatrixCol L = llt_overlap.matrixL();

            EigenMatrixRow transform_row = cov.ldlt().solve(L);
            equispaced_transform = toJgapMatrix(transform_row);

            central_radial_coeff.assign(n_max, 0.0);
            for (size_t a = 0; a < n_max; ++a) {
                central_radial_coeff[a] = L(0, static_cast<Eigen::Index>(a));
            }
        } else {
            const size_t n_grid = 3 * n_max;
            const double spacing_grid = cutoff_basis / static_cast<double>(n_grid);
            r_basis.resize(n_grid);
            r_basis[0] = 0.0;
            for (size_t i = 1; i < n_grid; ++i) {
                r_basis[i] = r_basis[i - 1] + spacing_grid;
            }

            const size_t l_ub = (params.radial_basis == SoapRadialBasis::Poly) ? 0 : l_max;
            qr_proj.resize(l_max + 1);

            if (params.radial_basis == SoapRadialBasis::Poly) {
                std::vector<double> norm_poly(n_max);
                for (size_t i = 1; i <= n_max; ++i) {
                    const double di = static_cast<double>(i);
                    norm_poly[i - 1] = std::sqrt(
                        std::pow(cutoff_basis, 2.0 * di + 7.0) / ((di + 3.0) * (2.0 * di + 5.0) * (2.0 * di + 7.0))
                    );
                }

                EigenMatrixCol overlap(n_max, n_max);
                for (size_t i = 1; i <= n_max; ++i) {
                    for (size_t j = 1; j <= n_max; ++j) {
                        const double s_ab = 2.0 * std::pow(cutoff_basis, static_cast<double>(i + j + 7))
                                            / static_cast<double>((5 + i + j) * (6 + i + j) * (7 + i + j));
                        overlap(static_cast<Eigen::Index>(j - 1), static_cast<Eigen::Index>(i - 1)) =
                            s_ab / (norm_poly[i - 1] * norm_poly[j - 1]);
                    }
                }

                EigenMatrixCol B(n_grid, n_max);
                for (size_t i = 1; i <= n_max; ++i) {
                    for (size_t j = 0; j < n_grid; ++j) {
                        B(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i - 1)) =
                            std::pow(cutoff_basis - r_basis[j], static_cast<double>(i + 2)) / norm_poly[i - 1];
                    }
                }

                Eigen::LLT<EigenMatrixCol> llt_overlap(overlap);
                if (llt_overlap.info() != Eigen::Success) {
                    JGAP_LOG_AND_THROW("SOAP Poly radial basis overlap Cholesky decomposition failed");
                }
                EigenMatrixCol U = llt_overlap.matrixU(); // L^T
                EigenMatrixCol U_inv = U.triangularView<Eigen::Upper>().solve(
                    EigenMatrixCol::Identity(static_cast<Eigen::Index>(n_max), static_cast<Eigen::Index>(n_max))
                );

                EigenMatrixCol A = B * U_inv;
                Eigen::HouseholderQR<EigenMatrixCol> qr(A);
                EigenMatrixCol Q = qr.householderQ() * EigenMatrixCol::Identity(
                    static_cast<Eigen::Index>(n_grid), static_cast<Eigen::Index>(n_max)
                );
                EigenMatrixCol R = qr.matrixQR()
                                       .topLeftCorner(static_cast<Eigen::Index>(n_max), static_cast<Eigen::Index>(n_max))
                                       .template triangularView<Eigen::Upper>();
                EigenMatrixRow proj_row = R.triangularView<Eigen::Upper>().solve(Q.transpose());
                qr_proj[0] = toJgapMatrix(proj_row);
            } else {
                // GTO radial basis
                const double spacing_gto = cutoff_basis / static_cast<double>(n_max);
                const double log_001 = std::log(0.001);

                for (size_t l = 0; l <= l_ub; ++l) {
                    std::vector<double> alpha_n(n_max);
                    for (size_t n = 1; n <= n_max; ++n) {
                        const double rg = spacing_gto * static_cast<double>(n);
                        alpha_n[n - 1] = -(log_001 - static_cast<double>(l) * std::log(rg)) / (rg * rg);
                    }

                    EigenMatrixCol overlap(n_max, n_max);
                    const double t = static_cast<double>(l) + 1.5;
                    const double c_2t = std::pow(cutoff_basis, 2.0 * t);
                    for (size_t i = 0; i < n_max; ++i) {
                        for (size_t j = 0; j < n_max; ++j) {
                            const double alpha_gto = alpha_n[i] + alpha_n[j];
                            const double u = alpha_gto * cutoff_basis * cutoff_basis;
                            const double lower_g = soap_math::lowerIncompleteGamma(t, u);
                            overlap(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) =
                                0.5 * c_2t * std::pow(u, -t) * lower_g;
                        }
                    }

                    EigenMatrixCol B(n_grid, n_max);
                    for (size_t i = 0; i < n_max; ++i) {
                        for (size_t j = 0; j < n_grid; ++j) {
                            const double r = r_basis[j];
                            const double r_pow_l = (l == 0) ? 1.0 : std::pow(r, static_cast<double>(l));
                            B(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i)) =
                                r_pow_l * std::exp(-alpha_n[i] * r * r);
                        }
                    }

                    Eigen::LLT<EigenMatrixCol> llt_overlap(overlap);
                    if (llt_overlap.info() != Eigen::Success) {
                        JGAP_LOG_AND_THROW("SOAP GTO radial basis overlap Cholesky decomposition failed at l={}", l);
                    }
                    EigenMatrixCol U = llt_overlap.matrixU();
                    EigenMatrixCol U_inv = U.triangularView<Eigen::Upper>().solve(
                        EigenMatrixCol::Identity(static_cast<Eigen::Index>(n_max), static_cast<Eigen::Index>(n_max))
                    );

                    EigenMatrixCol A = B * U_inv;
                    Eigen::HouseholderQR<EigenMatrixCol> qr(A);
                    EigenMatrixCol Q = qr.householderQ() * EigenMatrixCol::Identity(
                        static_cast<Eigen::Index>(n_grid), static_cast<Eigen::Index>(n_max)
                    );
                    EigenMatrixCol R =
                        qr.matrixQR()
                            .topLeftCorner(static_cast<Eigen::Index>(n_max), static_cast<Eigen::Index>(n_max))
                            .template triangularView<Eigen::Upper>();
                    EigenMatrixRow proj_row = R.triangularView<Eigen::Upper>().solve(Q.transpose());
                    qr_proj[l] = toJgapMatrix(proj_row);
                }
            }

            if (l_ub == 0 && l_max > 0) {
                for (size_t l = 1; l <= l_max; ++l) {
                    qr_proj[l] = qr_proj[0];
                }
            }

            Eigen::VectorXd f0(static_cast<Eigen::Index>(n_grid));
            for (size_t g = 0; g < n_grid; ++g) {
                f0[static_cast<Eigen::Index>(g)] = std::exp(-alpha * r_basis[g] * r_basis[g]);
            }
            Eigen::Map<const EigenMatrixRow> proj0(
                qr_proj[0].data(),
                static_cast<Eigen::Index>(qr_proj[0].nRows()),
                static_cast<Eigen::Index>(qr_proj[0].nColumns())
            );
            Eigen::VectorXd c0 = proj0 * f0;
            central_radial_coeff.assign(c0.data(), c0.data() + c0.size());
        }
    }

    void SoapDescriptor::initPairMetadata() {
        pair_meta.clear();
        const size_t n_max = params.n_max;
        constexpr double sqrt2 = std::numbers::sqrt2;

        for (size_t ia = 0; ia < n_channels; ++ia) {
            const size_t s1 = ia / n_max;
            const size_t a = ia % n_max;
            for (size_t jb = 0; jb <= ia; ++jb) {
                const size_t s2 = jb / n_max;
                const size_t b = jb % n_max;
                if (params.diagonal_radial && a != b) {
                    continue;
                }
                pair_meta.push_back(PairMeta{
                    .ia = ia,
                    .jb = jb,
                    .a = a,
                    .b = b,
                    .s1 = s1,
                    .s2 = s2,
                    .sym_factor = (ia != jb) ? sqrt2 : 1.0,
                });
            }
        }
        n_pairs = pair_meta.size();
        dim = n_pairs * (params.l_max + 1) + 1;
    }

    std::set<Species> SoapDescriptor::getCentralSpecies() const {
        return {params.central_species.begin(), params.central_species.end()};
    }

    std::set<Species> SoapDescriptor::getAllSpecies() const {
        std::set<Species> result(params.central_species.begin(), params.central_species.end());
        result.insert(params.neighbour_species.begin(), params.neighbour_species.end());
        return result;
    }

    std::vector<size_t> SoapDescriptor::collectTargetAtoms(const NeighbourLists& nl) const {
        std::vector<size_t> targets;
        if (central_species_ids.empty()) {
            targets.reserve(nl.nAtoms());
            for (size_t i = 0; i < nl.nAtoms(); ++i) {
                targets.push_back(i);
            }
            return targets;
        }
        for (const auto& [species, indices] : nl.atoms_by_species) {
            if (central_species_ids.contains(species.getId())) {
                targets.insert(targets.end(), indices.begin(), indices.end());
            }
        }
        std::sort(targets.begin(), targets.end());
        return targets;
    }

    void SoapDescriptor::computeRadialFunctions(
        double r_ij, bool compute_gradients, Scratch& scratch
    ) const {
        const size_t l_max = params.l_max;
        const size_t n_basis = r_basis.size();

        for (size_t b = 0; b < n_basis; ++b) {
            const double r_b = r_basis[b];
            const double arg_bess = 2.0 * alpha * r_ij * r_b;

            if (arg_bess < 1e-12) {
                const double i0 = std::exp(-alpha * (r_b * r_b + r_ij * r_ij));
                scratch.bess_vals[0] = i0;
                for (size_t l = 1; l <= l_max + 1; ++l) {
                    scratch.bess_vals[l] = 0.0;
                }
                scratch.radial_fun(0, static_cast<Eigen::Index>(b)) = i0;
                for (size_t l = 1; l <= l_max; ++l) {
                    scratch.radial_fun(static_cast<Eigen::Index>(l), static_cast<Eigen::Index>(b)) = 0.0;
                }
                if (compute_gradients) {
                    scratch.grad_radial_fun(0, static_cast<Eigen::Index>(b)) = -2.0 * alpha * r_ij * i0;
                    for (size_t l = 1; l <= l_max; ++l) {
                        scratch.grad_radial_fun(static_cast<Eigen::Index>(l), static_cast<Eigen::Index>(b)) = 0.0;
                    }
                }
                continue;
            }

            const double exp_p = std::exp(-alpha * (r_ij + r_b) * (r_ij + r_b));
            const double exp_m = std::exp(-alpha * (r_ij - r_b) * (r_ij - r_b));
            const double i0 = 0.5 * (exp_m - exp_p) / arg_bess;
            const double inv_arg = 1.0 / arg_bess;

            if (arg_bess >= 1.0) {
                double i_lm = 0.5 * (exp_m + exp_p) * inv_arg;
                double i_l = i0;
                scratch.bess_vals[0] = i0;
                for (size_t l = 0; l <= l_max; ++l) {
                    const double i_lp = i_lm - static_cast<double>(2 * l + 1) * i_l * inv_arg;
                    scratch.bess_vals[l + 1] = i_lp;
                    i_lm = i_l;
                    i_l = i_lp;
                }
            } else {
                // Downward Miller recurrence for small arg_bess avoids catastrophic cancellation.
                const size_t l_top = l_max + 24;
                scratch.bess_miller[l_top + 1] = 0.0;
                scratch.bess_miller[l_top] = 1e-100;
                for (size_t l = l_top; l-- > 0;) {
                    scratch.bess_miller[l] =
                        scratch.bess_miller[l + 2] + static_cast<double>(2 * l + 1) * inv_arg * scratch.bess_miller[l + 1];
                }
                const double scale = i0 / scratch.bess_miller[0];
                for (size_t l = 0; l <= l_max + 1; ++l) {
                    scratch.bess_vals[l] = scratch.bess_miller[l] * scale;
                }
            }

            const double inv_r = 1.0 / r_ij;
            for (size_t l = 0; l <= l_max; ++l) {
                const double il = scratch.bess_vals[l];
                scratch.radial_fun(static_cast<Eigen::Index>(l), static_cast<Eigen::Index>(b)) = il;
                if (compute_gradients) {
                    const double ilp = scratch.bess_vals[l + 1];
                    scratch.grad_radial_fun(static_cast<Eigen::Index>(l), static_cast<Eigen::Index>(b)) =
                        -2.0 * alpha * r_ij * il + static_cast<double>(l) * inv_r * il
                        + ilp * (2.0 * alpha * r_b);
                }
            }
        }

        if (params.radial_basis == SoapRadialBasis::EquispacedGauss) {
            Eigen::Map<const EigenMatrixRow> eq_mat(
                equispaced_transform.data(),
                static_cast<Eigen::Index>(equispaced_transform.nRows()),
                static_cast<Eigen::Index>(equispaced_transform.nColumns())
            );
            scratch.radial_coeff.noalias() = scratch.radial_fun * eq_mat;
            if (compute_gradients) {
                scratch.grad_radial_coeff.noalias() = scratch.grad_radial_fun * eq_mat;
            }
        } else {
            for (size_t l = 0; l <= l_max; ++l) {
                const Eigen::Index il = static_cast<Eigen::Index>(l);
                Eigen::Map<const EigenMatrixRow> proj_mat(
                    qr_proj[l].data(),
                    static_cast<Eigen::Index>(qr_proj[l].nRows()),
                    static_cast<Eigen::Index>(qr_proj[l].nColumns())
                );
                scratch.radial_coeff.row(il).noalias() = scratch.radial_fun.row(il) * proj_mat.transpose();
                if (compute_gradients) {
                    scratch.grad_radial_coeff.row(il).noalias() =
                        scratch.grad_radial_fun.row(il) * proj_mat.transpose();
                }
            }
        }
    }

    void SoapDescriptor::evaluateAtomImpl(
        size_t atom_idx,
        const NeighbourLists& nl,
        const std::vector<Species>& atom_species,
        bool compute_gradients,
        Scratch& scratch,
        std::vector<size_t>& neigh_indices,
        std::vector<Vector3>& neigh_r_ij,
        std::vector<double>& desc_out,
        std::vector<double>& grad_out
    ) const {
        const size_t l_max = params.l_max;
        const size_t n_max = params.n_max;
        scratch.ensureInitialized(l_max, n_max, n_channels, r_basis.size());

        for (size_t l = 0; l <= l_max; ++l) {
            scratch.X_r[l].setZero();
            scratch.X_i[l].setZero();
        }

        // Central atom reference density (l=0, m=0)
        const double y00 = 1.0 / std::sqrt(4.0 * std::numbers::pi);
        const uint16_t center_sp_id = atom_species[atom_idx].getId();
        for (size_t s = 0; s < n_species; ++s) {
            if (params.central_reference_all_species || params.neighbour_species[s].getId() == center_sp_id) {
                for (size_t a = 0; a < n_max; ++a) {
                    const size_t ic = s * n_max + a;
                    scratch.X_r[0](0, static_cast<Eigen::Index>(ic)) =
                        params.central_weight * central_radial_coeff[a] * y00;
                }
            }
        }

        if (compute_gradients) {
            scratch.neigh_cache.clear();
            neigh_indices.clear();
            neigh_r_ij.clear();
        }

        const auto& neigh_map = nl.neighbours_per_atom[atom_idx];
        for (const auto& [sp, neigh_vec] : neigh_map) {
            auto sp_it = species_id_to_idx.find(sp.getId());
            if (sp_it == species_id_to_idx.end()) {
                continue;
            }
            const size_t s_idx = sp_it->second;

            for (const auto& nd : neigh_vec) {
                const double r_ij = nd.separation.magnitude;
                if (r_ij >= params.cutoff || r_ij <= 0.0) {
                    continue;
                }

                auto [f_cut, df_cut] = cos_cutoff.evaluateAndDifferentiate(r_ij);
                if (params.cutoff_dexp > 0) {
                    const double r_ratio_pow = std::pow(r_ij / params.cutoff_scale, params.cutoff_dexp);
                    const double denom = params.cutoff_rate + r_ratio_pow;
                    const double radial_decay = norm_radial_decay * (1.0 + params.cutoff_rate) / denom;
                    if (compute_gradients) {
                        const double dradial_decay = -norm_radial_decay * static_cast<double>(params.cutoff_dexp)
                                                     * (1.0 + params.cutoff_rate) * r_ratio_pow
                                                     / (r_ij * denom * denom);
                        df_cut = df_cut * radial_decay + f_cut * dradial_decay;
                    }
                    f_cut *= radial_decay;
                }

                computeRadialFunctions(r_ij, compute_gradients, scratch);

                const Vector3 r_vec = nd.separation.vec();
                if (compute_gradients) {
                    sh_workspace.evaluateAndDifferentiate(r_vec, scratch.y_lm, scratch.grad_y_lm);
                } else {
                    sh_workspace.evaluate(r_vec, scratch.y_lm);
                }

                // Combine radial coefficients with cutoff and accumulate into X_r, X_i
                for (size_t l = 0; l <= l_max; ++l) {
                    const Eigen::Index il = static_cast<Eigen::Index>(l);
                    const int il_int = static_cast<int>(l);
                    for (size_t a = 0; a < n_max; ++a) {
                        const double rad_unscaled = scratch.radial_coeff(il, static_cast<Eigen::Index>(a));
                        const double rad_val = rad_unscaled * f_cut;
                        scratch.radial_coeff(il, static_cast<Eigen::Index>(a)) = rad_val;
                        if (compute_gradients) {
                            const double grad_rad_unscaled =
                                scratch.grad_radial_coeff(il, static_cast<Eigen::Index>(a));
                            scratch.grad_radial_coeff(il, static_cast<Eigen::Index>(a)) =
                                grad_rad_unscaled * f_cut + rad_unscaled * df_cut;
                        }

                        const Eigen::Index ic = static_cast<Eigen::Index>(s_idx * n_max + a);
                        for (int m = -il_int; m <= il_int; ++m) {
                            const auto& y = scratch.y_lm[soap_math::SphericalHarmonicsWorkspace::lmIndex(l, m)];
                            const Eigen::Index im = static_cast<Eigen::Index>(m + il_int);
                            scratch.X_r[l](im, ic) += rad_val * y.real();
                            scratch.X_i[l](im, ic) += rad_val * y.imag();
                        }
                    }
                }

                if (compute_gradients) {
                    neigh_indices.push_back(nd.neighbour_index);
                    neigh_r_ij.push_back(r_vec);
                    scratch.neigh_cache.push_back(Scratch::NeighCache{
                        .atom_index = nd.neighbour_index,
                        .species_idx = s_idx,
                        .r_ij = r_ij,
                        .u_ij = nd.separation.direction,
                        .r_ij_vec = r_vec,
                        .f_cut = f_cut,
                        .df_cut = df_cut,
                        .radial_coeff = scratch.radial_coeff,
                        .grad_radial_coeff = scratch.grad_radial_coeff,
                        .y_lm = scratch.y_lm,
                        .grad_y_lm = scratch.grad_y_lm,
                    });
                }
            }
        }

        // Power spectrum contraction
        desc_out.assign(dim, 0.0);
        const size_t l_stride = l_max + 1;
        for (size_t l = 0; l <= l_max; ++l) {
            const double tlpo = params.do_two_l_plus_one ? (1.0 / std::sqrt(2.0 * static_cast<double>(l) + 1.0)) : 1.0;
            scratch.P_l[l].noalias() = tlpo * (scratch.X_r[l].transpose() * scratch.X_r[l]);
            scratch.P_l[l].noalias() += tlpo * (scratch.X_i[l].transpose() * scratch.X_i[l]);

            for (size_t p = 0; p < n_pairs; ++p) {
                const auto& pm = pair_meta[p];
                desc_out[p * l_stride + l] =
                    scratch.P_l[l](static_cast<Eigen::Index>(pm.ia), static_cast<Eigen::Index>(pm.jb))
                    * pm.sym_factor;
            }
        }

        double norm_sq = 0.0;
        for (size_t d = 0; d + 1 < dim; ++d) {
            norm_sq += desc_out[d] * desc_out[d];
        }
        const double norm = std::sqrt(norm_sq);

        if (params.normalise && norm > 0.0) {
            const double inv_norm = 1.0 / norm;
            for (size_t d = 0; d + 1 < dim; ++d) {
                desc_out[d] *= inv_norm;
            }
        }
        desc_out[dim - 1] = params.covariance_sigma0;

        if (!compute_gradients) {
            return;
        }

        const size_t n_neigh = scratch.neigh_cache.size();
        grad_out.assign(3 * n_neigh * dim, 0.0);
        const size_t n_lm = (l_max + 1) * (l_max + 1);

        for (size_t n_i = 0; n_i < n_neigh; ++n_i) {
            const auto& nc = scratch.neigh_cache[n_i];
            const size_t s_j = nc.species_idx;
            const std::array<double, 3> u = {nc.u_ij.x, nc.u_ij.y, nc.u_ij.z};

            for (size_t l = 0; l <= l_max; ++l) {
                const Eigen::Index il = static_cast<Eigen::Index>(l);
                const int il_int = static_cast<int>(l);
                for (size_t a = 0; a < n_max; ++a) {
                    const double rad_val = nc.radial_coeff(il, static_cast<Eigen::Index>(a));
                    const double grad_rad_val = nc.grad_radial_coeff(il, static_cast<Eigen::Index>(a));
                    for (int m = -il_int; m <= il_int; ++m) {
                        const size_t lm_idx = soap_math::SphericalHarmonicsWorkspace::lmIndex(l, m);
                        const auto y = nc.y_lm[lm_idx];
                        const Eigen::Index im = static_cast<Eigen::Index>(m + il_int);
                        for (size_t k = 0; k < 3; ++k) {
                            const auto dy = nc.grad_y_lm[k * n_lm + lm_idx];
                            const std::complex<double> dc = grad_rad_val * y * u[k] + rad_val * dy;
                            const Eigen::Index col = static_cast<Eigen::Index>(a * 3 + k);
                            scratch.dX_r[l](im, col) = dc.real();
                            scratch.dX_i[l](im, col) = dc.imag();
                        }
                    }
                }

                const double tlpo =
                    params.do_two_l_plus_one ? (1.0 / std::sqrt(2.0 * static_cast<double>(l) + 1.0)) : 1.0;
                scratch.Pl_g1[l].noalias() = tlpo * (scratch.X_r[l].transpose() * scratch.dX_r[l]);
                scratch.Pl_g1[l].noalias() += tlpo * (scratch.X_i[l].transpose() * scratch.dX_i[l]);
            }

            double* g_base = grad_out.data() + n_i * 3 * dim;

            for (size_t p = 0; p < n_pairs; ++p) {
                const auto& pm = pair_meta[p];
                const bool match1 = (pm.s1 == s_j);
                const bool match2 = (pm.s2 == s_j);
                if (!match1 && !match2) {
                    continue;
                }

                for (size_t l = 0; l <= l_max; ++l) {
                    const size_t d_idx = p * l_stride + l;
                    for (size_t k = 0; k < 3; ++k) {
                        double val = 0.0;
                        if (match1) {
                            val += scratch.Pl_g1[l](
                                static_cast<Eigen::Index>(pm.jb), static_cast<Eigen::Index>(pm.a * 3 + k)
                            );
                        }
                        if (match2) {
                            val += scratch.Pl_g1[l](
                                static_cast<Eigen::Index>(pm.ia), static_cast<Eigen::Index>(pm.b * 3 + k)
                            );
                        }
                        g_base[k * dim + d_idx] = val * pm.sym_factor;
                    }
                }
            }

            if (params.normalise && norm > 0.0) {
                const double inv_norm = 1.0 / norm;
                for (size_t k = 0; k < 3; ++k) {
                    double* gk = g_base + k * dim;
                    double dot = 0.0;
                    for (size_t d = 0; d + 1 < dim; ++d) {
                        dot += desc_out[d] * gk[d];
                    }
                    for (size_t d = 0; d + 1 < dim; ++d) {
                        gk[d] = (gk[d] - desc_out[d] * dot) * inv_norm;
                    }
                    gk[dim - 1] = 0.0;
                }
            }
        }
    }

    DynamicDescriptors SoapDescriptor::computeValues(const NeighbourLists& nl) const {
        const auto targets = collectTargetAtoms(nl);
        DynamicDescriptors result(targets.size(), dim);
        if (targets.empty()) {
            return result;
        }

        std::vector<Species> sp_per_atom(nl.nAtoms(), Species::Anon());
        for (const auto& [sp, idxs] : nl.atoms_by_species) {
            for (size_t idx : idxs) {
                sp_per_atom[idx] = sp;
            }
        }

        if (targets.size() == 1) {
            Scratch scratch;
            std::vector<size_t> neigh_indices;
            std::vector<Vector3> neigh_r_ij;
            std::vector<double> desc_out;
            std::vector<double> grad_out;
            evaluateAtomImpl(
                targets[0], nl, sp_per_atom, false, scratch, neigh_indices, neigh_r_ij, desc_out, grad_out
            );
            for (size_t d = 0; d < dim; ++d) {
                result(0, d) = desc_out[d];
            }
            return result;
        }

        const size_t n_workers = std::min<size_t>(targets.size(), static_cast<size_t>(std::max(1, getNumThreads())));
        std::atomic<size_t> next_t{0};
        unseqForIndex(0, n_workers, [&](size_t) {
            Scratch scratch;
            std::vector<size_t> neigh_indices;
            std::vector<Vector3> neigh_r_ij;
            std::vector<double> desc_out;
            std::vector<double> grad_out;

            while (true) {
                const size_t t = next_t.fetch_add(1, std::memory_order_relaxed);
                if (t >= targets.size()) {
                    break;
                }
                evaluateAtomImpl(
                    targets[t], nl, sp_per_atom, false, scratch, neigh_indices, neigh_r_ij, desc_out, grad_out
                );
                for (size_t d = 0; d < dim; ++d) {
                    result(t, d) = desc_out[d];
                }
            }
        });
        return result;
    }

    DynamicManyBodyDescriptors SoapDescriptor::computeValuesAndGradients(const NeighbourLists& nl) const {
        const auto targets = collectTargetAtoms(nl);
        DynamicManyBodyDescriptors result(targets.size(), nl.nAtoms(), dim);
        if (targets.empty()) {
            return result;
        }

        std::vector<Species> sp_per_atom(nl.nAtoms(), Species::Anon());
        for (const auto& [sp, idxs] : nl.atoms_by_species) {
            for (size_t idx : idxs) {
                sp_per_atom[idx] = sp;
            }
        }

        struct TargetGradTmp {
            std::vector<size_t> neigh_indices;
            std::vector<Vector3> neigh_r_ij;
            std::vector<double> desc_out;
            std::vector<double> grad_out;
        };

        std::vector<TargetGradTmp> per_target(targets.size());
        const size_t n_workers = std::min<size_t>(targets.size(), static_cast<size_t>(std::max(1, getNumThreads())));
        std::atomic<size_t> next_t{0};
        unseqForIndex(0, n_workers, [&](size_t) {
            Scratch scratch;
            while (true) {
                const size_t t = next_t.fetch_add(1, std::memory_order_relaxed);
                if (t >= targets.size()) {
                    break;
                }
                auto& tmp = per_target[t];
                evaluateAtomImpl(
                    targets[t],
                    nl,
                    sp_per_atom,
                    true,
                    scratch,
                    tmp.neigh_indices,
                    tmp.neigh_r_ij,
                    tmp.desc_out,
                    tmp.grad_out
                );
            }
        });

        std::map<size_t, size_t> atom_to_local_slot;
        for (size_t t = 0; t < targets.size(); ++t) {
            const size_t center_idx = targets[t];
            result.central_atom_indices[t] = center_idx;
            const auto& tmp = per_target[t];

            for (size_t d = 0; d < dim; ++d) {
                result.values(t, d) = tmp.desc_out[d];
            }

            atom_to_local_slot.clear();
            auto getOrCreateSlot = [&](size_t atom_idx) -> size_t {
                auto [it, inserted] = atom_to_local_slot.emplace(atom_idx, result.atom_gradients.size());
                if (inserted) {
                    const size_t offset = result.forces.size();
                    result.atom_gradients.push_back({atom_idx, offset});
                    result.forces.resize(offset + dim, Vector3{0.0, 0.0, 0.0});
                }
                return it->second;
            };

            const size_t center_entry = getOrCreateSlot(center_idx);

            for (size_t n_i = 0; n_i < tmp.neigh_indices.size(); ++n_i) {
                const size_t j_idx = tmp.neigh_indices[n_i];
                const size_t j_entry = getOrCreateSlot(j_idx);
                const Vector3& r_ij = tmp.neigh_r_ij[n_i];
                const double* gx = tmp.grad_out.data() + (n_i * 3 + 0) * dim;
                const double* gy = tmp.grad_out.data() + (n_i * 3 + 1) * dim;
                const double* gz = tmp.grad_out.data() + (n_i * 3 + 2) * dim;

                for (size_t d = 0; d < dim; ++d) {
                    const Vector3 dq_drij{gx[d], gy[d], gz[d]};
                    result.forces[result.atom_gradients[j_entry].grad_offset + d] -= dq_drij;
                    result.forces[result.atom_gradients[center_entry].grad_offset + d] += dq_drij;
                    result.virial(t, d) += Virials::dyadic(r_ij, -dq_drij);
                }
            }

            result.atom_grad_ranges[t + 1] = result.atom_gradients.size();
        }

        return result;
    }

    void SoapDescriptor::evaluateAtoms(
        const NeighbourLists& nl,
        const std::function<void(const DynamicAtomEvaluation&)>& callback,
        bool parallel
    ) const {
        const auto targets = collectTargetAtoms(nl);
        if (targets.empty()) {
            return;
        }

        std::vector<Species> sp_per_atom(nl.nAtoms(), Species::Anon());
        for (const auto& [sp, idxs] : nl.atoms_by_species) {
            for (size_t idx : idxs) {
                sp_per_atom[idx] = sp;
            }
        }

        if (!parallel || targets.size() <= 1) {
            Scratch scratch;
            std::vector<size_t> neigh_indices;
            std::vector<Vector3> neigh_r_ij;
            std::vector<double> desc_out;
            std::vector<double> grad_out;

            for (size_t atom_idx : targets) {
                evaluateAtomImpl(
                    atom_idx, nl, sp_per_atom, true, scratch, neigh_indices, neigh_r_ij, desc_out, grad_out
                );
                DynamicAtomEvaluation eval{
                    .atom_index = atom_idx,
                    .descriptor_value = desc_out.data(),
                    .n_neighbours = neigh_indices.size(),
                    .neighbour_atom_indices = neigh_indices.data(),
                    .neighbour_r_ij = neigh_r_ij.data(),
                    .grad_wrt_r_ij = grad_out.data(),
                };
                callback(eval);
            }
        } else {
            const size_t n_workers =
                std::min<size_t>(targets.size(), static_cast<size_t>(std::max(1, getNumThreads())));
            std::atomic<size_t> next_t{0};
            unseqForIndex(0, n_workers, [&](size_t) {
                Scratch scratch;
                std::vector<size_t> neigh_indices;
                std::vector<Vector3> neigh_r_ij;
                std::vector<double> desc_out;
                std::vector<double> grad_out;
                while (true) {
                    const size_t t = next_t.fetch_add(1, std::memory_order_relaxed);
                    if (t >= targets.size()) {
                        break;
                    }
                    evaluateAtomImpl(
                        targets[t], nl, sp_per_atom, true, scratch, neigh_indices, neigh_r_ij, desc_out, grad_out
                    );
                    DynamicAtomEvaluation eval{
                        .atom_index = targets[t],
                        .descriptor_value = desc_out.data(),
                        .n_neighbours = neigh_indices.size(),
                        .neighbour_atom_indices = neigh_indices.data(),
                        .neighbour_r_ij = neigh_r_ij.data(),
                        .grad_wrt_r_ij = grad_out.data(),
                    };
                    callback(eval);
                }
            });
        }
    }

    void SoapDescriptor::evaluateSingleCenter(
        int center_Z,
        const double* rel_xyz,
        const int* neigh_Z,
        size_t n_neigh,
        double* desc_out,
        SingleCenterWorkspace& ws
    ) const {
        if (!desc_out) {
            JGAP_LOG_AND_THROW("evaluateSingleCenter: desc_out must not be null");
        }
        if (n_neigh > 0 && (!rel_xyz || !neigh_Z)) {
            JGAP_LOG_AND_THROW("evaluateSingleCenter: rel_xyz and neigh_Z must not be null when n_neigh > 0");
        }

        ws.neighbors.clear();
        for (size_t i = 0; i < n_neigh; ++i) {
            const int z = neigh_Z[i];
            int s_idx = -1;
            if (z >= 0 && z < static_cast<int>(z_to_species_idx.size())) {
                s_idx = z_to_species_idx[static_cast<size_t>(z)];
            } else {
                for (size_t s = 0; s < n_species; ++s) {
                    if (neighbour_species_z[s] == z) {
                        s_idx = static_cast<int>(s);
                        break;
                    }
                }
            }
            if (s_idx < 0) {
                continue;
            }

            const double dx = rel_xyz[i * 3 + 0];
            const double dy = rel_xyz[i * 3 + 1];
            const double dz = rel_xyz[i * 3 + 2];
            const double r_sq = dx * dx + dy * dy + dz * dz;
            if (r_sq > 0.0 && r_sq < cutoff_sq) {
                ws.neighbors.push_back(SingleCenterWorkspace::FilteredNeigh{
                    r_sq, dx, dy, dz, static_cast<uint16_t>(s_idx)
                });
            }
        }

        evaluateFilteredNeighbors(center_Z, desc_out, ws);
    }

    void SoapDescriptor::evaluateSingleCenterLae(
        const double* cell_3x3,
        const int* pbc_3,
        const double* pos_3xn,
        const int* Z_n,
        size_t n_atoms,
        size_t center_idx_0based,
        double* desc_out,
        SingleCenterWorkspace& ws
    ) const {
        if (!pos_3xn || !Z_n || !desc_out) {
            JGAP_LOG_AND_THROW("evaluateSingleCenterLae: pos_3xn, Z_n, and desc_out must not be null");
        }
        if (center_idx_0based >= n_atoms) {
            JGAP_LOG_AND_THROW(
                "evaluateSingleCenterLae: center_idx_0based ({}) >= n_atoms ({})", center_idx_0based, n_atoms
            );
        }

        const bool pbc0 = pbc_3 && (pbc_3[0] != 0);
        const bool pbc1 = pbc_3 && (pbc_3[1] != 0);
        const bool pbc2 = pbc_3 && (pbc_3[2] != 0);
        const bool any_pbc = pbc0 || pbc1 || pbc2;

        double ax = 0.0, ay = 0.0, az = 0.0;
        double bx = 0.0, by = 0.0, bz = 0.0;
        double cx = 0.0, cy = 0.0, cz = 0.0;
        double r0x = 0.0, r0y = 0.0, r0z = 0.0;
        double r1x = 0.0, r1y = 0.0, r1z = 0.0;
        double r2x = 0.0, r2y = 0.0, r2z = 0.0;

        if (any_pbc) {
            if (!cell_3x3) {
                JGAP_LOG_AND_THROW("evaluateSingleCenterLae: cell_3x3 must not be null when PBC is enabled");
            }
            ax = cell_3x3[0]; ay = cell_3x3[1]; az = cell_3x3[2];
            bx = cell_3x3[3]; by = cell_3x3[4]; bz = cell_3x3[5];
            cx = cell_3x3[6]; cy = cell_3x3[7]; cz = cell_3x3[8];

            const double c0x = by * cz - bz * cy;
            const double c0y = bz * cx - bx * cz;
            const double c0z = bx * cy - by * cx;
            const double det = ax * c0x + ay * c0y + az * c0z;
            if (std::abs(det) <= 1e-12) {
                JGAP_LOG_AND_THROW("evaluateSingleCenterLae: singular 3x3 cell matrix (det={})", det);
            }
            const double inv_det = 1.0 / det;
            r0x = c0x * inv_det;
            r0y = c0y * inv_det;
            r0z = c0z * inv_det;
            r1x = (cy * az - cz * ay) * inv_det;
            r1y = (cz * ax - cx * az) * inv_det;
            r1z = (cx * ay - cy * ax) * inv_det;
            r2x = (ay * bz - az * by) * inv_det;
            r2y = (az * bx - ax * bz) * inv_det;
            r2z = (ax * by - ay * bx) * inv_det;
        }

        const double x0 = pos_3xn[center_idx_0based * 3 + 0];
        const double y0 = pos_3xn[center_idx_0based * 3 + 1];
        const double z0 = pos_3xn[center_idx_0based * 3 + 2];

        ws.neighbors.clear();
        for (size_t j = 0; j < n_atoms; ++j) {
            if (j == center_idx_0based) {
                continue;
            }
            const int z = Z_n[j];
            int s_idx = -1;
            if (z >= 0 && z < static_cast<int>(z_to_species_idx.size())) {
                s_idx = z_to_species_idx[static_cast<size_t>(z)];
            } else {
                for (size_t s = 0; s < n_species; ++s) {
                    if (neighbour_species_z[s] == z) {
                        s_idx = static_cast<int>(s);
                        break;
                    }
                }
            }
            if (s_idx < 0) {
                continue;
            }

            double dx = pos_3xn[j * 3 + 0] - x0;
            double dy = pos_3xn[j * 3 + 1] - y0;
            double dz = pos_3xn[j * 3 + 2] - z0;

            if (any_pbc) {
                const double w0 = pbc0 ? std::round(r0x * dx + r0y * dy + r0z * dz) : 0.0;
                const double w1 = pbc1 ? std::round(r1x * dx + r1y * dy + r1z * dz) : 0.0;
                const double w2 = pbc2 ? std::round(r2x * dx + r2y * dy + r2z * dz) : 0.0;
                if (w0 != 0.0 || w1 != 0.0 || w2 != 0.0) {
                    dx -= w0 * ax + w1 * bx + w2 * cx;
                    dy -= w0 * ay + w1 * by + w2 * cy;
                    dz -= w0 * az + w1 * bz + w2 * cz;
                }
            }

            const double r_sq = dx * dx + dy * dy + dz * dz;
            if (r_sq > 0.0 && r_sq < cutoff_sq) {
                ws.neighbors.push_back(SingleCenterWorkspace::FilteredNeigh{
                    r_sq, dx, dy, dz, static_cast<uint16_t>(s_idx)
                });
            }
        }

        evaluateFilteredNeighbors(Z_n[center_idx_0based], desc_out, ws);
    }

    void SoapDescriptor::evaluateFilteredNeighbors(
        int center_Z,
        double* desc_out,
        SingleCenterWorkspace& ws
    ) const {
        // Canonical sort by (r_sq, species, dx, dy, dz) so accumulation order is
        // bitwise deterministic under arbitrary neighbor/atom permutations.
        std::sort(
            ws.neighbors.begin(),
            ws.neighbors.end(),
            [](const SingleCenterWorkspace::FilteredNeigh& a, const SingleCenterWorkspace::FilteredNeigh& b) {
                if (a.r_sq != b.r_sq) return a.r_sq < b.r_sq;
                if (a.s_idx != b.s_idx) return a.s_idx < b.s_idx;
                if (a.dx != b.dx) return a.dx < b.dx;
                if (a.dy != b.dy) return a.dy < b.dy;
                return a.dz < b.dz;
            }
        );

        const size_t l_max = params.l_max;
        const size_t n_max = params.n_max;
        const size_t n_basis = r_basis.size();

        std::fill(ws.X_raw_r.begin(), ws.X_raw_r.end(), 0.0);
        std::fill(ws.X_raw_i.begin(), ws.X_raw_i.end(), 0.0);

        double* rf = ws.radial_fun.data();
        double* bess_vals = ws.bess_vals.data();
        double* bess_miller = ws.bess_miller.data();
        double* yr = ws.y_r.data();
        double* yi = ws.y_i.data();

        for (const auto& n : ws.neighbors) {
            const double r_ij = std::sqrt(n.r_sq);
            const double inv_r = 1.0 / r_ij;

            double f_cut = cos_cutoff.evaluateValue(r_ij);
            if (params.cutoff_dexp > 0) {
                const double r_ratio_pow = std::pow(r_ij / params.cutoff_scale, params.cutoff_dexp);
                f_cut *= norm_radial_decay * (1.0 + params.cutoff_rate) / (params.cutoff_rate + r_ratio_pow);
            }

            sh_workspace.evaluateUnitUpperTriangle(n.dx * inv_r, n.dy * inv_r, n.dz * inv_r, yr, yi);

            for (size_t b = 0; b < n_basis; ++b) {
                const double r_b = r_basis[b];
                const double arg_bess = 2.0 * alpha * r_ij * r_b;

                if (arg_bess < 1e-12) {
                    rf[b] = std::exp(-alpha * (r_b * r_b + n.r_sq));
                    for (size_t l = 1; l <= l_max; ++l) {
                        rf[l * n_basis + b] = 0.0;
                    }
                    continue;
                }

                const double diff = r_ij - r_b;
                const double sum = r_ij + r_b;
                const double exp_m = std::exp(-alpha * diff * diff);
                const double exp_p = std::exp(-alpha * sum * sum);
                const double inv_arg = 1.0 / arg_bess;
                const double i0 = 0.5 * (exp_m - exp_p) * inv_arg;

                if (arg_bess >= 1.0) {
                    double i_lm = 0.5 * (exp_m + exp_p) * inv_arg;
                    double i_l = i0;
                    rf[b] = i0;
                    for (size_t l = 1; l <= l_max; ++l) {
                        const double i_lp = i_lm - static_cast<double>(2 * l - 1) * i_l * inv_arg;
                        rf[l * n_basis + b] = i_lp;
                        i_lm = i_l;
                        i_l = i_lp;
                    }
                } else {
                    const size_t l_top = l_max + 24;
                    bess_miller[l_top + 1] = 0.0;
                    bess_miller[l_top] = 1e-100;
                    for (size_t l = l_top; l-- > 0;) {
                        bess_miller[l] =
                            bess_miller[l + 2] + static_cast<double>(2 * l + 1) * inv_arg * bess_miller[l + 1];
                    }
                    const double scale = i0 / bess_miller[0];
                    for (size_t l = 0; l <= l_max; ++l) {
                        rf[l * n_basis + b] = bess_miller[l] * scale;
                    }
                }
            }

            (void)bess_vals;
            const size_t s_base = static_cast<size_t>(n.s_idx) * n_lm_plus * n_basis;
            for (size_t l = 0; l <= l_max; ++l) {
                const double* rf_l = rf + l * n_basis;
                const size_t l0 = soap_math::SphericalHarmonicsWorkspace::lmPlusIndex(l, 0);

                // m = 0: imaginary component is identically 0
                {
                    const double w = f_cut * yr[l0];
                    double* dst_r = ws.X_raw_r.data() + s_base + l0 * n_basis;
                    for (size_t b = 0; b < n_basis; ++b) {
                        dst_r[b] += w * rf_l[b];
                    }
                }

                for (size_t m = 1; m <= l; ++m) {
                    const size_t lm_idx = l0 + m;
                    const double wr = f_cut * yr[lm_idx];
                    const double wi = f_cut * yi[lm_idx];
                    double* dst_r = ws.X_raw_r.data() + s_base + lm_idx * n_basis;
                    double* dst_i = ws.X_raw_i.data() + s_base + lm_idx * n_basis;
                    for (size_t b = 0; b < n_basis; ++b) {
                        const double r_val = rf_l[b];
                        dst_r[b] += wr * r_val;
                        dst_i[b] += wi * r_val;
                    }
                }
            }
        }

        // Apply linear radial orthogonalization transform once per (species, l, m)
        std::fill(ws.X_r.begin(), ws.X_r.end(), 0.0);
        std::fill(ws.X_i.begin(), ws.X_i.end(), 0.0);

        if (params.radial_basis == SoapRadialBasis::EquispacedGauss) {
            const double* eq = equispaced_transform.data();
            for (size_t s = 0; s < n_species; ++s) {
                const size_t s_raw_base = s * n_lm_plus * n_max;
                for (size_t l = 0; l <= l_max; ++l) {
                    const size_t m_cnt = l + 1;
                    const size_t l_off = ws.l_offsets[l];
                    const size_t l0 = soap_math::SphericalHarmonicsWorkspace::lmPlusIndex(l, 0);
                    double* xr_l = ws.X_r.data() + l_off + s * n_max * m_cnt;
                    double* xi_l = ws.X_i.data() + l_off + s * n_max * m_cnt;

                    for (size_t m = 0; m < m_cnt; ++m) {
                        const double* src_r = ws.X_raw_r.data() + s_raw_base + (l0 + m) * n_max;
                        const double* src_i = ws.X_raw_i.data() + s_raw_base + (l0 + m) * n_max;
                        for (size_t b = 0; b < n_max; ++b) {
                            const double sr = src_r[b];
                            const double si = src_i[b];
                            const double* eq_row = eq + b * n_max;
                            for (size_t a = 0; a < n_max; ++a) {
                                const double coeff = eq_row[a];
                                xr_l[a * m_cnt + m] += sr * coeff;
                                if (m > 0) {
                                    xi_l[a * m_cnt + m] += si * coeff;
                                }
                            }
                        }
                    }
                }
            }
        } else {
            for (size_t s = 0; s < n_species; ++s) {
                const size_t s_raw_base = s * n_lm_plus * n_basis;
                for (size_t l = 0; l <= l_max; ++l) {
                    const double* proj = qr_proj[l].data();
                    const size_t m_cnt = l + 1;
                    const size_t l_off = ws.l_offsets[l];
                    const size_t l0 = soap_math::SphericalHarmonicsWorkspace::lmPlusIndex(l, 0);
                    double* xr_l = ws.X_r.data() + l_off + s * n_max * m_cnt;
                    double* xi_l = ws.X_i.data() + l_off + s * n_max * m_cnt;

                    for (size_t a = 0; a < n_max; ++a) {
                        const double* p_row = proj + a * n_basis;
                        for (size_t m = 0; m < m_cnt; ++m) {
                            const double* src_r = ws.X_raw_r.data() + s_raw_base + (l0 + m) * n_basis;
                            double sum_r = 0.0;
                            for (size_t b = 0; b < n_basis; ++b) {
                                sum_r += src_r[b] * p_row[b];
                            }
                            xr_l[a * m_cnt + m] = sum_r;
                            if (m > 0) {
                                const double* src_i = ws.X_raw_i.data() + s_raw_base + (l0 + m) * n_basis;
                                double sum_i = 0.0;
                                for (size_t b = 0; b < n_basis; ++b) {
                                    sum_i += src_i[b] * p_row[b];
                                }
                                xi_l[a * m_cnt + m] = sum_i;
                            }
                        }
                    }
                }
            }
        }

        // Add central atom reference density at l=0, m=0
        const double y00 = 1.0 / std::sqrt(4.0 * std::numbers::pi);
        for (size_t s = 0; s < n_species; ++s) {
            if (params.central_reference_all_species || neighbour_species_z[s] == center_Z) {
                for (size_t a = 0; a < n_max; ++a) {
                    ws.X_r[s * n_max + a] += params.central_weight * central_radial_coeff[a] * y00;
                }
            }
        }

        // Power spectrum contraction using Hermitian symmetry Y_{l,-m} = (-1)^m Y_{l,m}*
        const size_t l_stride = l_max + 1;
        double norm_sq = 0.0;
        for (size_t p = 0; p < n_pairs; ++p) {
            const auto& pm = pair_meta[p];
            const double sym = pm.sym_factor;
            for (size_t l = 0; l <= l_max; ++l) {
                const size_t m_cnt = l + 1;
                const size_t off = ws.l_offsets[l];
                const double* xr_a = ws.X_r.data() + off + pm.ia * m_cnt;
                const double* xr_b = ws.X_r.data() + off + pm.jb * m_cnt;
                double dot = xr_a[0] * xr_b[0];
                if (m_cnt > 1) {
                    const double* xi_a = ws.X_i.data() + off + pm.ia * m_cnt;
                    const double* xi_b = ws.X_i.data() + off + pm.jb * m_cnt;
                    double m_sum = 0.0;
                    for (size_t m = 1; m < m_cnt; ++m) {
                        m_sum += xr_a[m] * xr_b[m] + xi_a[m] * xi_b[m];
                    }
                    dot += 2.0 * m_sum;
                }
                const double val = dot * tlpo_weights[l] * sym;
                desc_out[p * l_stride + l] = val;
                norm_sq += val * val;
            }
        }

        if (params.normalise && norm_sq > 0.0) {
            const double inv_norm = 1.0 / std::sqrt(norm_sq);
            for (size_t d = 0; d + 1 < dim; ++d) {
                desc_out[d] *= inv_norm;
            }
        }
        desc_out[dim - 1] = params.covariance_sigma0;
    }

}

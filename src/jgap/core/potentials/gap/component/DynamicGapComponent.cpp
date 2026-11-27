#include "DynamicGapComponent.hpp"

#include <Eigen/Dense>
#include <algorithm>
#include <cassert>
#include <mutex>

#include "jgap/core/UnseqFor.hpp"
#include "jgap/core/io/log/CurrentLogger.hpp"

namespace jgap {

    DynamicGapComponent::DynamicGapComponent(
        ValuePtr<DynamicDescriptorGenerator> descriptor_generator,
        ValuePtr<DynamicKernel> kernel,
        DynamicDescriptors sparse_points,
        const std::vector<double>& optional_coeffs
    ) :
        descriptor_generator(std::move(descriptor_generator)),
        kernel(std::move(kernel)),
        sparse_points(std::move(sparse_points)) {
        if (!this->descriptor_generator) {
            JGAP_LOG_AND_THROW("DynamicGapComponent requires a non-null descriptor_generator");
        }
        if (!this->kernel) {
            JGAP_LOG_AND_THROW("DynamicGapComponent requires a non-null kernel");
        }
        if (this->sparse_points.getDim() != this->descriptor_generator->getDim()) {
            JGAP_LOG_AND_THROW(
                "DynamicGapComponent sparse points dim ({}) does not match descriptor dim ({})",
                this->sparse_points.getDim(),
                this->descriptor_generator->getDim()
            );
        }
        if (!optional_coeffs.empty()) {
            this->setCoefficients(optional_coeffs);
        }
    }

    DynamicGapComponent::DynamicGapComponent(
        const ValuePtr<DynamicDescriptorGenerator>& descriptor_generator,
        const ValuePtr<DynamicKernel>& kernel,
        const DynamicSparsifier& sparsifier,
        const std::vector<Atoms>& training_data,
        const std::vector<double>& optional_coeffs
    ) :
        DynamicGapComponent(
            descriptor_generator,
            kernel,
            sparsifier.selectSparsePoints(getAllDescriptors(training_data, descriptor_generator)),
            optional_coeffs
        ) {}

    DynamicDescriptors DynamicGapComponent::getAllDescriptors(
        const std::vector<Atoms>& training_data, const ValuePtr<DynamicDescriptorGenerator>& descriptor_generator
    ) {
        const size_t dim = descriptor_generator->getDim();
        const double cutoff = descriptor_generator->getCutoffs().maxOverall();
        const size_t n_frames = training_data.size();
        if (n_frames == 0) {
            return DynamicDescriptors{0, dim};
        }

        std::vector<std::vector<double>> per_frame(n_frames);
        unseqForIndex(0, n_frames, [&](size_t i) {
            NeighbourLists nl(training_data[i], cutoff);
            auto descs = descriptor_generator->computeValues(nl);
            per_frame[i] = descs.getData();
        });

        size_t total_size = 0;
        for (const auto& v : per_frame) {
            total_size += v.size();
        }
        std::vector<double> all_data;
        all_data.reserve(total_size);
        for (const auto& v : per_frame) {
            all_data.insert(all_data.end(), v.begin(), v.end());
        }
        return DynamicDescriptors{std::move(all_data), dim};
    }

    std::optional<AtomicQuantities> DynamicGapComponent::covariate(const NeighbourLists& neighbour_list) const {
        const size_t M = nSparsePoints();
        const size_t D = descriptor_generator->getDim();
        if (M == 0) {
            return std::nullopt;
        }

        const DescriptorsView sparse_view(sparse_points.getData().data(), M, D);

        using EigenMatrixRow = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

        struct CovScratch {
            std::vector<double> k_buf;
            std::vector<double> grad_k_buf;
            EigenMatrixRow F_pair;
        };

        std::mutex pool_mtx;
        std::vector<CovScratch> scratch_pool;
        auto acquireScratch = [&]() -> CovScratch {
            std::lock_guard lock(pool_mtx);
            if (!scratch_pool.empty()) {
                CovScratch s = std::move(scratch_pool.back());
                scratch_pool.pop_back();
                return s;
            }
            return CovScratch{std::vector<double>(M), std::vector<double>(M * D), {}};
        };
        auto releaseScratch = [&](CovScratch&& s) {
            std::lock_guard lock(pool_mtx);
            scratch_pool.push_back(std::move(s));
        };

        std::optional<AtomicQuantities> result;
        std::mutex accum_mtx;

        descriptor_generator->evaluateAtoms(
            neighbour_list,
            [&](const DynamicAtomEvaluation& eval) {
                CovScratch sc = acquireScratch();
                if (sc.k_buf.size() != M) sc.k_buf.resize(M);
                if (sc.grad_k_buf.size() != M * D) sc.grad_k_buf.resize(M * D);

                kernel->batchValueAndGradient(sparse_view, eval.descriptor_value, sc.k_buf.data(), sc.grad_k_buf.data());

                if (eval.n_neighbours > 0) {
                    Eigen::Map<const EigenMatrixRow> G_q(
                        sc.grad_k_buf.data(), static_cast<Eigen::Index>(M), static_cast<Eigen::Index>(D)
                    );
                    Eigen::Map<const EigenMatrixRow> J_r(
                        eval.grad_wrt_r_ij,
                        static_cast<Eigen::Index>(3 * eval.n_neighbours),
                        static_cast<Eigen::Index>(D)
                    );
                    sc.F_pair.noalias() = G_q * J_r.transpose();
                }

                {
                    std::lock_guard lock(accum_mtx);
                    if (!result.has_value()) {
                        result.emplace(M, neighbour_list.nAtoms());
                    }
                    for (size_t m = 0; m < M; ++m) {
                        result->energy(m) += sc.k_buf[m];
                    }
                    if (eval.n_neighbours > 0) {
                        for (size_t m = 0; m < M; ++m) {
                            Vector3 sum_f1{0.0, 0.0, 0.0};
                            for (size_t n = 0; n < eval.n_neighbours; ++n) {
                                const Vector3 f_ij{
                                    -sc.F_pair(static_cast<Eigen::Index>(m), static_cast<Eigen::Index>(3 * n + 0)),
                                    -sc.F_pair(static_cast<Eigen::Index>(m), static_cast<Eigen::Index>(3 * n + 1)),
                                    -sc.F_pair(static_cast<Eigen::Index>(m), static_cast<Eigen::Index>(3 * n + 2)),
                                };
                                result->force(m, eval.neighbour_atom_indices[n]) += f_ij;
                                sum_f1 += f_ij;
                                result->virials(m) += Virials::dyadic(eval.neighbour_r_ij[n], f_ij);
                            }
                            result->force(m, eval.atom_index) -= sum_f1;
                        }
                    }
                }

                releaseScratch(std::move(sc));
            },
            /*parallel=*/true
        );

        return result;
    }

    AtomicQuantity DynamicGapComponent::energy(const NeighbourLists& neighbour_list) const {
        assert(neighbour_list.getCutoff() >= getCutoffs().maxOverall());
        const size_t M = nSparsePoints();
        const size_t D = descriptor_generator->getDim();
        const auto& coeffs = getCoefficients();
        assert(coeffs.size() == M);

        AtomicQuantity total(neighbour_list.nAtoms());
        if (M == 0) {
            return total;
        }

        const DescriptorsView sparse_view(sparse_points.getData().data(), M, D);

        using EigenMatrixRow = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
        using EigenVector = Eigen::Matrix<double, Eigen::Dynamic, 1>;

        struct EnergyScratch {
            std::vector<double> w_q;
            EigenVector f_pair;
        };

        std::mutex pool_mtx;
        std::vector<EnergyScratch> scratch_pool;
        auto acquireScratch = [&]() -> EnergyScratch {
            std::lock_guard lock(pool_mtx);
            if (!scratch_pool.empty()) {
                EnergyScratch s = std::move(scratch_pool.back());
                scratch_pool.pop_back();
                return s;
            }
            return EnergyScratch{std::vector<double>(D), {}};
        };
        auto releaseScratch = [&](EnergyScratch&& s) {
            std::lock_guard lock(pool_mtx);
            scratch_pool.push_back(std::move(s));
        };

        std::mutex accum_mtx;
        descriptor_generator->evaluateAtoms(
            neighbour_list,
            [&](const DynamicAtomEvaluation& eval) {
                EnergyScratch sc = acquireScratch();
                if (sc.w_q.size() != D) sc.w_q.resize(D);

                double atom_energy = 0.0;
                kernel->batchEnergyAndWeightedGrad(
                    sparse_view, coeffs.data(), eval.descriptor_value, atom_energy, sc.w_q.data()
                );

                Virials atom_virials{};
                Vector3 sum_f1{0.0, 0.0, 0.0};

                if (eval.n_neighbours > 0) {
                    Eigen::Map<const EigenMatrixRow> J_r(
                        eval.grad_wrt_r_ij,
                        static_cast<Eigen::Index>(3 * eval.n_neighbours),
                        static_cast<Eigen::Index>(D)
                    );
                    Eigen::Map<const EigenVector> w_vec(sc.w_q.data(), static_cast<Eigen::Index>(D));
                    sc.f_pair.noalias() = J_r * w_vec;

                    for (size_t n = 0; n < eval.n_neighbours; ++n) {
                        const Vector3 f_ij{
                            -sc.f_pair[static_cast<Eigen::Index>(3 * n + 0)],
                            -sc.f_pair[static_cast<Eigen::Index>(3 * n + 1)],
                            -sc.f_pair[static_cast<Eigen::Index>(3 * n + 2)],
                        };
                        sum_f1 += f_ij;
                        atom_virials += Virials::dyadic(eval.neighbour_r_ij[n], f_ij);
                    }
                }

                {
                    std::lock_guard lock(accum_mtx);
                    total.value += atom_energy;
                    total.virials += atom_virials;
                    if (eval.n_neighbours > 0) {
                        for (size_t n = 0; n < eval.n_neighbours; ++n) {
                            const Vector3 f_ij{
                                -sc.f_pair[static_cast<Eigen::Index>(3 * n + 0)],
                                -sc.f_pair[static_cast<Eigen::Index>(3 * n + 1)],
                                -sc.f_pair[static_cast<Eigen::Index>(3 * n + 2)],
                            };
                            total.forces[eval.neighbour_atom_indices[n]] += f_ij;
                        }
                        total.forces[eval.atom_index] -= sum_f1;
                    }
                }

                releaseScratch(std::move(sc));
            },
            /*parallel=*/true
        );

        return total;
    }

    Matrix<RowMajor> DynamicGapComponent::K_MM() const {
        const size_t M = nSparsePoints();
        const size_t D = descriptor_generator->getDim();
        Matrix<RowMajor> result(M, M);
        if (M > 0) {
            const DescriptorsView sparse_view(sparse_points.getData().data(), M, D);
            kernel->computeK_MM(sparse_view, result);
        }
        return result;
    }

    std::set<Species> DynamicGapComponent::nonZeroCovarianceFor() const {
        auto central = descriptor_generator->getCentralSpecies();
        if (!central.empty()) {
            return central;
        }
        return descriptor_generator->getAllSpecies();
    }

    void DynamicGapComponent::tabulate(TabulationData&) const {
        JGAP_LOG_AND_THROW(
            "Tabulation is not supported for high-dimensional DynamicGapComponent (e.g. SOAP)"
        );
    }

}

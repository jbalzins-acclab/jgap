// Example: fit a 2b+3b+4b+EAM GAP with 4-body components (FourBodyGapComponent + Distances4bTransformation),
// serialize it to <output_prefix>.jgap.h5, and evaluate predictions.
//
// Usage: four_body_fit <training.xyz> <output_prefix> [screened_coulomb_dataset_file] [--ram-limit <gb>]
//   writes <output_prefix>.jgap.h5 (the serialized potential).

#include <chrono>
#include <iostream>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "jgap/core/atomic/species/composition/Species2Sorted.hpp"
#include "jgap/core/atomic/species/composition/Species3AtomicSorted.hpp"
#include "jgap/core/atomic/species/composition/Species4AtomicSorted.hpp"
#include "jgap/core/fit/gap/regularization/PerConfigTypeRegularizationRules.hpp"
#include "jgap/core/fit/gap/regularization/ScaledRegularizationRules.hpp"
#include "jgap/core/potentials/gap/component/FourBodyGapComponent.hpp"
#include "jgap/impl/fit/gap/ElementIncrementalQRGapFit.hpp"
#include "jgap/impl/transform/manybody/ThreeBodySum.hpp"
#include "jgap/impl/transform/manybody/TwoBodySum.hpp"
#include "jgap/impl/transform/nbody/3b/MeamTransformation.hpp"
#include "jgap/impl/transform/nbody/4b/Distances4bTransformation.hpp"
#include "jgap/jgap.hpp"

using namespace jgap;
using namespace jgap::utils;

int main(int argc, char** argv) {
    CurrentLogger::initDefault({.stdout_log_debug = true});

    std::vector<std::string> positional_args;
    double ram_limit_gb = 2.0;
    double cutoff4 = 2.9;
    double cutoff4_width = 0.4;
    size_t n_sparse4 = 300;
    double force_fraction = 0.01;
    double force_min = 0.01;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--ram-limit" && i + 1 < argc) {
            ram_limit_gb = std::stod(argv[++i]);
        } else if (arg.starts_with("--ram-limit=")) {
            ram_limit_gb = std::stod(arg.substr(12));
        } else if (arg.starts_with("ram_limit=")) {
            ram_limit_gb = std::stod(arg.substr(10));
        } else if (arg == "--cutoff4" && i + 1 < argc) {
            cutoff4 = std::stod(argv[++i]);
        } else if (arg.starts_with("--cutoff4=")) {
            cutoff4 = std::stod(arg.substr(10));
        } else if (arg == "--cutoff4-width" && i + 1 < argc) {
            cutoff4_width = std::stod(argv[++i]);
        } else if (arg.starts_with("--cutoff4-width=")) {
            cutoff4_width = std::stod(arg.substr(16));
        } else if (arg == "--n-sparse4" && i + 1 < argc) {
            n_sparse4 = std::stoul(argv[++i]);
        } else if (arg.starts_with("--n-sparse4=")) {
            n_sparse4 = std::stoul(arg.substr(12));
        } else if ((arg == "--f" || arg == "--force-fraction") && i + 1 < argc) {
            force_fraction = std::stod(argv[++i]);
        } else if (arg.starts_with("--f=")) {
            force_fraction = std::stod(arg.substr(4));
        } else if (arg.starts_with("--force-fraction=")) {
            force_fraction = std::stod(arg.substr(17));
        } else if ((arg == "--f-min" || arg == "--force-min") && i + 1 < argc) {
            force_min = std::stod(argv[++i]);
        } else if (arg.starts_with("--f-min=")) {
            force_min = std::stod(arg.substr(8));
        } else if (arg.starts_with("--force-min=")) {
            force_min = std::stod(arg.substr(12));
        } else if (arg == "-h" || arg == "--help") {
            std::cout << "Usage: " << argv[0]
                      << " <training.xyz> <output_prefix> [screened_coulomb_dataset_file] [options]\n"
                      << "  --ram-limit <gb>        RAM limit in GB for ElementIncrementalQRGapFit (default: 2.0)\n"
                      << "  --cutoff4 <r_cut>       4-body cutoff in Å (default: 2.9, 1st NN only)\n"
                      << "  --cutoff4-width <w>     4-body cutoff transition width in Å (default: 0.4)\n"
                      << "  --n-sparse4 <n>         Number of 4-body sparse points (default: 300)\n"
                      << "  --f <f>                 Force fraction f for ScaledRegularizationRules (default: 0.01)\n"
                      << "  --f-min <F_min>         Minimum force threshold F_min in eV/Å (default: 0.01)\n";
            return 0;
        } else {
            positional_args.push_back(arg);
        }
    }

    if (positional_args.size() < 2 || positional_args.size() > 3) {
        std::cerr << "Usage: " << argv[0]
                  << " <training.xyz> <output_prefix> [screened_coulomb_dataset_file] [options]\n";
        return 1;
    }
    const std::string training_file = positional_args[0];
    const std::string output_prefix = positional_args[1];
    const std::optional<std::string> screened_coulomb_dataset_file =
        (positional_args.size() == 3) ? std::optional<std::string>{positional_args[2]} : std::nullopt;

    const auto start = std::chrono::steady_clock::now();

    JGAP_LOG_INFO(
        "Four-body GAP fit on {} using ElementIncrementalQRGapFit (RAM limit: {} GB, cutoff4: {} Å, width: {} Å, n_sparse4: {})",
        training_file, ram_limit_gb, cutoff4, cutoff4_width, n_sparse4
    );
    auto training_data = Atoms::readAtoms(training_file);

    const size_t seed = 120;

    // 2-body parameters
    const double cutoff2 = 5.2;
    const double cutoff2_width = 1.0;
    const size_t n_sparse2 = 20;

    // EAM parameters
    const auto eam_pf = FSGenPairFunction(cutoff2, 3.0);
    const size_t eam_n_sparse = 20;

    // MEAM parameters
    const double meam_cutoff = 4.0;
    const double meam_cutoff_width = 0.6;
    const size_t meam_n_sparse = 50;

    // 3-body parameters (temporarily disabled)
    const double cutoff3 = 4.0;
    const double cutoff3_width = 0.6;
    const size_t n_sparse3 = 0;

    // Discover species from training data
    std::set<Species> elements;
    for (const auto& atoms: training_data) {
        for (const auto& s: atoms.getSpecies()) {
            elements.insert(s);
        }
    }

    GapPotential potential;

    // ====================================================================================
    // 1. 2-Body Components with SquaredExpKernel
    // ====================================================================================
    if (n_sparse2 > 0) {
        auto trans2 = PairDistanceTransformation(CosCutoff(cutoff2, cutoff2_width));
        auto kernel2 = SquaredExpKernel<1, 1>(10.0, {1.0});
        auto sparsifier2 = HistogramUniformSparsifier<2>(seed, n_sparse2, std::array{true, false});

        std::set<Species2Sorted> pairs;
        for (const auto& atoms: training_data) {
            NeighbourLists nl(atoms, cutoff2);
            auto sets = Species2Sorted::getAll(nl);
            pairs.insert(sets.begin(), sets.end());
        }
        for (const auto& pair: pairs) {
            potential.addComponent(
                TwoBodyGapComponent<2, SquaredExpKernel<1, 1>>(pair, trans2, kernel2, sparsifier2, training_data)
            );
        }
    }

    // ====================================================================================
    // 2. ManyBodyGapComponent with EAM Pair Function and SquaredExpKernel
    // ====================================================================================
    if (eam_n_sparse > 0) {
        auto kernel_eam = SquaredExpKernel<1, 0>(1.0, {1.0});
        auto sparsifier_eam =
            HistogramUniformSparsifier<1>(seed, eam_n_sparse, std::nullopt, std::nullopt, Descriptor<1>{0.05});

        for (const auto& central: elements) {
            auto aggregator = std::make_unique<TwoBodySum<1>>(central);
            for (const auto& contributor: elements) {
                aggregator->extend({central, contributor}, eam_pf);
            }
            potential.addComponent(
                ManyBodyGapComponent<1, SquaredExpKernel<1, 0>>(
                    ValuePtr<NBodyAggregator<1>>(std::move(aggregator)), kernel_eam, sparsifier_eam, training_data
                )
            );
        }
    }

    // ====================================================================================
    // 3. ManyBodyGapComponent with MEAM (ThreeBodySum + MeamTransformation)
    // ====================================================================================
    if (meam_n_sparse > 0) {
        const ValuePtr<CutoffFunction> meam_cutoff_fn = CosCutoff(meam_cutoff, meam_cutoff_width);
        const ValuePtr<MeamTransformation> meam_trans = MeamTransformation(meam_cutoff_fn);
        const auto meam_kernel = SquaredExpKernel<3, 0>(1.0, {1.0, 1.0, 1.0});
        const HistogramUniformSparsifier<3> meam_sparsifier(
            seed, meam_n_sparse, std::nullopt, std::array<size_t, 3>{12, 12, 12}
        );

        for (const auto& central: elements) {
            auto meam_aggregator = std::make_unique<ThreeBodySum<3>>(central);
            for (const auto& c1: elements) {
                for (const auto& c2: elements) {
                    meam_aggregator->extend({central, c1, c2}, meam_trans);
                }
            }
            potential.addComponent(
                ManyBodyGapComponent<3, SquaredExpKernel<3, 0>>(
                    ValuePtr<NBodyAggregator<3>>(std::move(meam_aggregator)), meam_kernel, meam_sparsifier, training_data
                )
            );
        }
    }

    // ====================================================================================
    // 4. 3-Body Components with SquaredExpKernel (disabled)
    // ====================================================================================
    if (n_sparse3 > 0) {
        auto trans3 = Angle3bTransformation(CosCutoff(cutoff3, cutoff3_width));
        auto kernel3 = SquaredExpKernel<3, 1>(1.0, {1.0, 1.0, 1.0});
        auto sparsifier3 = HistogramUniformSparsifier<4>(seed, n_sparse3, std::array{true, true, true, false});

        std::set<Species3AtomicSorted> triplets;
        for (const auto& atoms: training_data) {
            NeighbourLists nl(atoms, cutoff3);
            auto sets = Species3AtomicSorted::getAll(nl);
            triplets.insert(sets.begin(), sets.end());
        }
        for (const auto& triplet: triplets) {
            potential.addComponent(
                ThreeBodyGapComponent<4, SquaredExpKernel<3, 1>>(triplet, trans3, kernel3, sparsifier3, training_data)
            );
        }
    }

    // ====================================================================================
    // 5. 4-Body Components with Distances4bTransformation and SquaredExpKernel
    // ====================================================================================
    if (n_sparse4 > 0) {
        auto trans4 = Distances4bTransformation(CosCutoff(cutoff4, cutoff4_width));
        auto kernel4 = SquaredExpKernel<6, 1>(0.8, {1.0, 1.0, 1.0, 1.0, 1.0, 1.0});
        auto sparsifier4 = HistogramUniformSparsifier<7>(
            seed, n_sparse4, std::array<bool, 7>{true, true, true, true, true, true, false},
            std::array<size_t, 7>{5, 5, 5, 5, 5, 5, 1}
        );

        std::set<Species4AtomicSorted> quads;
        for (const auto& atoms: training_data) {
            NeighbourLists nl(atoms, cutoff4);
            auto sets = Species4AtomicSorted::getAll(nl);
            quads.insert(sets.begin(), sets.end());
        }
        for (const auto& quad: quads) {
            potential.addComponent(
                FourBodyGapComponent<7, SquaredExpKernel<6, 1>>(quad, trans4, kernel4, sparsifier4, training_data)
            );
        }
    }

    // External potentials
    IsolatedAtomPotential isolated_atom_pot{training_data};
    ScreenedCoulombPotential sc_pot = screened_coulomb_dataset_file
                                          ? ScreenedCoulombPotential{*screened_coulomb_dataset_file, training_data}
                                          : ScreenedCoulombPotential{training_data};

    CompositePotential external{{
        {"isolated", isolated_atom_pot},
        {"screened_coulomb", sc_pot},
    }};

    potential.optional_external_potential = external;

    // Fit with ElementIncrementalQRGapFit using ScaledRegularizationRules (DOI: 10.1063/5.0013826)
    ElementIncrementalQRGapFit fitter(ram_limit_gb);
    PerConfigTypeRegularizationRules base_rules{PerConfigTypeSigmas(0.001, 0.0001, 0.02, 0.002)};
    ScaledRegularizationRules regularization_rules{base_rules, force_fraction, force_min};
    auto sigmas = regularization_rules.determineForAll(training_data);
    fitter.fit(potential, training_data, sigmas);

    const std::string potential_file = output_prefix + ".jgap.h5";
    SerializationRegistry<Potential>::serialize(potential, potential_file);
    JGAP_LOG_INFO("Saved fitted 4-body potential to {}", potential_file);

    // Quick verification of energy prediction on first training structure
    if (!training_data.empty()) {
        auto pred = potential.calculateEnergy(training_data[0]);
        JGAP_LOG_INFO("Verification: Energy for 1st frame = {:.6f} eV", pred.value);
    }

    std::cout << "Execution time: " << formatDuration(elapsedMillisSince(start)) << std::endl;
    return 0;
}

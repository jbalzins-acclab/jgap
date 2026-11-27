#ifndef JGAP_CLUSTER4EXPANSION_HPP
#define JGAP_CLUSTER4EXPANSION_HPP

#include <vector>

#include "ClusterPermutationMode.hpp"
#include "jgap/core/atomic/geometry/Cluster4.hpp"
#include "jgap/core/atomic/neighbours/NeighbourLists.hpp"
#include "jgap/core/atomic/species/composition/Species4AtomicSorted.hpp"
#include "jgap/utils/Utils.hpp"

namespace jgap {

    class Cluster4Expansion {
    public:
        static constexpr double ClusterPermutationsAvailable = 6.0;

        Cluster4Expansion(
            const Species4AtomicSorted& species_set,
            ClusterPermutationMode mode = ClusterPermutationMode::PermuteSameSpeciesNodes
        ) :
            species_set(species_set),
            mode(mode),
            factor(
                (mode == ClusterPermutationMode::NoNodePermutation)
                    ? static_cast<double>(ClusterPermutationsAvailable)
                    : (
                        (species_set.nodes[0] == species_set.nodes[1] && species_set.nodes[1] == species_set.nodes[2])
                            ? 1.0
                            : ((species_set.nodes[0] == species_set.nodes[1] || species_set.nodes[1] == species_set.nodes[2])
                                   ? 3.0
                                   : static_cast<double>(ClusterPermutationsAvailable))
                    )
            ) {}

        double getPermutationReductionFactor() const { return factor; }

        ClusterPermutationMode getMode() const { return mode; }

        bool forEach(size_t atom_index, const NeighbourLists& neighbour_list, Cluster4Callback auto&& callback) const {
            const Species species1 = species_set.nodes[0];
            const Species species2 = species_set.nodes[1];
            const Species species3 = species_set.nodes[2];

            // Case 1: species1 == species2 && species2 == species3 (all 3 identical)
            if (species1 == species2 && species2 == species3) {
                const auto sep_list_it = neighbour_list.neighbours_per_atom[atom_index].find(species1);
                if (sep_list_it == neighbour_list.neighbours_per_atom[atom_index].end()) return false;
                const auto& sep_list = sep_list_it->second;
                if (sep_list.size() < 3) return false;

                bool found = false;
                for (auto it1 = sep_list.begin(); it1 != sep_list.end(); ++it1) {
                    for (auto it2 = std::next(it1); it2 != sep_list.end(); ++it2) {
                        for (auto it3 = std::next(it2); it3 != sep_list.end(); ++it3) {
                            found = true;
                            callback(makeCluster(atom_index, *it1, *it2, *it3));
                            if (mode != ClusterPermutationMode::NoNodePermutation) {
                                callback(makeCluster(atom_index, *it1, *it3, *it2));
                                callback(makeCluster(atom_index, *it2, *it1, *it3));
                                callback(makeCluster(atom_index, *it2, *it3, *it1));
                                callback(makeCluster(atom_index, *it3, *it1, *it2));
                                callback(makeCluster(atom_index, *it3, *it2, *it1));
                            }
                        }
                    }
                }
                return found;
            }

            // Case 2: species1 == species2 && species2 != species3 (first 2 same, 3rd different)
            if (species1 == species2 && species2 != species3) {
                const auto sep_list12_it = neighbour_list.neighbours_per_atom[atom_index].find(species1);
                if (sep_list12_it == neighbour_list.neighbours_per_atom[atom_index].end()) return false;
                const auto sep_list3_it = neighbour_list.neighbours_per_atom[atom_index].find(species3);
                if (sep_list3_it == neighbour_list.neighbours_per_atom[atom_index].end()) return false;

                const auto& sep_list12 = sep_list12_it->second;
                const auto& sep_list3 = sep_list3_it->second;
                if (sep_list12.size() < 2 || sep_list3.empty()) return false;

                bool found = false;
                for (auto it1 = sep_list12.begin(); it1 != sep_list12.end(); ++it1) {
                    for (auto it2 = std::next(it1); it2 != sep_list12.end(); ++it2) {
                        for (const auto& n3 : sep_list3) {
                            found = true;
                            callback(makeCluster(atom_index, *it1, *it2, n3));
                            if (mode != ClusterPermutationMode::NoNodePermutation) {
                                callback(makeCluster(atom_index, *it2, *it1, n3));
                            }
                        }
                    }
                }
                return found;
            }

            // Case 3: species1 != species2 && species2 == species3 (first different, last 2 same)
            if (species1 != species2 && species2 == species3) {
                const auto sep_list1_it = neighbour_list.neighbours_per_atom[atom_index].find(species1);
                if (sep_list1_it == neighbour_list.neighbours_per_atom[atom_index].end()) return false;
                const auto sep_list23_it = neighbour_list.neighbours_per_atom[atom_index].find(species2);
                if (sep_list23_it == neighbour_list.neighbours_per_atom[atom_index].end()) return false;

                const auto& sep_list1 = sep_list1_it->second;
                const auto& sep_list23 = sep_list23_it->second;
                if (sep_list1.empty() || sep_list23.size() < 2) return false;

                bool found = false;
                for (const auto& n1 : sep_list1) {
                    for (auto it2 = sep_list23.begin(); it2 != sep_list23.end(); ++it2) {
                        for (auto it3 = std::next(it2); it3 != sep_list23.end(); ++it3) {
                            found = true;
                            callback(makeCluster(atom_index, n1, *it2, *it3));
                            if (mode != ClusterPermutationMode::NoNodePermutation) {
                                callback(makeCluster(atom_index, n1, *it3, *it2));
                            }
                        }
                    }
                }
                return found;
            }

            // Case 4: species1 != species2 && species2 != species3 && species1 != species3 (all 3 different)
            {
                const auto sep_list1_it = neighbour_list.neighbours_per_atom[atom_index].find(species1);
                if (sep_list1_it == neighbour_list.neighbours_per_atom[atom_index].end()) return false;
                const auto sep_list2_it = neighbour_list.neighbours_per_atom[atom_index].find(species2);
                if (sep_list2_it == neighbour_list.neighbours_per_atom[atom_index].end()) return false;
                const auto sep_list3_it = neighbour_list.neighbours_per_atom[atom_index].find(species3);
                if (sep_list3_it == neighbour_list.neighbours_per_atom[atom_index].end()) return false;

                const auto& sep_list1 = sep_list1_it->second;
                const auto& sep_list2 = sep_list2_it->second;
                const auto& sep_list3 = sep_list3_it->second;
                if (sep_list1.empty() || sep_list2.empty() || sep_list3.empty()) return false;

                bool found = false;
                for (const auto& n1 : sep_list1) {
                    for (const auto& n2 : sep_list2) {
                        for (const auto& n3 : sep_list3) {
                            found = true;
                            callback(makeCluster(atom_index, n1, n2, n3));
                        }
                    }
                }
                return found;
            }
        }

        bool forEach(const NeighbourLists& neighbour_list, Cluster4Callback auto&& callback) const {
            const auto it = neighbour_list.atoms_by_species.find(species_set.root);
            if (it == neighbour_list.atoms_by_species.end()) return false;

            bool found = false;
            for (size_t atom_index: it->second) {
                found |= forEach(atom_index, neighbour_list, callback);
            }
            return found;
        }

        std::vector<Cluster4> expand(size_t atom_index, const NeighbourLists& neighbour_list) const {
            std::vector<Cluster4> result;
            forEach(atom_index, neighbour_list, [&](const Cluster4& cluster) { result.emplace_back(cluster); });
            return result;
        }

        std::vector<Cluster4> expand(const NeighbourLists& neighbour_list) const {
            std::vector<Cluster4> result;
            forEach(neighbour_list, [&](const Cluster4& cluster) { result.emplace_back(cluster); });
            return result;
        }

        Species4AtomicSorted getSpecies() const { return species_set; }

    private:
        static Cluster4 makeCluster(
            size_t atom_index,
            const NeighbourData& n1,
            const NeighbourData& n2,
            const NeighbourData& n3
        ) {
            return Cluster4{
                .idx0 = atom_index,
                .idx1 = n1.neighbour_index,
                .idx2 = n2.neighbour_index,
                .idx3 = n3.neighbour_index,
                .separation01 = n1.separation,
                .separation02 = n2.separation,
                .separation03 = n3.separation,
                .separation12 = Separation(n1.separation.vec(), n2.separation.vec()),
                .separation13 = Separation(n1.separation.vec(), n3.separation.vec()),
                .separation23 = Separation(n2.separation.vec(), n3.separation.vec())
            };
        }

        Species4AtomicSorted species_set;
        ClusterPermutationMode mode;
        double factor;
    };
}

#endif

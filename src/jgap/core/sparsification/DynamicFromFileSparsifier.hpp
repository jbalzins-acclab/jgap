#ifndef JGAP_DYNAMICFROMFILESPARSIFIER_HPP
#define JGAP_DYNAMICFROMFILESPARSIFIER_HPP

#include <fstream>
#include <string>
#include <vector>

#include "DynamicSparsifier.hpp"
#include "jgap/core/io/log/CurrentLogger.hpp"

namespace jgap {

    /// @brief Loads sparse points for runtime-dimension descriptors from a whitespace-separated text file.
    class DynamicFromFileSparsifier final : public DynamicSparsifier {
    public:
        explicit DynamicFromFileSparsifier(std::string filename) : filename(std::move(filename)) {}

        DynamicDescriptors selectSparsePoints(const DynamicDescriptors& descriptors) const override {
            const size_t dim = descriptors.getDim();
            if (dim == 0) {
                JGAP_LOG_AND_THROW("Cannot load sparse points for 0-dimensional descriptor");
            }
            return loadFromFile(filename, dim);
        }

        static DynamicDescriptors loadFromFile(const std::string& path, size_t dim) {
            std::ifstream file(path);
            if (!file.is_open()) {
                JGAP_LOG_AND_THROW("Could not open sparse points file: {}", path);
            }

            std::vector<double> all_numbers;
            double num = 0.0;
            while (file >> num) {
                all_numbers.push_back(num);
            }

            if (all_numbers.size() % dim != 0) {
                JGAP_LOG_AND_THROW(
                    "The number of values in '{}' ({}) is not divisible by descriptor dimension ({})",
                    path,
                    all_numbers.size(),
                    dim
                );
            }

            return DynamicDescriptors{std::move(all_numbers), dim};
        }

    private:
        std::string filename;
    };

}

#endif

#ifndef LMC_LMC_PRED_INCLUDE_CLUSTERUTILITY_H_
#define LMC_LMC_PRED_INCLUDE_CLUSTERUTILITY_H_
// Reading the blocks of a coefficient file of "format": 2, shared by LatticeEnergyPredictor and
// VacancyMigrationPredictor. Every function throws std::runtime_error with the name of the file for a malformed one.
#include "LatticeFrame.h"

#include <array>
#include <cstdint>
#include <nlohmann/json.hpp>
#include <stdexcept>
#include <string>
#include <vector>

namespace pred {
// The sites of a cluster in units of half the lattice constant.
using Cluster = std::vector<Offset>;
// Most sites a cluster of the file may have.
inline constexpr size_t kMaxClusterSize = 6;

// Runs `read` and turns the errors of the JSON library (a missing key, a wrong type) into std::runtime_error.
template<class F>
auto ReadChecked(const std::string &filename, F &&read) {
  try {
    return read();
  } catch (const nlohmann::json::exception &error) {
    throw std::runtime_error(filename + ": malformed coefficient file: " + error.what());
  }
}

[[nodiscard]] nlohmann::json ReadJsonFile(const std::string &filename);
// The block of a file of "format": 2.
[[nodiscard]] const nlohmann::json &RequireBlock(const nlohmann::json &file, const std::string &block,
                                                 const std::string &filename);
[[nodiscard]] const nlohmann::json &RequireArray(const nlohmann::json &object, const std::string &key,
                                                 const std::string &what);
// "sites" of an orbit: whole coordinates of sites of the FCC lattice, none twice.
[[nodiscard]] Cluster ReadCluster(const nlohmann::json &orbit, const std::string &filename);
// "species" of a block; fills code_of (by hash value of an element & 0xFF, 0xFF for the others) with the positions.
[[nodiscard]] std::vector<std::string> ReadSpecies(const nlohmann::json &block, const std::string &what,
                                                   std::array<uint8_t, 256> &code_of);
// A table of weights for every decoration of a cluster of `size` sites with `num_species` species.
[[nodiscard]] std::vector<double> ReadTable(const nlohmann::json &weights, size_t num_species, size_t size,
                                            const std::string &what);
// permutation[i] = j where image[i] == cluster[j], or nothing if the image is not the same set of sites.
[[nodiscard]] std::vector<size_t> PermutationOnto(const Cluster &cluster, const Cluster &image);
// A table has to give the same weight to decorations that a permutation of the sites maps onto each other.
void CheckSymmetryOfTable(const std::vector<std::vector<size_t>> &permutations, const std::vector<double> &weights,
                          size_t num_species, const std::string &what);
}    // namespace pred
#endif    //LMC_LMC_PRED_INCLUDE_CLUSTERUTILITY_H_

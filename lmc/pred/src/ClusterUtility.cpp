#include "ClusterUtility.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <set>

namespace pred {
nlohmann::json ReadJsonFile(const std::string &filename) {
  std::ifstream ifs(filename, std::ifstream::in);
  if (!ifs) {
    throw std::runtime_error("Cannot open " + filename);
  }
  return ReadChecked(filename, [&]() { return nlohmann::json::parse(ifs); });
}

const nlohmann::json &RequireBlock(const nlohmann::json &file, const std::string &block, const std::string &filename) {
  if (!file.is_object() || !file.contains("format") || !file.at("format").is_number_integer() ||
      file.at("format").get<int>() != 2) {
    throw std::runtime_error(filename + ": not a coefficient file of \"format\": 2");
  }
  if (!file.contains(block) || !file.at(block).is_object()) {
    throw std::runtime_error(filename + ": no block \"" + block + "\"");
  }
  return file.at(block);
}

const nlohmann::json &RequireArray(const nlohmann::json &object, const std::string &key, const std::string &what) {
  if (!object.contains(key) || !object.at(key).is_array()) {
    throw std::runtime_error(what + " needs the list \"" + key + "\"");
  }
  return object.at(key);
}

Cluster ReadCluster(const nlohmann::json &orbit, const std::string &filename) {
  Cluster cluster;
  for (const auto &site : RequireArray(orbit, "sites", filename + ": an orbit")) {
    if (!site.is_array() || site.size() != 3) {
      throw std::runtime_error(filename + ": a site of a cluster needs three whole coordinates");
    }
    const Offset offset{site.at(0).get<int>(), site.at(1).get<int>(), site.at(2).get<int>()};
    if ((offset[0] + offset[1] + offset[2]) % 2 != 0) {
      throw std::runtime_error(filename + ": the site (" + std::to_string(offset[0]) + ", " +
                               std::to_string(offset[1]) + ", " + std::to_string(offset[2]) +
                               ") of a cluster is not on the FCC lattice");
    }
    cluster.push_back(offset);
  }
  if (cluster.empty() || cluster.size() > kMaxClusterSize) {
    throw std::runtime_error(filename + ": a cluster needs 1 to " + std::to_string(kMaxClusterSize) + " sites");
  }
  if (std::set<Offset>(cluster.begin(), cluster.end()).size() != cluster.size()) {
    throw std::runtime_error(filename + ": a cluster lists a site twice");
  }
  return cluster;
}

std::vector<std::string> ReadSpecies(const nlohmann::json &block, const std::string &what,
                                     std::array<uint8_t, 256> &code_of) {
  const auto species = RequireArray(block, "species", what).get<std::vector<std::string>>();
  if (species.empty() || species.size() >= 0xFF) {
    throw std::runtime_error(what + ": \"species\" needs 1 to 254 elements");
  }
  code_of.fill(0xFF);
  for (size_t code = 0; code < species.size(); ++code) {
    Element element;
    try {
      element = Element(species[code]);
    } catch (const std::invalid_argument &) {
      throw std::runtime_error(what + ": unknown element \"" + species[code] + "\" among the species");
    }
    auto &entry = code_of[hash_value(element) & 0xFF];
    if (entry != 0xFF) {
      throw std::runtime_error(what + ": the species \"" + species[code] + "\" is listed twice or cannot be told "
                               "apart from another one");
    }
    entry = static_cast<uint8_t>(code);
  }
  return species;
}

std::vector<double> ReadTable(const nlohmann::json &weights, const size_t num_species, const size_t size,
                              const std::string &what) {
  size_t expected = 1;
  for (size_t i = 0; i < size; ++i) {
    expected *= num_species;
  }
  if (!weights.is_array() || weights.size() != expected) {
    throw std::runtime_error(what + " needs a table of " + std::to_string(expected) + " weights");
  }
  return weights.get<std::vector<double>>();
}

std::vector<size_t> PermutationOnto(const Cluster &cluster, const Cluster &image) {
  std::vector<size_t> permutation(image.size());
  for (size_t i = 0; i < image.size(); ++i) {
    const auto it = std::find(cluster.begin(), cluster.end(), image[i]);
    if (it == cluster.end()) {
      return {};
    }
    permutation[i] = static_cast<size_t>(it - cluster.begin());
  }
  return permutation;
}

void CheckSymmetryOfTable(const std::vector<std::vector<size_t>> &permutations, const std::vector<double> &weights,
                          const size_t num_species, const std::string &what) {
  for (const auto &permutation : permutations) {
    const size_t size = permutation.size();
    std::vector<size_t> powers(size, 1);
    for (size_t i = size - 1; i-- > 0;) {
      powers[i] = powers[i + 1] * num_species;
    }
    for (size_t code = 0; code < weights.size(); ++code) {
      // the decoration with the element of site i on site permutation[i]
      size_t moved = 0;
      for (size_t i = 0; i < size; ++i) {
        moved += ((code / powers[i]) % num_species) * powers[permutation[i]];
      }
      if (std::abs(weights[code] - weights[moved]) > 1e-9 * (1.0 + std::abs(weights[code]))) {
        throw std::runtime_error(what + ": the weights " + std::to_string(code) + " and " + std::to_string(moved) +
                                 " differ, but an operation of the cluster maps the two decorations onto each other");
      }
    }
  }
}
}    // namespace pred

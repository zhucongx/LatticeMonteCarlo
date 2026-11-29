#ifndef LMC_LMC_PRED_TEST_SYNTHETICMODELFORMAT2_HPP_
#define LMC_LMC_PRED_TEST_SYNTHETICMODELFORMAT2_HPP_
// Coefficient files of "format": 2 for the tests: a random model, and the energy of the synthetic model of
// SyntheticModel.hpp rewritten in this format.
#include "Config.h"
#include "ElementCluster.hpp"
#include "EnergyUtility.h"
#include "LatticeFrame.h"

#include <algorithm>
#include <map>
#include <nlohmann/json.hpp>
#include <random>
#include <set>
#include <string>
#include <vector>

namespace pred::test2 {
using Sites = std::vector<Offset>;

inline const std::vector<std::string> &Species() {
  static const std::vector<std::string> species{"Al", "Mg", "X", "Zn"};
  return species;
}

inline Offset Plus(const Offset &a, const Offset &b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline Offset Minus(const Offset &a, const Offset &b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

// permutation[i] = j where image[i] == sites[j]; empty if the image is another set of sites.
inline std::vector<size_t> Onto(const Sites &sites, const Sites &image) {
  std::vector<size_t> permutation;
  for (const auto &site : image) {
    const auto it = std::find(sites.begin(), sites.end(), site);
    if (it == sites.end()) {
      return {};
    }
    permutation.push_back(static_cast<size_t>(it - sites.begin()));
  }
  return permutation;
}

// The permutations of the sites that an operation of the cube with a translation makes.
inline std::vector<std::vector<size_t>> CubeSelfMaps(const Sites &sites) {
  std::vector<std::vector<size_t>> permutations;
  for (size_t operation = 0; operation < LatticeFrame::kNumOperations; ++operation) {
    for (const auto &target : sites) {
      const auto shift = Minus(target, LatticeFrame::Apply(operation, sites[0]));
      Sites image;
      for (const auto &site : sites) {
        image.push_back(Plus(LatticeFrame::Apply(operation, site), shift));
      }
      auto permutation = Onto(sites, image);
      if (!permutation.empty()) {
        permutations.push_back(std::move(permutation));
      }
    }
  }
  return permutations;
}

// The permutations of the sites that an operation of the jump makes.
inline std::vector<std::vector<size_t>> JumpSelfMaps(const Sites &sites) {
  std::vector<std::vector<size_t>> permutations;
  for (size_t operation = 0; operation < LatticeFrame::kNumJumpOperations; ++operation) {
    Sites image;
    for (const auto &site : sites) {
      image.push_back(LatticeFrame::ApplyOfJump(operation, site));
    }
    auto permutation = Onto(sites, image);
    if (!permutation.empty()) {
      permutations.push_back(std::move(permutation));
    }
  }
  return permutations;
}

inline size_t Power(const size_t base, const size_t exponent) {
  size_t result = 1;
  for (size_t i = 0; i < exponent; ++i) {
    result *= base;
  }
  return result;
}

// The decoration with the element of site i on site permutation[i].
inline size_t Moved(const size_t code, const std::vector<size_t> &permutation, const size_t num_species) {
  const size_t size = permutation.size();
  size_t moved = 0;
  for (size_t i = 0; i < size; ++i) {
    const size_t digit = (code / Power(num_species, size - 1 - i)) % num_species;
    moved += digit * Power(num_species, size - 1 - permutation[i]);
  }
  return moved;
}

// One random number per class of decorations that the permutations map onto each other, so that the table is
// symmetric. The permutations have to be a group.
template<class Generator>
std::vector<double> SymmetricTable(const std::vector<std::vector<size_t>> &permutations, const size_t size,
                                   const size_t num_species, const double scale, Generator &generator) {
  std::uniform_real_distribution<double> uniform(-1.0, 1.0);
  std::vector<double> table(Power(num_species, size));
  std::map<size_t, double> value_of_class;
  for (size_t code = 0; code < table.size(); ++code) {
    size_t representative = code;
    for (const auto &permutation : permutations) {
      representative = std::min(representative, Moved(code, permutation, num_species));
    }
    const auto it = value_of_class.find(representative);
    if (it == value_of_class.end()) {
      table[code] = scale * uniform(generator);
      value_of_class.emplace(representative, table[code]);
    } else {
      table[code] = it->second;
    }
  }
  return table;
}

inline nlohmann::json SitesToJson(const Sites &sites) {
  nlohmann::json json = nlohmann::json::array();
  for (const auto &site : sites) {
    json.push_back({site[0], site[1], site[2]});
  }
  return json;
}

// The clusters of the random energy model: pairs of the first five shells, triplets and the tetrahedron. Its clusters
// reach 3 half lattice constants, so it works in boxes of four cells and more.
inline std::vector<Sites> EnergyClusters() {
  return {{{0, 0, 0}, {1, 1, 0}},
          {{0, 0, 0}, {2, 0, 0}},
          {{0, 0, 0}, {2, 1, 1}},
          {{0, 0, 0}, {2, 2, 0}},
          {{0, 0, 0}, {3, 1, 0}},
          {{0, 0, 0}, {1, 1, 0}, {1, 0, 1}},                // equilateral
          {{0, 0, 0}, {1, 1, 0}, {0, 0, 2}},                // sides of the first, second and third shell
          {{0, 0, 0}, {1, 1, 0}, {2, 1, 1}},
          {{0, 0, 0}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}}};    // tetrahedron
}

// Clusters of the barrier around the jump from (0, 0, 0) to (1, 1, 0).
inline std::vector<Sites> BarrierClusters() {
  return {{{1, 0, 1}},
          {{-1, -1, 0}},
          {{2, 0, 0}},
          {{1, -1, 0}},
          {{2, 0, 0}, {1, 0, 1}},
          {{1, 0, 1}, {1, 0, -1}},
          {{1, 0, 1}, {0, 1, 1}},
          {{-2, -2, -2}}};    // a site that no cluster of the energy reaches
}

// The block "energy" of a random model. `scale` multiplies all cluster energies.
inline nlohmann::json MakeRandomEnergyBlock(const unsigned seed, const double scale = 1.0,
                                            const std::vector<Sites> &clusters = EnergyClusters()) {
  std::mt19937_64 generator(seed);
  std::uniform_real_distribution<double> uniform(-1.0, 1.0);
  const size_t s = Species().size();
  nlohmann::json energy;
  energy["species"] = Species();
  std::vector<double> site(s);
  for (auto &value : site) {
    value = -3.0 + 0.5 * uniform(generator);
  }
  energy["site"] = site;
  energy["orbits"] = nlohmann::json::array();
  for (const auto &cluster : clusters) {
    const double cluster_scale = scale * (cluster.size() == 2 ? 0.05 : 0.02);
    energy["orbits"].push_back(
        {{"sites", SitesToJson(cluster)},
         {"weights", SymmetricTable(CubeSelfMaps(cluster), cluster.size(), s, cluster_scale, generator)}});
  }
  return energy;
}

// The block "barrier" of a random model for the jumps of Al, Mg and Zn.
inline nlohmann::json MakeRandomBarrierBlock(const unsigned seed, const std::string &link = "square") {
  std::mt19937_64 generator(seed);
  std::uniform_real_distribution<double> uniform(-1.0, 1.0);
  const size_t s = Species().size();
  const std::vector<std::string> jumping{"Al", "Mg", "Zn"};
  nlohmann::json barrier;
  barrier["link"] = link;
  for (const auto &element : jumping) {
    // e0 of about 0.6 eV
    barrier["constant"][element] = link == "square" ? 0.78 + 0.05 * uniform(generator) : 0.6 + 0.05 * uniform(generator);
  }
  barrier["orbits"] = nlohmann::json::array();
  for (const auto &cluster : BarrierClusters()) {
    nlohmann::json orbit;
    orbit["sites"] = SitesToJson(cluster);
    for (const auto &element : jumping) {
      orbit["weights"][element] = SymmetricTable(JumpSelfMaps(cluster), cluster.size(), s, 0.01, generator);
    }
    barrier["orbits"].push_back(orbit);
  }
  return barrier;
}

inline nlohmann::json MakeRandomModel(const unsigned seed, const double energy_scale = 1.0) {
  return {{"format", 2}, {"energy", MakeRandomEnergyBlock(seed, energy_scale)},
          {"barrier", MakeRandomBarrierBlock(seed + 1)}};
}

// The block "energy" that gives the energy of EnergyPredictor for the coefficients "Base"."theta" of the synthetic
// model of SyntheticModel.hpp with the elements Al, Mg and Zn.
//
// That model counts sites, pairs of the first three shells and the triplets 1-1-1, 1-1-2, 1-1-3 and 1-2-3 (the
// shells of their three sides) by the elements on them in any order, and divides the counts by fixed numbers, those
// of a box of 256 sites. The energy of one cluster is therefore theta / that number. It has no terms for clusters
// with two or more vacancies, which have the weight 0 here.
inline nlohmann::json ConvertLegacyEnergy(const nlohmann::json &legacy_model) {
  // Clusters per 256 sites, by label, as in EnergyChangePredictorPairSite.
  const std::vector<double> counter{256, 1536, 768, 3072, 2048, 3072, 6144, 6144};
  std::set<Element> element_set{Element("Al"), Element("Mg"), Element("Zn"), Element("X")};
  const auto hashmap = InitializeClusterHashMap(element_set);
  const std::map<cfg::ElementCluster, int> ordered(hashmap.begin(), hashmap.end());
  std::map<cfg::ElementCluster, size_t> index_of;
  for (const auto &entry : ordered) {
    index_of.emplace(entry.first, index_of.size());
  }
  const auto theta = legacy_model.at("Base").at("theta").get<std::vector<double>>();
  const size_t s = Species().size();
  const auto weight = [&](const int label, const std::vector<Element> &elements) {
    const auto it = index_of.find(cfg::ElementCluster(label, elements));
    return it == index_of.end() ? 0.0 : theta.at(it->second) / counter[static_cast<size_t>(label)];
  };
  const auto table = [&](const int label, const size_t size) {
    std::vector<double> weights(Power(s, size));
    for (size_t code = 0; code < weights.size(); ++code) {
      std::vector<Element> elements;
      for (size_t i = 0; i < size; ++i) {
        elements.emplace_back(Species()[(code / Power(s, size - 1 - i)) % s]);
      }
      weights[code] = weight(label, elements);
    }
    return weights;
  };
  nlohmann::json energy;
  energy["species"] = Species();
  energy["site"] = table(0, 1);
  const std::vector<std::pair<int, Sites>> clusters{
      {1, {{0, 0, 0}, {1, 1, 0}}},
      {2, {{0, 0, 0}, {2, 0, 0}}},
      {3, {{0, 0, 0}, {2, 1, 1}}},
      {4, {{0, 0, 0}, {1, 1, 0}, {1, 0, 1}}},
      {5, {{0, 0, 0}, {1, 1, 0}, {2, 0, 0}}},
      {6, {{0, 0, 0}, {1, 1, 0}, {2, 1, 1}}},
      {7, {{0, 0, 0}, {1, 1, 0}, {0, 0, 2}}}};
  energy["orbits"] = nlohmann::json::array();
  for (const auto &[label, sites] : clusters) {
    energy["orbits"].push_back({{"sites", SitesToJson(sites)}, {"weights", table(label, sites.size())}});
  }
  return energy;
}
}    // namespace pred::test2
#endif    //LMC_LMC_PRED_TEST_SYNTHETICMODELFORMAT2_HPP_

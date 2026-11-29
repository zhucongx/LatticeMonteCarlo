#include "LatticeEnergyPredictor.h"

#include "ClusterUtility.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <map>
#include <nlohmann/json.hpp>
#include <set>
#include <stdexcept>

namespace pred {
namespace {
constexpr Offset kOrigin{0, 0, 0};
constexpr Offset kFirstNeighbor{1, 1, 0};
constexpr Offset kMinusFirstNeighbor{-1, -1, 0};
constexpr uint32_t kNoSkip = 0xFFFFFFFF;

Offset Minus(const Offset &a, const Offset &b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
Offset Plus(const Offset &a, const Offset &b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }

// Every cluster that the operations of the cube make of this one and that contains the origin, each once; the sites
// of an image are in the order of the sites of the cluster they are the images of.
std::vector<Cluster> ImagesThroughOrigin(const Cluster &cluster) {
  std::map<std::set<Offset>, Cluster> found;
  for (size_t operation = 0; operation < LatticeFrame::kNumOperations; ++operation) {
    Cluster image;
    for (const auto &site : cluster) {
      image.push_back(LatticeFrame::Apply(operation, site));
    }
    for (const auto &origin : image) {
      Cluster shifted;
      for (const auto &site : image) {
        shifted.push_back(Minus(site, origin));
      }
      found.emplace(std::set<Offset>(shifted.begin(), shifted.end()), shifted);
    }
  }
  std::vector<Cluster> images;
  for (auto &entry : found) {
    images.push_back(std::move(entry.second));
  }
  return images;
}

// The permutations of the sites of the cluster that an operation of the cube and a translation make: site i goes to
// site permutation[i].
std::vector<std::vector<size_t>> SelfMapsOfCluster(const Cluster &cluster) {
  std::vector<std::vector<size_t>> permutations;
  for (size_t operation = 0; operation < LatticeFrame::kNumOperations; ++operation) {
    for (const auto &target : cluster) {
      // the translation that takes the image of the first site onto `target`
      const auto shift = Minus(target, LatticeFrame::Apply(operation, cluster[0]));
      Cluster image;
      for (const auto &site : cluster) {
        image.push_back(Plus(LatticeFrame::Apply(operation, site), shift));
      }
      const auto permutation = PermutationOnto(cluster, image);
      if (!permutation.empty()) {
        permutations.push_back(permutation);
      }
    }
  }
  return permutations;
}

int ReachOf(const Cluster &cluster) {
  int reach = 0;
  for (const auto &a : cluster) {
    for (const auto &b : cluster) {
      for (size_t k = 0; k < 3; ++k) {
        reach = std::max(reach, std::abs(a[k] - b[k]));
      }
    }
  }
  return reach;
}

// Sum over the clusters at `positions` of weights[code after] - weights[code before]. Clusters that hold the
// position `skip` are left out.
double SumOfChanges(const size_t size, const size_t s, const double *weights, const std::vector<uint16_t> &positions,
                    const uint8_t *before, const uint8_t *after, const uint32_t skip) {
  double sum = 0.0;
  const uint16_t *p = positions.data();
  const uint16_t *end = p + positions.size();
  switch (size) {
    case 2:
      for (; p != end; p += 2) {
        if (uint32_t{p[0]} == skip || uint32_t{p[1]} == skip) { continue; }
        sum += weights[after[p[0]] * s + after[p[1]]] - weights[before[p[0]] * s + before[p[1]]];
      }
      break;
    case 3:
      for (; p != end; p += 3) {
        if (uint32_t{p[0]} == skip || uint32_t{p[1]} == skip || uint32_t{p[2]} == skip) { continue; }
        sum += weights[(after[p[0]] * s + after[p[1]]) * s + after[p[2]]]
            - weights[(before[p[0]] * s + before[p[1]]) * s + before[p[2]]];
      }
      break;
    case 4:
      for (; p != end; p += 4) {
        if (uint32_t{p[0]} == skip || uint32_t{p[1]} == skip || uint32_t{p[2]} == skip || uint32_t{p[3]} == skip) {
          continue;
        }
        sum += weights[((after[p[0]] * s + after[p[1]]) * s + after[p[2]]) * s + after[p[3]]]
            - weights[((before[p[0]] * s + before[p[1]]) * s + before[p[2]]) * s + before[p[3]]];
      }
      break;
    default:
      for (; p != end; p += size) {
        size_t code_before = 0;
        size_t code_after = 0;
        bool skipped = false;
        for (size_t i = 0; i < size; ++i) {
          skipped = skipped || uint32_t{p[i]} == skip;
          code_before = code_before * s + before[p[i]];
          code_after = code_after * s + after[p[i]];
        }
        if (!skipped) {
          sum += weights[code_after] - weights[code_before];
        }
      }
  }
  return sum;
}

int MinCellsOfEnergyBlock(const nlohmann::json &energy, const std::string &filename) {
  return ReadChecked(filename, [&]() {
    int reach = 0;
    for (const auto &orbit : RequireArray(energy, "orbits", filename + ": block \"energy\"")) {
      reach = std::max(reach, ReachOf(ReadCluster(orbit, filename)));
    }
    return reach + 1;
  });
}
}    // namespace

LatticeEnergyPredictor::LatticeEnergyPredictor(const std::string &predictor_filename,
                                               const cfg::Config &reference_config)
    : LatticeEnergyPredictor(RequireBlock(ReadJsonFile(predictor_filename), "energy", predictor_filename),
                             predictor_filename, reference_config) {}

LatticeEnergyPredictor::LatticeEnergyPredictor(const nlohmann::json &energy, const std::string &filename,
                                               const cfg::Config &reference_config)
    : frame_(reference_config, static_cast<size_t>(MinCellsOfEnergyBlock(energy, filename))) {
  ReadChecked(filename, [&]() {
    species_ = ReadSpecies(energy, filename + ": block \"energy\"", code_of_);
    num_species_ = species_.size();
    if (code_of_[hash_value(Element(ElementName::X)) & 0xFF] == 0xFF) {
      throw std::runtime_error(filename + ": the species of block \"energy\" need the vacancy \"X\"");
    }
    for (const auto element : reference_config.GetElementSetWithoutVacancy()) {
      if (code_of_[hash_value(element) & 0xFF] == 0xFF) {
        throw std::runtime_error(filename + ": the element " + element.GetString() +
                                 " of the configuration is not among the species of block \"energy\"");
      }
    }
    site_energy_ = energy.at("site").get<std::vector<double>>();
    if (site_energy_.size() != num_species_) {
      throw std::runtime_error(filename + ": \"site\" of block \"energy\" has " + std::to_string(site_energy_.size()) +
                               " numbers, one for each of the " + std::to_string(num_species_) + " species needed");
    }

    // The clusters around a site, and around the two sites of a jump along (1, 1, 0).
    std::map<Offset, uint16_t> around_site{{kOrigin, 0}};
    site_offsets_ = {kOrigin};
    std::map<Offset, uint16_t> around_jump{{kOrigin, 0}, {kFirstNeighbor, 1}};
    jump_offsets_ = {kOrigin, kFirstNeighbor};
    const auto position_in = [](std::map<Offset, uint16_t> &positions, std::vector<Offset> &list,
                                const Offset &offset) {
      const auto [it, is_new] = positions.emplace(offset, static_cast<uint16_t>(list.size()));
      if (is_new) {
        list.push_back(offset);
      }
      return it->second;
    };
    reach_ = 0;
    size_t orbit_number = 0;
    for (const auto &entry : RequireArray(energy, "orbits", filename + ": block \"energy\"")) {
      const std::string name = filename + ": orbit " + std::to_string(orbit_number) + " of block \"energy\"";
      const auto cluster = ReadCluster(entry, filename);
      reach_ = std::max(reach_, ReachOf(cluster));
      Orbit orbit;
      orbit.size = cluster.size();
      orbit.weights = ReadTable(entry.at("weights"), num_species_, orbit.size, name);
      CheckSymmetryOfTable(SelfMapsOfCluster(cluster), orbit.weights, num_species_, name);
      for (const auto &image : ImagesThroughOrigin(cluster)) {
        const bool origin_is_lowest = *std::min_element(image.begin(), image.end()) == kOrigin;
        const bool holds_minus_first_neighbor =
            std::find(image.begin(), image.end(), kMinusFirstNeighbor) != image.end();
        for (const auto &site : image) {
          const auto position = position_in(around_site, site_offsets_, site);
          orbit.around_site.push_back(position);
          if (origin_is_lowest) {
            orbit.at_lowest_site.push_back(position);
          }
        }
        // All clusters through the first site of the jump, and those through the second site that do not hold the
        // first one: a cluster through (1, 1, 0) holds the origin if its image through the origin holds -(1, 1, 0).
        for (const auto &site : image) {
          orbit.around_jump.push_back(position_in(around_jump, jump_offsets_, site));
        }
        if (!holds_minus_first_neighbor) {
          for (const auto &site : image) {
            orbit.around_jump.push_back(position_in(around_jump, jump_offsets_, Plus(site, kFirstNeighbor)));
          }
        }
      }
      orbits_.push_back(std::move(orbit));
      ++orbit_number;
    }
  });
  if (site_offsets_.size() > kMaxSites || jump_offsets_.size() > kMaxSites) {
    throw std::runtime_error(filename + ": the energy of a site depends on " + std::to_string(site_offsets_.size()) +
                             " sites and that of a jump on " + std::to_string(jump_offsets_.size()) + "; at most " +
                             std::to_string(kMaxSites) + " are supported");
  }
  const int width = 2 * reach_ + 1;
  position_of_offset_.assign(static_cast<size_t>(width * width * width), -1);
  for (size_t n = 0; n < site_offsets_.size(); ++n) {
    const auto &o = site_offsets_[n];
    position_of_offset_[static_cast<size_t>(((o[0] + reach_) * width + o[1] + reach_) * width + o[2] + reach_)] =
        static_cast<int16_t>(n);
  }
  sites_around_site_ = frame_.SitesAround(site_offsets_);
}

int LatticeEnergyPredictor::PositionOfOffset(const Offset &offset) const {
  for (const int x : offset) {
    if (x > reach_ || x < -reach_) {
      return -1;
    }
  }
  const int width = 2 * reach_ + 1;
  return position_of_offset_[static_cast<size_t>(((offset[0] + reach_) * width + offset[1] + reach_) * width +
                                                 offset[2] + reach_)];
}

double LatticeEnergyPredictor::GetEnergy(const cfg::Config &config) const {
  // Every cluster is counted from its lowest site.
  double energy = 0.0;
  uint8_t codes[kMaxSites];
  const size_t m = site_offsets_.size();
  const size_t num_sites = frame_.GetNumSites();
  for (size_t lattice_id = 0; lattice_id < num_sites; ++lattice_id) {
    const uint32_t *sites = sites_around_site_.data() + lattice_id * m;
    for (size_t n = 0; n < m; ++n) {
      codes[n] = CodeAt(config, sites[n]);
    }
    energy += site_energy_[codes[0]];
    for (const auto &orbit : orbits_) {
      const uint16_t *p = orbit.at_lowest_site.data();
      const uint16_t *end = p + orbit.at_lowest_site.size();
      for (; p != end; p += orbit.size) {
        size_t code = 0;
        for (size_t i = 0; i < orbit.size; ++i) {
          code = code * num_species_ + codes[p[i]];
        }
        energy += orbit.weights[code];
      }
    }
  }
  return energy;
}

double LatticeEnergyPredictor::GetDeFromLatticeIdPair(const cfg::Config &config,
                                                      const std::pair<size_t, size_t> &lattice_id_pair) const {
  const size_t first = lattice_id_pair.first;
  const size_t second = lattice_id_pair.second;
  const size_t m = site_offsets_.size();
  uint8_t before_first[kMaxSites];
  uint8_t after_first[kMaxSites];
  uint8_t before_second[kMaxSites];
  uint8_t after_second[kMaxSites];
  const uint8_t code_first = CodeAt(config, first);
  const uint8_t code_second = CodeAt(config, second);
  if (first == second || code_first == code_second) {
    return 0.0;
  }
  const uint32_t *sites_first = sites_around_site_.data() + first * m;
  const uint32_t *sites_second = sites_around_site_.data() + second * m;
  for (size_t n = 0; n < m; ++n) {
    before_first[n] = CodeAt(config, sites_first[n]);
    before_second[n] = CodeAt(config, sites_second[n]);
  }
  std::memcpy(after_first, before_first, m);
  std::memcpy(after_second, before_second, m);
  after_first[0] = code_second;
  after_second[0] = code_first;
  // Where each site stands in the list of the other one, if a cluster holds both.
  const int second_in_first = PositionOfOffset(frame_.OffsetBetween(first, second));
  const int first_in_second = PositionOfOffset(frame_.OffsetBetween(second, first));
  if (second_in_first >= 0) {
    after_first[second_in_first] = code_first;
  }
  if (first_in_second >= 0) {
    after_second[first_in_second] = code_second;
  }
  const uint32_t skip = first_in_second >= 0 ? static_cast<uint32_t>(first_in_second) : kNoSkip;
  // The two site energies only change places.
  double energy_change = 0.0;
  for (const auto &orbit : orbits_) {
    // All clusters with the first site, and the clusters with the second site that do not hold the first one.
    energy_change += SumOfChanges(orbit.size, num_species_, orbit.weights.data(), orbit.around_site, before_first,
                                  after_first, kNoSkip);
    energy_change += SumOfChanges(orbit.size, num_species_, orbit.weights.data(), orbit.around_site, before_second,
                                  after_second, skip);
  }
  return energy_change;
}

double LatticeEnergyPredictor::GetDeFromAtomIdPair(const cfg::Config &config,
                                                   const std::pair<size_t, size_t> &atom_id_pair) const {
  return GetDeFromLatticeIdPair(config, {config.GetLatticeIdFromAtomId(atom_id_pair.first),
                                         config.GetLatticeIdFromAtomId(atom_id_pair.second)});
}

uint8_t LatticeEnergyPredictor::RequireCode(const Element element) const {
  const uint8_t code = code_of_[hash_value(element) & 0xFF];
  if (code == 0xFF) {
    throw std::invalid_argument("LatticeEnergyPredictor: the element " + element.GetString() +
                                " is not among the species");
  }
  return code;
}

double LatticeEnergyPredictor::GetDeFromLatticeIdSite(const cfg::Config &config, const size_t lattice_id,
                                                      const Element new_element) const {
  const uint8_t new_code = RequireCode(new_element);
  const size_t m = site_offsets_.size();
  uint8_t before[kMaxSites];
  uint8_t after[kMaxSites];
  const uint32_t *sites = sites_around_site_.data() + lattice_id * m;
  for (size_t n = 0; n < m; ++n) {
    before[n] = CodeAt(config, sites[n]);
  }
  if (before[0] == new_code) {
    return 0.0;
  }
  std::memcpy(after, before, m);
  after[0] = new_code;
  double energy_change = site_energy_[new_code] - site_energy_[before[0]];
  for (const auto &orbit : orbits_) {
    energy_change += SumOfChanges(orbit.size, num_species_, orbit.weights.data(), orbit.around_site, before, after,
                                  kNoSkip);
  }
  return energy_change;
}

double LatticeEnergyPredictor::GetDeFromAtomIdSite(const cfg::Config &config, const size_t atom_id,
                                                   const Element new_element) const {
  return GetDeFromLatticeIdSite(config, config.GetLatticeIdFromAtomId(atom_id), new_element);
}

double LatticeEnergyPredictor::GetEnergyOfLatticeIdSites(const cfg::Config &config,
                                                         const std::vector<size_t> &lattice_id_list) const {
  std::vector<size_t> sites(lattice_id_list);
  std::sort(sites.begin(), sites.end());
  sites.erase(std::unique(sites.begin(), sites.end()), sites.end());
  // A cluster that holds several of the sites is counted from the one with the lowest lattice id: around each site,
  // the clusters that hold one of the sites with a lower id are left out.
  const size_t m = site_offsets_.size();
  uint8_t codes[kMaxSites];
  bool counted_elsewhere[kMaxSites];
  double energy = 0.0;
  for (const size_t lattice_id : sites) {
    const uint32_t *around = sites_around_site_.data() + lattice_id * m;
    for (size_t n = 0; n < m; ++n) {
      codes[n] = CodeAt(config, around[n]);
      counted_elsewhere[n] = around[n] < lattice_id && std::binary_search(sites.begin(), sites.end(), around[n]);
    }
    energy += site_energy_[codes[0]];
    for (const auto &orbit : orbits_) {
      const uint16_t *p = orbit.around_site.data();
      const uint16_t *end = p + orbit.around_site.size();
      for (; p != end; p += orbit.size) {
        size_t code = 0;
        bool skipped = false;
        for (size_t i = 0; i < orbit.size; ++i) {
          skipped = skipped || counted_elsewhere[p[i]];
          code = code * num_species_ + codes[p[i]];
        }
        if (!skipped) {
          energy += orbit.weights[code];
        }
      }
    }
  }
  return energy;
}

double LatticeEnergyPredictor::GetEnergyOfAtomIdSites(const cfg::Config &config,
                                                      const std::vector<size_t> &atom_id_list) const {
  std::vector<size_t> lattice_id_list;
  lattice_id_list.reserve(atom_id_list.size());
  for (const size_t atom_id : atom_id_list) {
    lattice_id_list.push_back(config.GetLatticeIdFromAtomId(atom_id));
  }
  return GetEnergyOfLatticeIdSites(config, lattice_id_list);
}

std::map<Element, double> LatticeEnergyPredictor::GetChemicalPotential(const Element solvent_element) const {
  const uint8_t solvent = RequireCode(solvent_element);
  // The surroundings of one site of the pure solvent, before and after the site takes another species.
  const size_t m = site_offsets_.size();
  uint8_t before[kMaxSites];
  uint8_t after[kMaxSites];
  std::memset(before, solvent, m);
  std::memset(after, solvent, m);
  std::map<Element, double> chemical_potential;
  for (size_t code = 0; code < num_species_; ++code) {
    double energy_change = 0.0;
    if (code != solvent) {
      after[0] = static_cast<uint8_t>(code);
      energy_change = site_energy_[code] - site_energy_[solvent];
      for (const auto &orbit : orbits_) {
        energy_change += SumOfChanges(orbit.size, num_species_, orbit.weights.data(), orbit.around_site, before,
                                      after, kNoSkip);
      }
    }
    chemical_potential.emplace(Element(species_[code]), energy_change);
  }
  return chemical_potential;
}

double LatticeEnergyPredictor::GetDeFromJumpCodes(const uint8_t *codes) const {
  // After the jump the elements of the first two sites have changed places; the site energies stay.
  uint8_t after[kMaxSites];
  std::memcpy(after, codes, jump_offsets_.size());
  after[0] = codes[1];
  after[1] = codes[0];
  double energy_change = 0.0;
  for (const auto &orbit : orbits_) {
    energy_change += SumOfChanges(orbit.size, num_species_, orbit.weights.data(), orbit.around_jump, codes, after,
                                  kNoSkip);
  }
  return energy_change;
}
}    // namespace pred

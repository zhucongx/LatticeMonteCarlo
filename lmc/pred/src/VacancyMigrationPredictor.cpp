#include "VacancyMigrationPredictor.h"

#include "ClusterUtility.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

namespace pred {
namespace {
constexpr Offset kOrigin{0, 0, 0};
constexpr Offset kFirstNeighbor{1, 1, 0};

int MaxNorm(const Offset &offset) {
  return std::max({std::abs(offset[0]), std::abs(offset[1]), std::abs(offset[2])});
}

// The clusters that the eight operations of the jump make of this one, each once; the sites of an image are in the
// order of the sites of the cluster.
std::vector<Cluster> ImagesAroundJump(const Cluster &cluster) {
  std::vector<Cluster> images;
  std::set<std::set<Offset>> found;
  for (size_t operation = 0; operation < LatticeFrame::kNumJumpOperations; ++operation) {
    Cluster image;
    for (const auto &site : cluster) {
      image.push_back(LatticeFrame::ApplyOfJump(operation, site));
    }
    if (found.emplace(image.begin(), image.end()).second) {
      images.push_back(image);
    }
  }
  return images;
}

// The permutations of the sites of the cluster that an operation of the jump makes.
std::vector<std::vector<size_t>> SelfMapsAroundJump(const Cluster &cluster) {
  std::vector<std::vector<size_t>> permutations;
  for (size_t operation = 0; operation < LatticeFrame::kNumJumpOperations; ++operation) {
    Cluster image;
    for (const auto &site : cluster) {
      image.push_back(LatticeFrame::ApplyOfJump(operation, site));
    }
    const auto permutation = PermutationOnto(cluster, image);
    if (!permutation.empty()) {
      permutations.push_back(permutation);
    }
  }
  return permutations;
}

// e0 > 0 and |de| < 16/3 e0: the region of the double well.
bool HasOwnBarrier(const double e0, const double de) {
  return e0 > 0.0 && std::abs(de) < 16.0 / 3.0 * e0;
}
}    // namespace

double GetBarrierFromIntrinsic(const double e0, const double de) {
  if (HasOwnBarrier(e0, de)) {
    const double t = de / e0;
    const double a = 1.0 + 3.0 * t / 16.0;
    return e0 * a * a * a * (1.0 - t / 16.0);
  }
  return std::max(de, 0.0);
}

struct VacancyMigrationPredictor::Model {
  LatticeEnergyPredictor energy_predictor;
  Link link{Link::kSquare};
  double softplus_scale{};
  std::vector<double> constant{};
  std::vector<uint8_t> can_jump{};
  std::vector<Orbit> orbits{};
  std::vector<Offset> jump_offsets{};
};

VacancyMigrationPredictor::Model VacancyMigrationPredictor::ReadModel(const std::string &predictor_filename,
                                                                      const cfg::Config &reference_config) {
  const auto file = ReadJsonFile(predictor_filename);
  const auto &barrier = RequireBlock(file, "barrier", predictor_filename);
  Model model{LatticeEnergyPredictor(RequireBlock(file, "energy", predictor_filename), predictor_filename,
                                     reference_config)};
  const auto &energy = model.energy_predictor;
  const auto &species = energy.GetSpecies();
  const size_t num_species = species.size();
  const std::string what = predictor_filename + ": block \"barrier\"";
  ReadChecked(predictor_filename, [&]() {
    const auto link = barrier.at("link").get<std::string>();
    if (link == "square") {
      model.link = Link::kSquare;
    } else if (link == "identity") {
      model.link = Link::kIdentity;
    } else if (link == "softplus") {
      model.link = Link::kSoftplus;
      model.softplus_scale = barrier.at("scale").get<double>();
      if (!(model.softplus_scale > 0.0) || !std::isfinite(model.softplus_scale)) {
        throw std::runtime_error(what + ": the \"scale\" of the link \"softplus\" has to be above zero");
      }
    } else {
      throw std::runtime_error(what + ": unknown \"link\" \"" + link +
                               "\"; it is \"square\", \"identity\" or \"softplus\"");
    }

    // code_in_barrier[energy code] is the position of that element in the species of the barrier.
    std::vector<size_t> code_in_barrier(num_species);
    size_t num_barrier_species = num_species;
    std::array<uint8_t, 256> barrier_code_of = energy.GetCodeTable();
    if (barrier.contains("species")) {
      num_barrier_species = ReadSpecies(barrier, what, barrier_code_of).size();
    }
    for (size_t code = 0; code < num_species; ++code) {
      const auto barrier_code = barrier_code_of[hash_value(Element(species[code])) & 0xFF];
      if (barrier_code == 0xFF) {
        throw std::runtime_error(what + ": the element " + species[code] + " of block \"energy\" is not among its "
                                 "species");
      }
      code_in_barrier[code] = barrier_code;
    }

    // The elements that can jump.
    model.constant.assign(num_species, 0.0);
    model.can_jump.assign(num_species, 0);
    const auto &constants = barrier.at("constant");
    if (!constants.is_object()) {
      throw std::runtime_error(what + ": \"constant\" needs a number for every element that can jump");
    }
    for (const auto &[name, value] : constants.items()) {
      Element element;
      try {
        element = Element(name);
      } catch (const std::invalid_argument &) {
        throw std::runtime_error(what + ": unknown element \"" + name + "\" in \"constant\"");
      }
      const auto code = energy.GetCodeTable()[hash_value(element) & 0xFF];
      if (element == ElementName::X || code == 0xFF) {
        throw std::runtime_error(what + ": \"constant\" has the element " + name + ", which is the vacancy or not "
                                 "among the species of block \"energy\"");
      }
      model.constant[code] = value.get<double>();
      model.can_jump[code] = 1;
    }
    for (const auto element : reference_config.GetElementSetWithoutVacancy()) {
      if (!model.can_jump[energy.GetCodeTable()[hash_value(element) & 0xFF]]) {
        throw std::runtime_error(what + ": no \"constant\" for the element " + element.GetString() +
                                 " of the configuration");
      }
    }

    // The sites around the jump: those of the energy first, then the ones only the barrier needs.
    model.jump_offsets = energy.GetJumpOffsets();
    std::map<Offset, uint16_t> position_of;
    for (size_t n = 0; n < model.jump_offsets.size(); ++n) {
      position_of.emplace(model.jump_offsets[n], static_cast<uint16_t>(n));
    }
    int reach = 0;
    size_t orbit_number = 0;
    for (const auto &entry : RequireArray(barrier, "orbits", what)) {
      const std::string name = what + ", orbit " + std::to_string(orbit_number);
      const auto cluster = ReadCluster(entry, predictor_filename);
      for (const auto &site : cluster) {
        if (site == kOrigin || site == kFirstNeighbor) {
          throw std::runtime_error(name + ": the two sites of the jump cannot be sites of a cluster");
        }
      }
      Orbit orbit;
      orbit.size = cluster.size();
      orbit.weights.resize(num_species);
      const auto &tables = entry.at("weights");
      if (!tables.is_object() || tables.size() != constants.size()) {
        throw std::runtime_error(name + ": \"weights\" needs one table for every element of \"constant\"");
      }
      const auto permutations = SelfMapsAroundJump(cluster);
      for (const auto &[element_name, table] : tables.items()) {
        if (!constants.contains(element_name)) {
          throw std::runtime_error(name + ": a table for " + element_name + ", which has no \"constant\"");
        }
        const auto read = ReadTable(table, num_barrier_species, orbit.size, name + ", element " + element_name);
        CheckSymmetryOfTable(permutations, read, num_barrier_species, name + ", element " + element_name);
        // The same table indexed by the codes of the energy.
        auto &weights = orbit.weights[energy.GetCodeTable()[hash_value(Element(element_name)) & 0xFF]];
        size_t size = 1;
        for (size_t i = 0; i < orbit.size; ++i) {
          size *= num_species;
        }
        weights.resize(size);
        for (size_t code = 0; code < size; ++code) {
          size_t rest = code;
          size_t barrier_code = 0;
          size_t power = 1;
          for (size_t i = 0; i < orbit.size; ++i) {
            barrier_code += code_in_barrier[rest % num_species] * power;
            rest /= num_species;
            power *= num_barrier_species;
          }
          weights[code] = read[barrier_code];
        }
      }
      for (const auto &image : ImagesAroundJump(cluster)) {
        for (const auto &site : image) {
          reach = std::max(reach, std::min(MaxNorm(site), MaxNorm({site[0] - 1, site[1] - 1, site[2]})));
          const auto [it, is_new] = position_of.emplace(site, static_cast<uint16_t>(model.jump_offsets.size()));
          if (is_new) {
            model.jump_offsets.push_back(site);
          }
          orbit.positions.push_back(it->second);
        }
      }
      model.orbits.push_back(std::move(orbit));
      ++orbit_number;
    }
    if (energy.GetFrame().GetNumCells() <= static_cast<size_t>(reach)) {
      throw std::runtime_error(what + ": the surroundings of a jump reach " + std::to_string(reach) +
                               " half lattice constants from its sites, so the box needs at least " +
                               std::to_string(reach + 1) + " cells along an edge; it has " +
                               std::to_string(energy.GetFrame().GetNumCells()));
    }
  });
  if (model.jump_offsets.size() > LatticeEnergyPredictor::kMaxSites) {
    throw std::runtime_error(what + ": a jump depends on " + std::to_string(model.jump_offsets.size()) +
                             " sites; at most " + std::to_string(LatticeEnergyPredictor::kMaxSites) +
                             " are supported");
  }
  return model;
}

VacancyMigrationPredictor::VacancyMigrationPredictor(const std::string &predictor_filename,
                                                     const cfg::Config &reference_config, const size_t cache_size)
    : VacancyMigrationPredictor(ReadModel(predictor_filename, reference_config), cache_size) {}

VacancyMigrationPredictor::VacancyMigrationPredictor(Model &&model, const size_t cache_size)
    : energy_predictor_(std::move(model.energy_predictor)),
      link_(model.link),
      softplus_scale_(model.softplus_scale),
      constant_(std::move(model.constant)),
      can_jump_(std::move(model.can_jump)),
      orbits_(std::move(model.orbits)),
      jump_offsets_(std::move(model.jump_offsets)),
      jump_sites_(energy_predictor_.GetFrame(), jump_offsets_),
      cache_(cache_size, jump_offsets_.size()) {}

std::pair<size_t, size_t> VacancyMigrationPredictor::VacancyFirst(
    const cfg::Config &config, const std::pair<size_t, size_t> &lattice_id_jump_pair) const {
  const bool first_is_vacancy = config.GetElementAtLatticeId(lattice_id_jump_pair.first) == ElementName::X;
  const bool second_is_vacancy = config.GetElementAtLatticeId(lattice_id_jump_pair.second) == ElementName::X;
  if (first_is_vacancy == second_is_vacancy) {
    throw std::invalid_argument("VacancyMigrationPredictor: exactly one of the sites " +
                                std::to_string(lattice_id_jump_pair.first) + " and " +
                                std::to_string(lattice_id_jump_pair.second) + " has to hold the vacancy");
  }
  return first_is_vacancy ? lattice_id_jump_pair
                          : std::pair<size_t, size_t>{lattice_id_jump_pair.second, lattice_id_jump_pair.first};
}

double VacancyMigrationPredictor::E0FromCodes(const uint8_t *codes) const {
  const uint8_t jumping = codes[1];
  if (jumping >= can_jump_.size() || !can_jump_[jumping]) {
    throw std::invalid_argument("VacancyMigrationPredictor: the element " + energy_predictor_.GetSpecies().at(jumping) +
                                " has no barrier");
  }
  const size_t s = can_jump_.size();
  double eta = constant_[jumping];
  for (const auto &orbit : orbits_) {
    const double *weights = orbit.weights[jumping].data();
    const uint16_t *p = orbit.positions.data();
    const uint16_t *end = p + orbit.positions.size();
    if (orbit.size == 1) {
      for (; p != end; ++p) {
        eta += weights[codes[*p]];
      }
    } else if (orbit.size == 2) {
      for (; p != end; p += 2) {
        eta += weights[codes[p[0]] * s + codes[p[1]]];
      }
    } else {
      for (; p != end; p += orbit.size) {
        size_t code = 0;
        for (size_t i = 0; i < orbit.size; ++i) {
          code = code * s + codes[p[i]];
        }
        eta += weights[code];
      }
    }
  }
  switch (link_) {
    case Link::kSquare: return eta * eta;
    case Link::kSoftplus: {
      // scale * ln(1 + exp(x)) written so that exp() cannot overflow.
      const double x = eta / softplus_scale_;
      return softplus_scale_ * (std::max(x, 0.0) + std::log1p(std::exp(-std::abs(x))));
    }
    case Link::kIdentity: break;
  }
  return eta;
}

std::pair<double, double> VacancyMigrationPredictor::BarrierAndDiffFromCodes(const uint8_t *codes) const {
  const double de = energy_predictor_.GetDeFromJumpCodes(codes);
  const double e0 = E0FromCodes(codes);
  if (!HasOwnBarrier(e0, de)) {
    num_without_own_barrier_.fetch_add(1, std::memory_order_relaxed);
  }
  return {GetBarrierFromIntrinsic(e0, de), de};
}

std::pair<double, double> VacancyMigrationPredictor::GetBarrierAndDiffFromLatticeIdPair(
    const cfg::Config &config, const std::pair<size_t, size_t> &lattice_id_jump_pair) const {
  uint8_t codes[LatticeEnergyPredictor::kMaxSites];
  jump_sites_.FillCodes(config, energy_predictor_.GetCodeTable(), VacancyFirst(config, lattice_id_jump_pair), codes);
  std::pair<double, double> result;
  if (cache_.Get(codes, result)) {
    return result;
  }
  result = BarrierAndDiffFromCodes(codes);
  cache_.Add(codes, result);
  return result;
}

std::pair<double, double> VacancyMigrationPredictor::GetBarrierAndDiffFromAtomIdPair(
    const cfg::Config &config, const std::pair<size_t, size_t> &atom_id_jump_pair) const {
  return GetBarrierAndDiffFromLatticeIdPair(config, {config.GetLatticeIdFromAtomId(atom_id_jump_pair.first),
                                                     config.GetLatticeIdFromAtomId(atom_id_jump_pair.second)});
}

double VacancyMigrationPredictor::GetDe(const cfg::Config &config,
                                        const std::pair<size_t, size_t> &lattice_id_jump_pair) const {
  uint8_t codes[LatticeEnergyPredictor::kMaxSites];
  jump_sites_.FillCodes(config, energy_predictor_.GetCodeTable(), VacancyFirst(config, lattice_id_jump_pair), codes);
  return energy_predictor_.GetDeFromJumpCodes(codes);
}

double VacancyMigrationPredictor::GetE0(const cfg::Config &config,
                                        const std::pair<size_t, size_t> &lattice_id_jump_pair) const {
  uint8_t codes[LatticeEnergyPredictor::kMaxSites];
  jump_sites_.FillCodes(config, energy_predictor_.GetCodeTable(), VacancyFirst(config, lattice_id_jump_pair), codes);
  return E0FromCodes(codes);
}

size_t VacancyMigrationPredictor::GetNumSitesOfJump() const { return jump_offsets_.size(); }
}    // namespace pred

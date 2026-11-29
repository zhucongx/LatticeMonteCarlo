#include "LatticeEnergyPredictor.h"

#include "EnergyChangePredictorPairSite.h"
#include "EnergyPredictor.h"
#include "VacancyMigrationPredictorQuartic.h"
#include "cfg/test/TemporaryPath.hpp"
#include "pred/test/SyntheticModel.hpp"
#include "pred/test/SyntheticClusterModel.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <memory>
#include <random>
#include <stdexcept>

namespace pred {
class LatticeEnergyPredictorTest : public ::testing::Test {
 protected:
  static void SetUpTestSuite() {
    temporary_directory_ = std::make_unique<test::TemporaryDirectory>();
    directory_ = temporary_directory_->GetPath();
    config_ = MakeTestAlloy();
    model_ = test2::MakeRandomModel(31);
    model_filename_ = WriteModel(directory_ / "model.json", model_);
  }

  static void TearDownTestSuite() {
    temporary_directory_.reset();
  }

  static inline std::unique_ptr<test::TemporaryDirectory> temporary_directory_{};
  static inline std::filesystem::path directory_{};
  static inline cfg::Config config_{};
  static inline nlohmann::json model_{};
  static inline std::string model_filename_{};
};

TEST_F(LatticeEnergyPredictorTest, ReadsTheReachOfItsClustersFromTheFile) {
  const LatticeEnergyPredictor predictor(model_filename_, config_);
  EXPECT_EQ(predictor.GetReach(), 3);
  EXPECT_EQ(predictor.GetSpecies(), test2::Species());
  const auto &offsets = predictor.GetJumpOffsets();
  ASSERT_GE(offsets.size(), 2u);
  EXPECT_EQ(offsets[0], (Offset{0, 0, 0}));
  EXPECT_EQ(offsets[1], (Offset{1, 1, 0}));
}

TEST_F(LatticeEnergyPredictorTest, SwapOfTwoSitesChangesTheEnergyByTheDifferenceOfTheTotalEnergies) {
  const LatticeEnergyPredictor predictor(model_filename_, config_);
  const auto &frame = predictor.GetFrame();
  auto config = config_;
  std::mt19937_64 generator(3);
  std::uniform_int_distribution<size_t> pick(0, config.GetNumAtoms() - 1);
  const std::vector<Offset> near_offsets{{1, 1, 0}, {2, 0, 0}, {2, 1, 1}, {2, 2, 0}, {3, 1, 0}, {1, 0, 1},
                                         {3, 3, 0}, {4, 0, 0}, {2, 0, 2}, {3, 2, 1}, {0, 0, 0}};
  double energy = predictor.GetEnergy(config);
  size_t num_equal = 0;
  for (size_t trial = 0; trial < 400; ++trial) {
    // Neighbours and sites that share clusters, sites too far apart to share one, the site itself.
    const size_t first = pick(generator);
    const size_t second =
        trial % 2 == 0 ? frame.SiteAt(first, near_offsets[generator() % near_offsets.size()]) : pick(generator);
    if (config.GetElementAtLatticeId(first) == config.GetElementAtLatticeId(second)) {
      ++num_equal;
    }
    const double predicted = predictor.GetDeFromLatticeIdPair(config, {first, second});
    const double predicted_by_atoms = predictor.GetDeFromAtomIdPair(
        config, {config.GetAtomIdFromLatticeId(first), config.GetAtomIdFromLatticeId(second)});
    ASSERT_EQ(predicted, predicted_by_atoms);
    if (first == second) {
      ASSERT_EQ(predicted, 0.0);
      continue;
    }
    config.LatticeJump({first, second});
    const double new_energy = predictor.GetEnergy(config);
    ASSERT_NEAR(predicted, new_energy - energy, 1e-9) << "sites " << first << " and " << second;
    energy = new_energy;
  }
  EXPECT_GE(num_equal, 10u);
}

TEST_F(LatticeEnergyPredictorTest, SwapOfTheVacancyWorksInBothOrders) {
  const LatticeEnergyPredictor predictor(model_filename_, config_);
  const auto &frame = predictor.GetFrame();
  const size_t vacancy = config_.GetVacancyLatticeId();
  const double energy = predictor.GetEnergy(config_);
  for (const auto &offset : predictor.GetJumpOffsets()) {
    const size_t other = frame.SiteAt(vacancy, offset);
    auto swapped = config_;
    swapped.LatticeJump({vacancy, other});
    const double expected = predictor.GetEnergy(swapped) - energy;
    ASSERT_NEAR(predictor.GetDeFromLatticeIdPair(config_, {vacancy, other}), expected, 1e-9);
    ASSERT_NEAR(predictor.GetDeFromLatticeIdPair(config_, {other, vacancy}), expected, 1e-9);
  }
}

TEST_F(LatticeEnergyPredictorTest, ChangeOfOneSiteChangesTheEnergyByTheDifferenceOfTheTotalEnergies) {
  const LatticeEnergyPredictor predictor(model_filename_, config_);
  auto config = config_;
  std::mt19937_64 generator(4);
  const std::vector<Element> elements{Element("Al"), Element("Mg"), Element("Zn"), Element("X")};
  double energy = predictor.GetEnergy(config);
  for (size_t trial = 0; trial < 200; ++trial) {
    const size_t site = generator() % config.GetNumAtoms();
    const Element element = elements[generator() % elements.size()];
    const double predicted = predictor.GetDeFromLatticeIdSite(config, site, element);
    config.SetAtomElementTypeAtLattice(site, element);
    const double new_energy = predictor.GetEnergy(config);
    ASSERT_NEAR(predicted, new_energy - energy, 1e-9) << "site " << site;
    energy = new_energy;
  }
  EXPECT_THROW(static_cast<void>(predictor.GetDeFromLatticeIdSite(config, 0, Element("Cu"))), std::invalid_argument);
}

TEST_F(LatticeEnergyPredictorTest, ChangeOfOneSiteByAtomIdIsTheChangeByLatticeId) {
  const LatticeEnergyPredictor predictor(model_filename_, config_);
  const std::vector<Element> elements{Element("Al"), Element("Mg"), Element("Zn"), Element("X")};
  for (size_t atom_id = 0; atom_id < config_.GetNumAtoms(); atom_id += 7) {
    for (const auto element : elements) {
      ASSERT_EQ(predictor.GetDeFromAtomIdSite(config_, atom_id, element),
                predictor.GetDeFromLatticeIdSite(config_, config_.GetLatticeIdFromAtomId(atom_id), element));
    }
  }
  // An element that is not among the species has no code and would index past the tables.
  EXPECT_THROW(static_cast<void>(predictor.GetDeFromAtomIdSite(config_, 0, Element("Cu"))), std::invalid_argument);
  EXPECT_THROW(static_cast<void>(predictor.GetDeFromLatticeIdSite(config_, 0, Element("Sn"))), std::invalid_argument);
}

// The energy of a set of sites is meant for the difference between two configurations that differ only on these
// sites, as the formation energy of a solute cluster takes it: that difference has to be the difference of the total
// energies.
TEST_F(LatticeEnergyPredictorTest, EnergyOfSitesGivesTheDifferenceOfTheTotalEnergies) {
  const LatticeEnergyPredictor predictor(model_filename_, config_);
  const auto &frame = predictor.GetFrame();
  auto solvent_config = config_;
  for (size_t atom_id = 0; atom_id < solvent_config.GetNumAtoms(); ++atom_id) {
    solvent_config.SetAtomElementTypeAtAtom(atom_id, Element("Al"));
  }
  const double solvent_energy = predictor.GetEnergy(solvent_config);
  std::mt19937_64 generator(12);
  std::uniform_int_distribution<size_t> pick(0, config_.GetNumAtoms() - 1);
  const std::vector<Offset> near_offsets{{1, 1, 0}, {2, 0, 0}, {2, 1, 1}, {1, 0, 1}, {3, 1, 0}, {0, 1, 1}};
  for (size_t trial = 0; trial < 60; ++trial) {
    // Compact groups of sites that share clusters, scattered sites, single sites, and sites given twice.
    std::vector<size_t> atom_id_list{pick(generator)};
    const size_t size = 1 + trial % 12;
    while (atom_id_list.size() < size) {
      const size_t lattice_id = trial % 3 == 0
          ? pick(generator)
          : frame.SiteAt(config_.GetLatticeIdFromAtomId(atom_id_list[generator() % atom_id_list.size()]),
                         near_offsets[generator() % near_offsets.size()]);
      atom_id_list.push_back(config_.GetAtomIdFromLatticeId(lattice_id));
    }
    if (trial % 5 == 0) {
      atom_id_list.push_back(atom_id_list.front());
    }
    // The atoms of the group put into the pure solvent, as the formation energy of a cluster does.
    auto solute_config = solvent_config;
    for (const size_t atom_id : atom_id_list) {
      solute_config.SetAtomElementTypeAtAtom(atom_id, config_.GetElementAtAtomId(atom_id));
    }
    ASSERT_NEAR(predictor.GetEnergyOfAtomIdSites(solute_config, atom_id_list) -
                    predictor.GetEnergyOfAtomIdSites(solvent_config, atom_id_list),
                predictor.GetEnergy(solute_config) - solvent_energy, 1e-9)
        << "trial " << trial;
    // The other way round: the group taken out of the alloy.
    auto removed_config = config_;
    std::vector<size_t> lattice_id_list;
    for (const size_t atom_id : atom_id_list) {
      removed_config.SetAtomElementTypeAtAtom(atom_id, Element("Al"));
      lattice_id_list.push_back(config_.GetLatticeIdFromAtomId(atom_id));
    }
    ASSERT_NEAR(predictor.GetEnergyOfLatticeIdSites(config_, lattice_id_list) -
                    predictor.GetEnergyOfLatticeIdSites(removed_config, lattice_id_list),
                predictor.GetEnergy(config_) - predictor.GetEnergy(removed_config), 1e-9)
        << "trial " << trial;
  }
  // All sites together hold every cluster once.
  std::vector<size_t> all_sites(config_.GetNumAtoms());
  for (size_t lattice_id = 0; lattice_id < all_sites.size(); ++lattice_id) {
    all_sites[lattice_id] = lattice_id;
  }
  EXPECT_NEAR(predictor.GetEnergyOfLatticeIdSites(config_, all_sites), predictor.GetEnergy(config_), 1e-9);
  EXPECT_EQ(predictor.GetEnergyOfLatticeIdSites(config_, {}), 0.0);
}

TEST_F(LatticeEnergyPredictorTest, ChemicalPotentialIsTheChangeOfOneSiteOfThePureSolvent) {
  const LatticeEnergyPredictor predictor(model_filename_, config_);
  for (const std::string solvent : {"Al", "Mg"}) {
    const auto chemical_potential = predictor.GetChemicalPotential(Element(solvent));
    ASSERT_EQ(chemical_potential.size(), test2::Species().size());
    for (const size_t cells : {size_t{4}, size_t{5}}) {
      const auto pure = cfg::GenerateFCC({cells, cells, cells}, Element(solvent));
      const LatticeEnergyPredictor predictor_of_box(model_filename_, pure);
      for (const auto &species : test2::Species()) {
        const Element element(species);
        ASSERT_EQ(chemical_potential.count(element), 1u) << species;
        EXPECT_NEAR(chemical_potential.at(element), predictor_of_box.GetDeFromLatticeIdSite(pure, 17, element), 1e-12)
            << solvent << " " << species << " " << cells;
      }
    }
    EXPECT_EQ(chemical_potential.at(Element(solvent)), 0.0);
  }
  EXPECT_THROW(static_cast<void>(predictor.GetChemicalPotential(Element("Cu"))), std::invalid_argument);
}

TEST_F(LatticeEnergyPredictorTest, EnergyChangeFromJumpCodesIsTheDifferenceOfTheTotalEnergies) {
  const LatticeEnergyPredictor predictor(model_filename_, config_);
  const JumpSiteTable table(predictor.GetFrame(), predictor.GetJumpOffsets());
  std::vector<uint8_t> codes(table.Size());
  // A configuration with several vacancies, so that jumps of all kinds occur.
  auto config = config_;
  config.SetAtomElementTypeAtLattice(100, Element("X"));
  config.SetAtomElementTypeAtLattice(200, Element("X"));
  const double energy = predictor.GetEnergy(config);
  size_t num_jumps = 0;
  for (size_t first = 0; first < config.GetNumAtoms(); ++first) {
    for (const size_t second : config.GetFirstNeighborsAdjacencyList()[first]) {
      table.FillCodes(config, predictor.GetCodeTable(), {first, second}, codes.data());
      const double predicted = predictor.GetDeFromJumpCodes(codes.data());
      auto jumped = config;
      jumped.LatticeJump({first, second});
      ASSERT_NEAR(predicted, predictor.GetEnergy(jumped) - energy, 1e-9) << "jump " << first << " -> " << second;
      ASSERT_NEAR(predicted, predictor.GetDeFromLatticeIdPair(config, {first, second}), 1e-12);
      ++num_jumps;
    }
  }
  EXPECT_EQ(num_jumps, config.GetNumAtoms() * constants::kNumFirstNearestNeighbors);
}

TEST_F(LatticeEnergyPredictorTest, EnergyPerAtomOfThePureSolventDoesNotDependOnTheBoxSize) {
  const auto energy_per_atom = [&](const size_t cells) {
    const auto config = cfg::GenerateFCC({cells, cells, cells}, Element("Al"));
    const LatticeEnergyPredictor predictor(model_filename_, config);
    return predictor.GetEnergy(config) / static_cast<double>(config.GetNumAtoms());
  };
  const double reference = energy_per_atom(4);
  EXPECT_NEAR(energy_per_atom(5), reference, 1e-12);
  EXPECT_NEAR(energy_per_atom(6), reference, 1e-12);
}

// The energy of the synthetic model of the earlier predictors, written as a file with its clusters listed, gives the numbers of
// those predictors.
TEST_F(LatticeEnergyPredictorTest, ReproducesTheEnergiesOfTheLegacyPredictors) {
  const auto legacy_model = MakeSyntheticModel(config_, TestElementSet());
  const auto legacy_filename = WriteModel(directory_ / "legacy.json", legacy_model);
  nlohmann::json converted;
  converted["energy"] = test2::ConvertLegacyEnergy(legacy_model);
  const auto converted_filename = WriteModel(directory_ / "legacy_converted.json", converted);

  const EnergyPredictor legacy_energy(legacy_filename, TestElementSet());
  const EnergyChangePredictorPairSite legacy_change(legacy_filename, config_, TestElementSet());
  const VacancyMigrationPredictorQuartic legacy_barrier(legacy_filename, config_, TestElementSet());
  const LatticeEnergyPredictor predictor(converted_filename, config_);
  EXPECT_EQ(predictor.GetReach(), 2);

  auto config = config_;
  std::mt19937_64 generator(9);
  std::uniform_int_distribution<size_t> pick(0, config.GetNumAtoms() - 1);
  for (size_t step = 0; step < 80; ++step) {
    ASSERT_NEAR(predictor.GetEnergy(config), legacy_energy.GetEnergy(config), 1e-9) << "step " << step;
    const size_t first = pick(generator);
    const size_t second = step % 2 == 0 ? config.GetFirstNeighborsAdjacencyList()[first][generator() % 12]
                                        : pick(generator);
    ASSERT_NEAR(predictor.GetDeFromLatticeIdPair(config, {first, second}),
                legacy_change.GetDeFromLatticeIdPair(config, {first, second}), 1e-9) << "step " << step;
    const size_t vacancy = config.GetVacancyLatticeId();
    for (const size_t neighbor : config.GetFirstNeighborsAdjacencyList()[vacancy]) {
      ASSERT_NEAR(predictor.GetDeFromLatticeIdPair(config, {vacancy, neighbor}),
                  legacy_barrier.GetBarrierAndDiffFromLatticeIdPair(config, {vacancy, neighbor}).second, 1e-9)
          << "step " << step;
    }
    // Move the vacancy and swap two other sites.
    config.LatticeJump({vacancy, config.GetFirstNeighborsAdjacencyList()[vacancy][generator() % 12]});
    if (first != second && first != config.GetVacancyLatticeId() && second != config.GetVacancyLatticeId()) {
      config.LatticeJump({first, second});
    }
  }
}

TEST_F(LatticeEnergyPredictorTest, BoxesTooSmallForTheClustersAreRejected) {
  auto model = model_;
  model["energy"] = test2::MakeRandomEnergyBlock(5, 1.0, {{{0, 0, 0}, {1, 1, 0}}, {{0, 0, 0}, {4, 0, 0}}});
  const auto filename = WriteModel(directory_ / "long_pair.json", model);
  EXPECT_THROW(LatticeEnergyPredictor(filename, config_), std::runtime_error);
  const auto config = cfg::GenerateFCC({5, 5, 5}, Element("Al"));
  const LatticeEnergyPredictor predictor(filename, config);
  EXPECT_EQ(predictor.GetReach(), 4);
  EXPECT_THROW(LatticeEnergyPredictor(model_filename_, cfg::GenerateFCC({3, 3, 3}, Element("Al"))),
               std::runtime_error);
  EXPECT_THROW(LatticeEnergyPredictor(model_filename_, cfg::GenerateFCC({4, 4, 5}, Element("Al"))),
               std::runtime_error);
}

TEST_F(LatticeEnergyPredictorTest, MalformedFilesAreRejected) {
  const auto expect_rejected = [&](const nlohmann::json &model, const std::string &name) {
    const auto filename = WriteModel(directory_ / (name + ".json"), model);
    EXPECT_THROW(LatticeEnergyPredictor(filename, config_), std::runtime_error) << name;
  };
  EXPECT_THROW(LatticeEnergyPredictor((directory_ / "missing.json").string(), config_), std::runtime_error);
  {
    auto model = model_;
    model.erase("energy");
    expect_rejected(model, "no_energy");
  }
  {
    auto model = model_;
    model["energy"].erase("site");
    expect_rejected(model, "no_site");
  }
  {
    auto model = model_;
    model["energy"]["site"].erase(0);
    expect_rejected(model, "short_site");
  }
  {
    auto model = model_;
    model["energy"]["orbits"][2]["weights"].erase(0);
    expect_rejected(model, "short_table");
  }
  {
    auto model = model_;
    model["energy"]["orbits"][5]["weights"].push_back(0.0);
    expect_rejected(model, "long_table");
  }
  {
    auto model = model_;
    model["energy"]["species"][1] = "Qq";
    expect_rejected(model, "unknown_element");
  }
  {
    auto model = model_;
    model["energy"]["species"][3] = "Sn";    // the configuration has Zn
    expect_rejected(model, "element_not_among_species");
  }
  {
    auto model = model_;
    model["energy"]["species"][2] = "Sn";    // no vacancy
    expect_rejected(model, "no_vacancy");
  }
  {
    auto model = model_;
    model["energy"]["species"][2] = "Al";
    expect_rejected(model, "repeated_species");
  }
  {
    auto model = model_;
    model["energy"]["orbits"][6]["sites"][2] = {1, 1, 0};
    expect_rejected(model, "repeated_site");
  }
  {
    auto model = model_;
    model["energy"]["orbits"][0]["sites"][1] = {1, 0, 0};
    expect_rejected(model, "site_off_the_lattice");
  }
  {
    // The pair Al-Mg and the pair Mg-Al are one cluster.
    auto model = model_;
    model["energy"]["orbits"][0]["weights"][1] = model["energy"]["orbits"][0]["weights"][1].get<double>() + 0.1;
    expect_rejected(model, "asymmetric_pair");
  }
  {
    // The tetrahedron with Mg on one site: all four positions of Mg have to agree.
    auto model = model_;
    auto &weights = model["energy"]["orbits"][8]["weights"];
    weights[1] = weights[1].get<double>() + 0.1;
    expect_rejected(model, "asymmetric_tetrahedron");
  }
  {
    auto model = model_;
    model["energy"]["orbits"][0].erase("sites");
    expect_rejected(model, "no_sites");
  }
  {
    auto model = model_;
    model["energy"]["orbits"][0]["sites"][0] = "origin";
    expect_rejected(model, "site_not_a_list");
  }
}
}    // namespace pred

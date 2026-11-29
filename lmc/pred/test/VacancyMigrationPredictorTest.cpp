#include "VacancyMigrationPredictor.h"

#include "cfg/test/TemporaryPath.hpp"
#include "pred/test/SyntheticClusterModel.hpp"

#include <algorithm>
#include <cmath>
#include <gtest/gtest.h>
#include <memory>
#include <random>
#include <set>
#include <stdexcept>

namespace pred {
TEST(GetBarrierFromIntrinsic, IsTheIntrinsicBarrierWithoutEnergyChange) {
  for (const double e0 : {0.1, 0.5, 1.3}) {
    EXPECT_DOUBLE_EQ(GetBarrierFromIntrinsic(e0, 0.0), e0);
  }
  EXPECT_EQ(GetBarrierFromIntrinsic(0.0, 0.0), 0.0);
  EXPECT_EQ(GetBarrierFromIntrinsic(-0.2, 0.0), 0.0);
  EXPECT_EQ(GetBarrierFromIntrinsic(-0.2, 0.3), 0.3);
}

TEST(GetBarrierFromIntrinsic, BarriersOfAJumpAndOfTheJumpBackDifferByTheEnergyChange) {
  for (const double e0 : {-0.5, 0.0, 0.1, 0.5, 1.2}) {
    for (double de = -8.0; de <= 8.0; de += 0.01) {
      const double forward = GetBarrierFromIntrinsic(e0, de);
      const double backward = GetBarrierFromIntrinsic(e0, -de);
      ASSERT_NEAR(forward - backward, de, 1e-12) << "e0 " << e0 << " de " << de;
      ASSERT_GE(forward, std::max(de, 0.0) - 1e-15) << "e0 " << e0 << " de " << de;
    }
  }
}

TEST(GetBarrierFromIntrinsic, ValueAndSlopeAreContinuousAtTheEdgeOfTheDoubleWell) {
  const double h = 1e-6;
  for (const double e0 : {0.1, 0.6, 1.5}) {
    for (const double edge : {16.0 / 3.0 * e0, -16.0 / 3.0 * e0}) {
      const double below = GetBarrierFromIntrinsic(e0, edge - h);
      const double above = GetBarrierFromIntrinsic(e0, edge + h);
      EXPECT_NEAR(below, above, 1e-5) << "e0 " << e0 << " edge " << edge;
      EXPECT_NEAR(GetBarrierFromIntrinsic(e0, edge), std::max(edge, 0.0), 1e-12);
      // one-sided slopes from inside and from outside
      const double slope_inside = edge > 0 ? (below - GetBarrierFromIntrinsic(e0, edge - 2 * h)) / h
                                           : (GetBarrierFromIntrinsic(e0, edge + 2 * h) - above) / h;
      const double slope_outside = edge > 0 ? 1.0 : 0.0;
      EXPECT_NEAR(slope_inside, slope_outside, 1e-4) << "e0 " << e0 << " edge " << edge;
    }
  }
}

class VacancyMigrationPredictorTest : public ::testing::Test {
 protected:
  static void SetUpTestSuite() {
    temporary_directory_ = std::make_unique<test::TemporaryDirectory>();
    directory_ = temporary_directory_->GetPath();
    config_ = MakeTestAlloy();
    model_ = test2::MakeRandomModel(41);
    model_filename_ = WriteModel(directory_ / "model.json", model_);
  }

  static void TearDownTestSuite() {
    temporary_directory_.reset();
  }

  // e0 from the definition: the clusters that the eight operations of the jump make of the listed ones, told apart
  // by their sets of lattice sites, without the tables of the predictor.
  static double BruteForceE0(const nlohmann::json &model, const LatticeFrame &frame, const cfg::Config &config,
                             const size_t vacancy, const size_t atom) {
    const auto &barrier = model.at("barrier");
    const auto species = barrier.contains("species") ? barrier.at("species").get<std::vector<std::string>>()
                                                     : model.at("energy").at("species").get<std::vector<std::string>>();
    const auto code_of = [&](const size_t lattice_id) {
      const auto name = config.GetElementAtLatticeId(lattice_id).GetString();
      return static_cast<size_t>(std::find(species.begin(), species.end(), name) - species.begin());
    };
    const std::string jumping = config.GetElementAtLatticeId(atom).GetString();
    const size_t operation = LatticeFrame::OperationOfJump(frame.OffsetBetween(vacancy, atom));
    double eta = barrier.at("constant").at(jumping).get<double>();
    for (const auto &orbit : barrier.at("orbits")) {
      const auto sites = orbit.at("sites").get<std::vector<Offset>>();
      const auto weights = orbit.at("weights").at(jumping).get<std::vector<double>>();
      std::set<std::set<size_t>> seen;
      for (size_t j = 0; j < LatticeFrame::kNumJumpOperations; ++j) {
        std::vector<size_t> lattice_ids;
        for (const auto &site : sites) {
          lattice_ids.push_back(
              frame.SiteAt(vacancy, LatticeFrame::Apply(operation, LatticeFrame::ApplyOfJump(j, site))));
        }
        if (!seen.emplace(lattice_ids.begin(), lattice_ids.end()).second) {
          continue;
        }
        size_t code = 0;
        for (const size_t lattice_id : lattice_ids) {
          code = code * species.size() + code_of(lattice_id);
        }
        eta += weights.at(code);
      }
    }
    if (barrier.at("link") == "softplus") {
      const double scale = barrier.at("scale").get<double>();
      return scale * std::log(1.0 + std::exp(eta / scale));
    }
    return barrier.at("link") == "square" ? eta * eta : eta;
  }

  static inline std::unique_ptr<test::TemporaryDirectory> temporary_directory_{};
  static inline std::filesystem::path directory_{};
  static inline cfg::Config config_{};
  static inline nlohmann::json model_{};
  static inline std::string model_filename_{};
};

TEST_F(VacancyMigrationPredictorTest, JumpAndJumpBackObeyDetailedBalance) {
  const VacancyMigrationPredictor predictor(model_filename_, config_);
  const auto &energy_predictor = predictor.GetEnergyPredictor();
  auto config = config_;
  std::mt19937_64 generator(5);
  double energy = energy_predictor.GetEnergy(config);
  for (size_t step = 0; step < 80; ++step) {
    const size_t vacancy = config.GetVacancyLatticeId();
    const size_t target = config.GetFirstNeighborsAdjacencyList()[vacancy][generator() % 12];
    const auto [forward_barrier, forward_change] = predictor.GetBarrierAndDiffFromLatticeIdPair(config, {vacancy, target});
    const double forward_e0 = predictor.GetE0(config, {vacancy, target});
    ASSERT_EQ(predictor.GetDe(config, {vacancy, target}), forward_change);
    ASSERT_GT(forward_barrier, 0.0);
    config.LatticeJump({vacancy, target});
    const double new_energy = energy_predictor.GetEnergy(config);
    ASSERT_NEAR(forward_change, new_energy - energy, 1e-9) << "step " << step;
    // The vacancy is now at `target`.
    const auto [backward_barrier, backward_change] =
        predictor.GetBarrierAndDiffFromLatticeIdPair(config, {target, vacancy});
    ASSERT_NEAR(backward_change, -forward_change, 1e-12) << "step " << step;
    ASSERT_NEAR(forward_barrier - backward_barrier, forward_change, 1e-10) << "step " << step;
    ASSERT_NEAR(predictor.GetE0(config, {target, vacancy}), forward_e0, 1e-12) << "step " << step;
    energy = new_energy;
  }
}

TEST_F(VacancyMigrationPredictorTest, BothOrdersOfThePairGiveTheSameNumbers) {
  const VacancyMigrationPredictor predictor(model_filename_, config_);
  const size_t vacancy = config_.GetVacancyLatticeId();
  for (const size_t neighbor : config_.GetFirstNeighborsAdjacencyList()[vacancy]) {
    const auto forward = predictor.GetBarrierAndDiffFromLatticeIdPair(config_, {vacancy, neighbor});
    const auto reversed = predictor.GetBarrierAndDiffFromLatticeIdPair(config_, {neighbor, vacancy});
    EXPECT_EQ(forward, reversed);
    const auto by_atoms = predictor.GetBarrierAndDiffFromAtomIdPair(
        config_, {config_.GetAtomIdFromLatticeId(neighbor), config_.GetAtomIdFromLatticeId(vacancy)});
    EXPECT_EQ(forward, by_atoms);
    EXPECT_NEAR(forward.second, predictor.GetEnergyPredictor().GetDeFromLatticeIdPair(config_, {vacancy, neighbor}),
                1e-12);
  }
}

TEST_F(VacancyMigrationPredictorTest, E0AgreesWithABruteForceSumOverTheClusters) {
  for (const std::string &link : std::vector<std::string>{"square", "identity", "softplus"}) {
    auto model = model_;
    model["barrier"] = test2::MakeRandomBarrierBlock(43, link);
    const auto filename = WriteModel(directory_ / ("brute_force_" + link + ".json"), model);
    const VacancyMigrationPredictor predictor(filename, config_);
    const auto &frame = predictor.GetEnergyPredictor().GetFrame();
    auto config = config_;
    for (size_t step = 0; step < 30; ++step) {
      const size_t vacancy = config.GetVacancyLatticeId();
      for (const size_t neighbor : config.GetFirstNeighborsAdjacencyList()[vacancy]) {
        ASSERT_NEAR(predictor.GetE0(config, {vacancy, neighbor}), BruteForceE0(model, frame, config, vacancy, neighbor),
                    1e-12) << link << ", step " << step;
      }
      config.LatticeJump({vacancy, config.GetFirstNeighborsAdjacencyList()[vacancy][(5 * step) % 12]});
    }
  }
}

TEST_F(VacancyMigrationPredictorTest, TheSoftplusLinkStaysPositiveAndBecomesEtaForLargeEta) {
  // The same tables with a constant moved by `shift`: eta of the identity link, e0 of the softplus link.
  const double scale = 0.1;
  const size_t vacancy = config_.GetVacancyLatticeId();
  const size_t neighbor = config_.GetFirstNeighborsAdjacencyList()[vacancy][0];
  double previous = -1.0;
  for (const double shift : {-100.0, -5.0, -0.7, -0.5, 0.0, 0.5, 5.0, 100.0}) {
    auto model = model_;
    model["barrier"] = test2::MakeRandomBarrierBlock(43, "softplus");
    for (auto &constant : model["barrier"]["constant"]) {
      constant = constant.get<double>() + shift;
    }
    const auto name = "softplus_" + std::to_string(static_cast<int>(10 * shift));
    const VacancyMigrationPredictor softplus(WriteModel(directory_ / (name + ".json"), model), config_);
    model["barrier"]["link"] = "identity";
    const VacancyMigrationPredictor identity(WriteModel(directory_ / (name + "_identity.json"), model), config_);
    const double eta = identity.GetE0(config_, {vacancy, neighbor});
    const double e0 = softplus.GetE0(config_, {vacancy, neighbor});
    ASSERT_TRUE(std::isfinite(e0)) << shift;
    EXPECT_GE(e0, 0.0) << shift;
    EXPECT_GE(e0, eta) << shift;
    EXPECT_GT(e0, previous) << shift;
    previous = e0;
    if (eta > 5.0) {
      EXPECT_NEAR(e0, eta, 1e-12) << shift;
    } else if (eta > -5.0) {
      EXPECT_GT(e0, 0.0) << shift;
      EXPECT_NEAR(e0, scale * std::log(1.0 + std::exp(eta / scale)), 1e-12) << shift;
    } else {
      // exp(eta / scale) underflows: no barrier of its own, the barrier is max(de, 0).
      const auto [barrier, de] = softplus.GetBarrierAndDiffFromLatticeIdPair(config_, {vacancy, neighbor});
      EXPECT_EQ(barrier, std::max(de, 0.0)) << shift;
    }
  }
}

TEST_F(VacancyMigrationPredictorTest, CachedResultsAreTheUncachedOnesToTheLastBit) {
  const VacancyMigrationPredictor plain(model_filename_, config_);
  const VacancyMigrationPredictor cached(model_filename_, config_, 1000);
  const VacancyMigrationPredictor small_cache(model_filename_, config_, 5);
  auto config = config_;
  std::mt19937_64 generator(6);
  for (size_t step = 0; step < 100; ++step) {
    const size_t vacancy = config.GetVacancyLatticeId();
    for (const size_t neighbor : config.GetFirstNeighborsAdjacencyList()[vacancy]) {
      const auto expected = plain.GetBarrierAndDiffFromLatticeIdPair(config, {vacancy, neighbor});
      for (int repetition = 0; repetition < 2; ++repetition) {
        ASSERT_EQ(cached.GetBarrierAndDiffFromLatticeIdPair(config, {vacancy, neighbor}), expected);
        ASSERT_EQ(small_cache.GetBarrierAndDiffFromLatticeIdPair(config, {neighbor, vacancy}), expected);
      }
    }
    // Back and forth half of the time, so that the cache is hit.
    config.LatticeJump({vacancy, config.GetFirstNeighborsAdjacencyList()[vacancy][generator() % 3]});
  }
}

TEST_F(VacancyMigrationPredictorTest, JumpsWithRotatedEqualSurroundingsGiveTheSameNumbersToTheLastBit) {
  const auto pure = cfg::GenerateFCC({6, 6, 6}, Element("Al"));
  const VacancyMigrationPredictor predictor(model_filename_, pure);
  const auto &frame = predictor.GetEnergyPredictor().GetFrame();
  // GetJumpOffsets() of the energy, then the sites of the barrier.
  std::vector<Offset> offsets = predictor.GetEnergyPredictor().GetJumpOffsets();
  for (const auto &orbit : model_.at("barrier").at("orbits")) {
    for (const auto &site : orbit.at("sites").get<std::vector<Offset>>()) {
      for (size_t j = 0; j < LatticeFrame::kNumJumpOperations; ++j) {
        const auto image = LatticeFrame::ApplyOfJump(j, site);
        if (std::find(offsets.begin(), offsets.end(), image) == offsets.end()) {
          offsets.push_back(image);
        }
      }
    }
  }
  ASSERT_EQ(offsets.size(), predictor.GetNumSitesOfJump());
  const std::vector<Element> elements{Element("Al"), Element("Mg"), Element("Zn")};
  std::mt19937_64 generator(17);
  for (int trial = 0; trial < 5; ++trial) {
    std::vector<Element> surroundings;
    for (size_t n = 0; n < offsets.size(); ++n) {
      surroundings.push_back(n == 0 ? Element("X") : elements[generator() % elements.size()]);
    }
    std::pair<double, double> expected{};
    double expected_e0 = 0.0;
    bool first_jump = true;
    for (const size_t first : {size_t{0}, size_t{301}, size_t{555}}) {
      for (const size_t second : pure.GetFirstNeighborsAdjacencyList()[first]) {
        auto config = pure;
        const size_t operation = LatticeFrame::OperationOfJump(frame.OffsetBetween(first, second));
        for (size_t n = 0; n < offsets.size(); ++n) {
          config.SetAtomElementTypeAtLattice(frame.SiteAt(first, LatticeFrame::Apply(operation, offsets[n])),
                                             surroundings[n]);
        }
        const auto actual = predictor.GetBarrierAndDiffFromLatticeIdPair(config, {first, second});
        const double e0 = predictor.GetE0(config, {first, second});
        if (first_jump) {
          expected = actual;
          expected_e0 = e0;
          first_jump = false;
          ASSERT_TRUE(std::isfinite(actual.first));
        }
        ASSERT_EQ(actual, expected) << "trial " << trial << ", jump " << first << " -> " << second;
        ASSERT_EQ(e0, expected_e0) << "trial " << trial << ", jump " << first << " -> " << second;
      }
    }
  }
}

TEST_F(VacancyMigrationPredictorTest, CountsTheJumpsWithoutABarrierOfTheirOwn) {
  // Energies large against e0, so that many jumps are beyond the edge of the double well.
  auto model = model_;
  model["energy"] = test2::MakeRandomEnergyBlock(42, 15.0);
  const auto filename = WriteModel(directory_ / "scaled.json", model);
  const VacancyMigrationPredictor predictor(filename, config_);
  const VacancyMigrationPredictor cached(filename, config_, 100);
  auto config = config_;
  size_t expected = 0;
  size_t num_jumps = 0;
  for (size_t step = 0; step < 30; ++step) {
    const size_t vacancy = config.GetVacancyLatticeId();
    for (const size_t neighbor : config.GetFirstNeighborsAdjacencyList()[vacancy]) {
      const double de = predictor.GetDe(config, {vacancy, neighbor});
      const double e0 = predictor.GetE0(config, {vacancy, neighbor});
      const auto [barrier, change] = predictor.GetBarrierAndDiffFromLatticeIdPair(config, {vacancy, neighbor});
      ASSERT_EQ(change, de);
      const bool own = e0 > 0.0 && std::abs(de) < 16.0 / 3.0 * e0;
      if (!own) {
        ++expected;
        ASSERT_EQ(barrier, std::max(de, 0.0));
      }
      ++num_jumps;
      static_cast<void>(cached.GetBarrierAndDiffFromLatticeIdPair(config, {vacancy, neighbor}));
      static_cast<void>(cached.GetBarrierAndDiffFromLatticeIdPair(config, {vacancy, neighbor}));
    }
    config.LatticeJump({vacancy, config.GetFirstNeighborsAdjacencyList()[vacancy][(7 * step) % 12]});
  }
  EXPECT_EQ(predictor.GetNumWithoutOwnBarrier(), expected);
  EXPECT_GT(expected, num_jumps / 10);
  EXPECT_LT(expected, num_jumps);
  // Values from the cache are not counted again.
  EXPECT_LE(cached.GetNumWithoutOwnBarrier(), expected);
  const VacancyMigrationPredictor unscaled(model_filename_, config_);
  static_cast<void>(unscaled.GetBarrierAndDiffFromLatticeIdPair(config_, {0, config_.GetFirstNeighborsAdjacencyList()[0][0]}));
  EXPECT_EQ(unscaled.GetNumWithoutOwnBarrier(), 0u);
}

// The species of the barrier may be listed in another order and include more elements; the tables are read by name.
TEST_F(VacancyMigrationPredictorTest, BarrierSpeciesAreMatchedByName) {
  const std::vector<std::string> other_species{"Zn", "X", "Sn", "Mg", "Al"};
  const auto &species = test2::Species();
  auto model = model_;
  auto &barrier = model["barrier"];
  barrier["species"] = other_species;
  const size_t s = species.size();
  const size_t t = other_species.size();
  for (auto &orbit : barrier["orbits"]) {
    const size_t size = orbit["sites"].size();
    for (auto &[element, table] : orbit["weights"].items()) {
      const auto old_table = table.get<std::vector<double>>();
      std::vector<double> new_table(test2::Power(t, size), 0.0);
      for (size_t code = 0; code < new_table.size(); ++code) {
        size_t old_code = 0;
        bool known = true;
        for (size_t i = 0; i < size; ++i) {
          const auto &name = other_species[(code / test2::Power(t, size - 1 - i)) % t];
          const auto it = std::find(species.begin(), species.end(), name);
          known = known && it != species.end();
          old_code = old_code * s + static_cast<size_t>(it - species.begin());
        }
        new_table[code] = known ? old_table[old_code] : 0.0;
      }
      table = new_table;
    }
  }
  const VacancyMigrationPredictor reference(model_filename_, config_);
  const VacancyMigrationPredictor predictor(WriteModel(directory_ / "other_species.json", model), config_);
  const size_t vacancy = config_.GetVacancyLatticeId();
  for (const size_t neighbor : config_.GetFirstNeighborsAdjacencyList()[vacancy]) {
    EXPECT_EQ(predictor.GetBarrierAndDiffFromLatticeIdPair(config_, {vacancy, neighbor}),
              reference.GetBarrierAndDiffFromLatticeIdPair(config_, {vacancy, neighbor}));
  }
}

TEST_F(VacancyMigrationPredictorTest, PairsWithoutExactlyOneVacancyAreRejected) {
  const VacancyMigrationPredictor predictor(model_filename_, config_);
  const size_t vacancy = config_.GetVacancyLatticeId();
  const size_t neighbor = config_.GetFirstNeighborsAdjacencyList()[vacancy][0];
  const size_t other = config_.GetFirstNeighborsAdjacencyList()[neighbor][0] == vacancy
                           ? config_.GetFirstNeighborsAdjacencyList()[neighbor][1]
                           : config_.GetFirstNeighborsAdjacencyList()[neighbor][0];
  EXPECT_THROW(static_cast<void>(predictor.GetBarrierAndDiffFromLatticeIdPair(config_, {neighbor, other})),
               std::invalid_argument);
  auto two_vacancies = config_;
  two_vacancies.SetAtomElementTypeAtLattice(neighbor, Element("X"));
  EXPECT_THROW(static_cast<void>(predictor.GetBarrierAndDiffFromLatticeIdPair(two_vacancies, {vacancy, neighbor})),
               std::invalid_argument);
  const size_t far = predictor.GetEnergyPredictor().GetFrame().SiteAt(vacancy, {2, 0, 0});
  EXPECT_THROW(static_cast<void>(predictor.GetBarrierAndDiffFromLatticeIdPair(config_, {vacancy, far})),
               std::out_of_range);
}

TEST_F(VacancyMigrationPredictorTest, SurroundingsThatReachTooFarNeedALargerBox) {
  auto model = model_;
  model["barrier"]["orbits"].push_back({{"sites", {{5, 1, 0}}}, {"weights", {{"Al", {0, 0, 0, 0}},
                                                                             {"Mg", {0, 0, 0, 0}},
                                                                             {"Zn", {0, 0, 0, 0}}}}});
  const auto filename = WriteModel(directory_ / "far_site.json", model);
  EXPECT_THROW(VacancyMigrationPredictor(filename, config_), std::runtime_error);
  const auto config = cfg::GenerateFCC({5, 5, 5}, Element("Al"));
  const VacancyMigrationPredictor predictor(filename, config);
  const VacancyMigrationPredictor reference(model_filename_, config);
  auto with_vacancy = config;
  with_vacancy.SetAtomElementTypeAtLattice(0, Element("X"));
  const size_t neighbor = config.GetFirstNeighborsAdjacencyList()[0][3];
  EXPECT_EQ(predictor.GetBarrierAndDiffFromLatticeIdPair(with_vacancy, {0, neighbor}),
            reference.GetBarrierAndDiffFromLatticeIdPair(with_vacancy, {0, neighbor}));
}

TEST_F(VacancyMigrationPredictorTest, MalformedBarrierBlocksAreRejected) {
  const auto expect_rejected = [&](const nlohmann::json &model, const std::string &name) {
    const auto filename = WriteModel(directory_ / (name + ".json"), model);
    EXPECT_THROW(VacancyMigrationPredictor(filename, config_), std::runtime_error) << name;
  };
  {
    auto model = model_;
    model.erase("barrier");
    expect_rejected(model, "no_barrier");
  }
  {
    auto model = model_;
    model["barrier"]["link"] = "cube";
    expect_rejected(model, "unknown_link");
  }
  {
    auto model = model_;
    model["barrier"].erase("link");
    expect_rejected(model, "no_link");
  }
  {
    auto model = model_;
    model["barrier"]["link"] = "softplus";
    expect_rejected(model, "softplus_without_scale");
    for (const double scale : {0.0, -0.1}) {
      model["barrier"]["scale"] = scale;
      expect_rejected(model, "softplus_scale_not_above_zero");
    }
    model["barrier"]["scale"] = "0.1";
    expect_rejected(model, "softplus_scale_not_a_number");
  }
  {
    auto model = model_;
    model["barrier"].erase("constant");
    expect_rejected(model, "no_constant");
  }
  {
    auto model = model_;
    model["barrier"]["constant"]["Qq"] = 0.5;
    expect_rejected(model, "unknown_element_in_constant");
  }
  {
    auto model = model_;
    model["barrier"]["constant"]["X"] = 0.5;
    expect_rejected(model, "vacancy_in_constant");
  }
  {
    // Zn is in the configuration but cannot jump.
    auto model = model_;
    model["barrier"]["constant"].erase("Zn");
    for (auto &orbit : model["barrier"]["orbits"]) {
      orbit["weights"].erase("Zn");
    }
    expect_rejected(model, "element_of_configuration_cannot_jump");
  }
  {
    auto model = model_;
    model["barrier"]["orbits"][0]["weights"].erase("Mg");
    expect_rejected(model, "missing_table");
  }
  {
    auto model = model_;
    model["barrier"]["orbits"][4]["weights"]["Al"].erase(0);
    expect_rejected(model, "short_table");
  }
  {
    auto model = model_;
    model["barrier"]["orbits"][4]["sites"][1] = {0, 0, 0};
    expect_rejected(model, "cluster_with_the_vacancy_site");
  }
  {
    auto model = model_;
    model["barrier"]["orbits"][0]["sites"][0] = {1, 1, 0};
    expect_rejected(model, "cluster_with_the_atom_site");
  }
  {
    auto model = model_;
    model["barrier"]["orbits"][5]["sites"][1] = model["barrier"]["orbits"][5]["sites"][0];
    expect_rejected(model, "repeated_site");
  }
  {
    // (1, 0, 1) and (0, 1, 1) change places under the mirror x <-> y, which keeps the jump.
    auto model = model_;
    auto &weights = model["barrier"]["orbits"][6]["weights"]["Mg"];
    weights[1] = weights[1].get<double>() + 0.1;
    expect_rejected(model, "asymmetric_table");
  }
  {
    auto model = model_;
    model["barrier"]["species"] = {"Al", "Mg", "X"};
    expect_rejected(model, "species_without_an_element_of_the_energy");
  }
  {
    auto model = model_;
    model["barrier"]["species"] = {"Al", "Mg", "X", "Zn", "Qq"};
    expect_rejected(model, "unknown_barrier_species");
  }
}
}    // namespace pred

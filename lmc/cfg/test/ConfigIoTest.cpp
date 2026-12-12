#include "Config.h"
#include "cfg/test/TemporaryPath.hpp"

#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <sstream>
#include <string>
#include <vector>

namespace cfg {
namespace {
// 256 sites of Al with a few solutes and one vacancy.
Config MakeAlloy() {
  auto config = GenerateFCC({4, 4, 4}, Element("Al"));
  config.SetAtomElementTypeAtLattice(0, Element("X"));
  for (size_t lattice_id = 5; lattice_id < config.GetNumAtoms(); lattice_id += 7) {
    config.SetAtomElementTypeAtLattice(lattice_id, Element(lattice_id % 2 == 0 ? "Mg" : "Zn"));
  }
  return config;
}

void ExpectSameAtoms(const Config &expected, const Config &actual) {
  ASSERT_EQ(expected.GetNumAtoms(), actual.GetNumAtoms());
  for (size_t atom_id = 0; atom_id < expected.GetNumAtoms(); ++atom_id) {
    ASSERT_EQ(expected.GetElementAtAtomId(atom_id), actual.GetElementAtAtomId(atom_id)) << "atom " << atom_id;
    const auto &expected_position =
        expected.GetLatticeVector()[expected.GetLatticeIdFromAtomId(atom_id)].GetRelativePosition();
    const auto &actual_position =
        actual.GetLatticeVector()[actual.GetLatticeIdFromAtomId(atom_id)].GetRelativePosition();
    for (const auto dimension: All_Dimensions) {
      ASSERT_NEAR(expected_position[dimension], actual_position[dimension], 1e-12) << "atom " << atom_id;
    }
  }
}
}    // namespace

TEST(ConfigIo, PlainAndCompressedFilesRoundTrip) {
  const test::TemporaryDirectory temporary_directory;
  const auto &directory = temporary_directory.GetPath();
  const auto config = MakeAlloy();
  for (const std::string name: {"alloy.cfg", "alloy.cfg.gz"}) {
    const auto filename = (directory / name).string();
    config.WriteConfig(filename);
    ExpectSameAtoms(config, Config::ReadConfig(filename));
  }
}

// The auxiliary values used to be written to the wrong stream: ahead of the header in a plain file, and as plain
// text inside the gzip stream of a compressed one.
TEST(ConfigIo, AuxiliaryColumnsStayWithTheirAtoms) {
  const test::TemporaryDirectory temporary_directory;
  const auto &directory = temporary_directory.GetPath();
  const auto config = MakeAlloy();
  std::vector<double> marker(config.GetNumAtoms());
  for (size_t atom_id = 0; atom_id < marker.size(); ++atom_id) {
    marker[atom_id] = 1000.0 + static_cast<double>(atom_id);
  }
  const auto plain = (directory / "marked.cfg").string();
  config.WriteExtendedConfig(plain, {{"marker", marker}});

  std::ifstream ifs(plain);
  std::string line;
  while (std::getline(ifs, line) && line.rfind("auxiliary[3]", 0) != 0) {}
  ASSERT_TRUE(ifs.good()) << "the header of the auxiliary column is missing";
  for (size_t atom_id = 0; atom_id < marker.size(); ++atom_id) {
    std::getline(ifs, line);    // mass
    std::getline(ifs, line);    // element
    ASSERT_TRUE(static_cast<bool>(std::getline(ifs, line))) << "atom " << atom_id;
    std::istringstream line_stream(line);
    std::vector<double> columns;
    for (double value; line_stream >> value;) {
      columns.push_back(value);
    }
    ASSERT_EQ(columns.size(), 7u) << "atom " << atom_id << ": " << line;
    ASSERT_DOUBLE_EQ(columns.back(), marker[atom_id]);
  }

  const auto compressed = (directory / "marked.cfg.gz").string();
  config.WriteExtendedConfig(compressed, {{"marker", marker}});
  ExpectSameAtoms(config, Config::ReadConfig(compressed));
}

TEST(ConfigIo, TruncatedFileIsRejected) {
  const test::TemporaryDirectory temporary_directory;
  const auto &directory = temporary_directory.GetPath();
  const auto filename = (directory / "alloy.cfg").string();
  MakeAlloy().WriteConfig(filename);
  std::filesystem::resize_file(filename, std::filesystem::file_size(filename) / 2);
  EXPECT_THROW(Config::ReadConfig(filename), std::runtime_error);
}

TEST(ConfigIo, MissingInputAndUnwritableOutputAreReported) {
  const test::TemporaryDirectory temporary_directory;
  const auto &directory = temporary_directory.GetPath();
  EXPECT_THROW(Config::ReadConfig((directory / "nothing.cfg").string()), std::runtime_error);
  const auto config = MakeAlloy();
  EXPECT_THROW(config.WriteConfig((directory / "no_such_directory" / "alloy.cfg").string()), std::runtime_error);
  EXPECT_THROW(config.WriteConfig((directory / "no_such_directory" / "alloy.cfg.gz").string()), std::runtime_error);
  EXPECT_THROW(config.WriteMap((directory / "no_such_directory" / "map0.txt").string()), std::runtime_error);
}

namespace {
void ExpectSameSitesAndNeighbors(const Config &expected, const Config &actual) {
  ExpectSameAtoms(expected, actual);
  for (size_t atom_id = 0; atom_id < expected.GetNumAtoms(); ++atom_id) {
    ASSERT_EQ(expected.GetLatticeIdFromAtomId(atom_id), actual.GetLatticeIdFromAtomId(atom_id)) << "atom " << atom_id;
  }
  EXPECT_EQ(expected.GetFirstNeighborsAdjacencyList(), actual.GetFirstNeighborsAdjacencyList());
  EXPECT_EQ(expected.GetSecondNeighborsAdjacencyList(), actual.GetSecondNeighborsAdjacencyList());
  EXPECT_EQ(expected.GetThirdNeighborsAdjacencyList(), actual.GetThirdNeighborsAdjacencyList());
}
}    // namespace

// The analysis reads the frames of a run without finding their neighbors and takes the lists of the first frame.
TEST(ConfigIo, AFrameWithTheSitesOfTheReferenceTakesItsNeighbors) {
  const test::TemporaryDirectory temporary_directory;
  const auto &directory = temporary_directory.GetPath();
  auto config = MakeAlloy();
  const auto first = (directory / "first.cfg.gz").string();
  config.WriteConfig(first);
  auto reference = Config::ReadConfig(first);
  reference.ReassignLatticeVector();

  // Later in the run the atoms sit on other sites, so the sites come in another order in the file.
  for (size_t lattice_id = 0; lattice_id + 1 < config.GetNumAtoms(); lattice_id += 3) {
    config.LatticeJump({lattice_id, config.GetFirstNeighborsAdjacencyList()[lattice_id][lattice_id % 12]});
  }
  const auto later = (directory / "later.cfg.gz").string();
  config.WriteConfig(later);

  auto expected = Config::ReadConfig(later);
  expected.ReassignLatticeVector();
  auto actual = Config::ReadConfig(later, false);
  EXPECT_TRUE(actual.GetFirstNeighborsAdjacencyList().empty());
  actual.ReassignLatticeVector(reference);
  ExpectSameSitesAndNeighbors(expected, actual);
}

TEST(ConfigIo, AFrameWithOtherSitesThanTheReferenceFindsItsOwnNeighbors) {
  const test::TemporaryDirectory temporary_directory;
  const auto &directory = temporary_directory.GetPath();
  const auto first = (directory / "first.cfg.gz").string();
  MakeAlloy().WriteConfig(first);
  auto reference = Config::ReadConfig(first);
  reference.ReassignLatticeVector();

  // Another number of sites, and the same number of sites in another box.
  for (const bool other_box: {false, true}) {
    const auto config = GenerateFCC(other_box ? Factor_t{4, 4, 4} : Factor_t{5, 4, 4}, Element("Al"));
    const auto other = (directory / "other.cfg").string();
    config.WriteConfig(other);
    if (other_box) {
      std::stringstream text;
      text << std::ifstream(other).rdbuf();
      auto content = text.str();
      const std::string key = "H0(1,1) = ";
      const auto begin = content.find(key) + key.size();
      content.replace(begin, content.find(' ', begin) - begin, "17");
      std::ofstream(other) << content;
    }
    auto expected = Config::ReadConfig(other);
    expected.ReassignLatticeVector();
    auto actual = Config::ReadConfig(other, false);
    actual.ReassignLatticeVector(reference);
    ExpectSameSitesAndNeighbors(expected, actual);
    EXPECT_EQ(actual.GetFirstNeighborsAdjacencyList().size(), actual.GetNumAtoms());
  }
}
}    // namespace cfg

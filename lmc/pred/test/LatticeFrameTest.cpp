#include "LatticeFrame.h"

#include "Constants.hpp"

#include <algorithm>
#include <cmath>
#include <gtest/gtest.h>
#include <random>
#include <set>
#include <stdexcept>

namespace pred {
namespace {
// The site whose relative position is that of `lattice_id` moved by `offset` half lattice constants, found by
// comparing positions, without the integer grid of LatticeFrame.
size_t SiteByPosition(const cfg::Config &config, const size_t cells, const size_t lattice_id, const Offset &offset) {
  const auto &start = config.GetLatticeVector()[lattice_id].GetRelativePosition();
  for (const auto &lattice : config.GetLatticeVector()) {
    const auto &position = lattice.GetRelativePosition();
    bool same = true;
    for (size_t k = 0; k < 3; ++k) {
      double difference = start[k] + static_cast<double>(offset[k]) / static_cast<double>(2 * cells) - position[k];
      difference -= std::round(difference);
      same = same && std::abs(difference) < 1e-6;
    }
    if (same) {
      return lattice.GetId();
    }
  }
  return config.GetNumAtoms();
}

std::vector<Offset> FirstNeighborOffsets() {
  std::vector<Offset> offsets;
  for (int x = -1; x <= 1; ++x) {
    for (int y = -1; y <= 1; ++y) {
      for (int z = -1; z <= 1; ++z) {
        if (std::abs(x) + std::abs(y) + std::abs(z) == 2) {
          offsets.push_back({x, y, z});
        }
      }
    }
  }
  return offsets;
}

// All sites of the FCC lattice with |coordinate| <= reach, and a few further away along one axis.
std::vector<Offset> OffsetsUpTo(const int reach) {
  std::vector<Offset> offsets{{0, 0, 0}, {1, 1, 0}};
  for (int x = -reach; x <= reach; ++x) {
    for (int y = -reach; y <= reach; ++y) {
      for (int z = -reach; z <= reach; ++z) {
        const Offset offset{x, y, z};
        if ((x + y + z) % 2 == 0 && offset != Offset{0, 0, 0} && offset != Offset{1, 1, 0}) {
          offsets.push_back(offset);
        }
      }
    }
  }
  return offsets;
}

// An operation is fixed by its image of a vector with three different lengths.
constexpr Offset kGeneric{1, 2, 3};
}    // namespace

TEST(LatticeFrame, SiteAtAgreesWithThePositionsOfTheConfiguration) {
  for (const size_t cells : {size_t{3}, size_t{5}}) {
    const auto config = cfg::GenerateFCC({cells, cells, cells}, Element("Al"));
    const LatticeFrame frame(config, 1);
    EXPECT_EQ(frame.GetNumCells(), cells);
    EXPECT_EQ(frame.GetNumSites(), config.GetNumAtoms());
    std::mt19937_64 generator(7);
    const auto offsets = OffsetsUpTo(4);
    for (int trial = 0; trial < 300; ++trial) {
      const size_t site = generator() % config.GetNumAtoms();
      const auto &offset = offsets[generator() % offsets.size()];
      ASSERT_EQ(frame.SiteAt(site, offset), SiteByPosition(config, cells, site, offset))
          << "site " << site << " offset " << offset[0] << ' ' << offset[1] << ' ' << offset[2];
    }
    EXPECT_THROW(static_cast<void>(frame.SiteAt(0, {1, 0, 0})), std::invalid_argument);
  }
}

TEST(LatticeFrame, FirstNeighboursOfTheConfigurationAreAtTheTwelveOffsets) {
  const auto config = cfg::GenerateFCC({4, 4, 4}, Element("Al"));
  const LatticeFrame frame(config, 1);
  for (size_t site = 0; site < config.GetNumAtoms(); ++site) {
    std::set<size_t> expected(config.GetFirstNeighborsAdjacencyList()[site].begin(),
                              config.GetFirstNeighborsAdjacencyList()[site].end());
    std::set<size_t> actual;
    for (const auto &offset : FirstNeighborOffsets()) {
      actual.insert(frame.SiteAt(site, offset));
    }
    ASSERT_EQ(actual, expected) << "site " << site;
  }
}

TEST(LatticeFrame, OffsetBetweenIsTheNearestImage) {
  const size_t cells = 5;
  const auto config = cfg::GenerateFCC({cells, cells, cells}, Element("Al"));
  const LatticeFrame frame(config, 1);
  for (size_t site = 0; site < config.GetNumAtoms(); site += 7) {
    for (size_t other = 0; other < config.GetNumAtoms(); ++other) {
      const auto offset = frame.OffsetBetween(site, other);
      for (const int x : offset) {
        ASSERT_GE(x, -static_cast<int>(cells));
        ASSERT_LT(x, static_cast<int>(cells));
      }
      ASSERT_EQ(frame.SiteAt(site, offset), other);
    }
  }
  for (const auto &offset : OffsetsUpTo(4)) {
    ASSERT_EQ(frame.OffsetBetween(11, frame.SiteAt(11, offset)), offset);
  }
}

TEST(LatticeFrame, SitesAroundListsSiteAtForEverySite) {
  const auto config = cfg::GenerateFCC({3, 3, 3}, Element("Al"));
  const LatticeFrame frame(config, 1);
  const auto offsets = OffsetsUpTo(2);
  const auto sites = frame.SitesAround(offsets);
  ASSERT_EQ(sites.size(), config.GetNumAtoms() * offsets.size());
  for (size_t site = 0; site < config.GetNumAtoms(); ++site) {
    for (size_t n = 0; n < offsets.size(); ++n) {
      ASSERT_EQ(sites[site * offsets.size() + n], frame.SiteAt(site, offsets[n]));
    }
  }
}

TEST(LatticeFrame, RejectsBoxesThatAreNotLargeCubes) {
  EXPECT_THROW(LatticeFrame(cfg::GenerateFCC({4, 4, 5}, Element("Al")), 1), std::runtime_error);
  EXPECT_THROW(LatticeFrame(cfg::GenerateFCC({4, 4, 4}, Element("Al")), 5), std::runtime_error);
  EXPECT_NO_THROW(LatticeFrame(cfg::GenerateFCC({4, 4, 4}, Element("Al")), 4));
}

TEST(LatticeFrame, TheFortyEightOperationsAreDistinctAndFormAGroup) {
  std::set<Offset> images;
  for (size_t operation = 0; operation < LatticeFrame::kNumOperations; ++operation) {
    images.insert(LatticeFrame::Apply(operation, kGeneric));
  }
  ASSERT_EQ(images.size(), LatticeFrame::kNumOperations);
  EXPECT_EQ(LatticeFrame::Apply(0, kGeneric), kGeneric);
  for (size_t first = 0; first < LatticeFrame::kNumOperations; ++first) {
    for (size_t second = 0; second < LatticeFrame::kNumOperations; ++second) {
      const auto product = LatticeFrame::Apply(first, LatticeFrame::Apply(second, kGeneric));
      ASSERT_EQ(images.count(product), 1u);
    }
  }
  // Every operation keeps the lengths of the offsets.
  for (size_t operation = 0; operation < LatticeFrame::kNumOperations; ++operation) {
    const auto image = LatticeFrame::Apply(operation, {2, -1, 1});
    EXPECT_EQ(image[0] * image[0] + image[1] * image[1] + image[2] * image[2], 6);
  }
}

TEST(LatticeFrame, OperationOfJumpTurnsTheJumpAlongOneOneZeroIntoEachDirection) {
  std::set<size_t> operations;
  for (const auto &direction : FirstNeighborOffsets()) {
    const size_t operation = LatticeFrame::OperationOfJump(direction);
    EXPECT_EQ(LatticeFrame::Apply(operation, {1, 1, 0}), direction);
    operations.insert(operation);
  }
  EXPECT_EQ(operations.size(), constants::kNumFirstNearestNeighbors);
  EXPECT_EQ(LatticeFrame::OperationOfJump({1, 1, 0}), 0u);
  EXPECT_THROW(static_cast<void>(LatticeFrame::OperationOfJump({2, 0, 0})), std::invalid_argument);
}

TEST(LatticeFrame, TheEightJumpOperationsMapThePairOntoItself) {
  const Offset origin{0, 0, 0};
  const Offset neighbor{1, 1, 0};
  std::set<Offset> images;
  for (size_t j = 0; j < LatticeFrame::kNumJumpOperations; ++j) {
    const auto image_of_origin = LatticeFrame::ApplyOfJump(j, origin);
    const auto image_of_neighbor = LatticeFrame::ApplyOfJump(j, neighbor);
    if (j < 4) {
      EXPECT_EQ(image_of_origin, origin) << j;
      EXPECT_EQ(image_of_neighbor, neighbor) << j;
    } else {
      EXPECT_EQ(image_of_origin, neighbor) << j;
      EXPECT_EQ(image_of_neighbor, origin) << j;
    }
    images.insert(LatticeFrame::ApplyOfJump(j, kGeneric));
  }
  EXPECT_EQ(images.size(), LatticeFrame::kNumJumpOperations);
  EXPECT_EQ(LatticeFrame::ApplyOfJump(0, kGeneric), kGeneric);
  // The eight maps are a group: the product of two of them is one of them.
  for (size_t first = 0; first < LatticeFrame::kNumJumpOperations; ++first) {
    for (size_t second = 0; second < LatticeFrame::kNumJumpOperations; ++second) {
      const auto product = LatticeFrame::ApplyOfJump(first, LatticeFrame::ApplyOfJump(second, kGeneric));
      ASSERT_EQ(images.count(product), 1u);
    }
  }
}

TEST(JumpSiteTable, GetSitesOfAllPairsAreTheSitesAtTheTurnedOffsets) {
  const auto config = cfg::GenerateFCC({5, 5, 5}, Element("Al"));
  const LatticeFrame frame(config, 1);
  auto offsets = OffsetsUpTo(3);
  offsets.push_back({5, 1, 0});
  offsets.push_back({-4, 0, 0});
  const JumpSiteTable table(frame, offsets);
  ASSERT_EQ(table.Size(), offsets.size());
  for (size_t first = 0; first < config.GetNumAtoms(); ++first) {
    for (const size_t second : config.GetFirstNeighborsAdjacencyList()[first]) {
      const size_t operation = LatticeFrame::OperationOfJump(frame.OffsetBetween(first, second));
      const auto sites = table.GetSites({first, second});
      ASSERT_EQ(sites.size(), offsets.size());
      ASSERT_EQ(sites[0], first);
      ASSERT_EQ(sites[1], second);
      for (size_t n = 0; n < offsets.size(); ++n) {
        ASSERT_EQ(sites[n], frame.SiteAt(first, LatticeFrame::Apply(operation, offsets[n])))
            << "jump " << first << " -> " << second << ", offset " << n;
      }
    }
  }
  EXPECT_THROW(static_cast<void>(table.GetSites({0, frame.SiteAt(0, {2, 0, 0})})), std::out_of_range);
}

TEST(JumpSiteTable, RejectsABoxInWhichTwoOffsetsAreOneSite) {
  const auto config = cfg::GenerateFCC({3, 3, 3}, Element("Al"));
  const LatticeFrame frame(config, 1);
  EXPECT_THROW(JumpSiteTable(frame, {{0, 0, 0}, {1, 1, 0}, {-2, 0, 0}, {4, 0, 0}}), std::runtime_error);
  EXPECT_NO_THROW(JumpSiteTable(frame, {{0, 0, 0}, {1, 1, 0}, {-2, 0, 0}, {3, 1, 0}}));
}

// Two jumps whose surroundings agree after the rotation of the frames, anywhere in the box and in any direction, give
// the same codes; the codes are those of the elements on GetSites().
TEST(JumpSiteTable, JumpsWithRotatedEqualSurroundingsGiveTheSameCodes) {
  const auto pure = cfg::GenerateFCC({6, 6, 6}, Element("Al"));
  const LatticeFrame frame(pure, 1);
  const auto offsets = OffsetsUpTo(3);
  const JumpSiteTable table(frame, offsets);
  const std::vector<Element> elements{Element("Al"), Element("Mg"), Element("Zn"), Element("X")};
  std::array<uint8_t, 256> code_of{};
  code_of.fill(0xFF);
  for (size_t code = 0; code < elements.size(); ++code) {
    code_of[hash_value(elements[code]) & 0xFF] = static_cast<uint8_t>(code);
  }
  std::mt19937_64 generator(11);
  std::vector<uint8_t> surroundings(offsets.size());
  for (auto &code : surroundings) {
    code = static_cast<uint8_t>(generator() % 3);
  }
  surroundings[0] = 3;
  std::vector<uint8_t> codes(offsets.size());
  for (const size_t first : {size_t{0}, size_t{77}, size_t{500}}) {
    for (const size_t second : pure.GetFirstNeighborsAdjacencyList()[first]) {
      auto config = pure;
      const size_t operation = LatticeFrame::OperationOfJump(frame.OffsetBetween(first, second));
      for (size_t n = 0; n < offsets.size(); ++n) {
        config.SetAtomElementTypeAtLattice(frame.SiteAt(first, LatticeFrame::Apply(operation, offsets[n])),
                                           elements[surroundings[n]]);
      }
      table.FillCodes(config, code_of, {first, second}, codes.data());
      ASSERT_EQ(codes, surroundings) << "jump " << first << " -> " << second;
      const auto sites = table.GetSites({first, second});
      for (size_t n = 0; n < offsets.size(); ++n) {
        ASSERT_EQ(codes[n], code_of[hash_value(config.GetElementAtLatticeId(sites[n])) & 0xFF]);
      }
    }
  }
}
}    // namespace pred

#include "LatticeFrame.h"

#include "Constants.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>

namespace pred {
namespace {
constexpr Offset kFirstNeighbor{1, 1, 0};
constexpr size_t kNumDirections = constants::kNumFirstNearestNeighbors;

// An operation of the cube as a permutation of the axes and a sign per axis: image[row] = sign[row] * o[axis[row]].
struct CubeOperation {
  std::array<int, 3> axis{};
  std::array<int, 3> sign{};
};

std::array<CubeOperation, LatticeFrame::kNumOperations> MakeCubeOperations() {
  std::array<CubeOperation, LatticeFrame::kNumOperations> operations{};
  std::array<int, 3> axes{0, 1, 2};
  size_t number = 0;
  // The identity comes first: the permutations in lexicographic order, then the signs.
  do {
    for (int signs = 0; signs < 8; ++signs) {
      auto &operation = operations[number++];
      operation.axis = axes;
      for (size_t row = 0; row < 3; ++row) {
        operation.sign[row] = (signs >> row) & 1 ? -1 : 1;
      }
    }
  } while (std::next_permutation(axes.begin(), axes.end()));
  return operations;
}

const std::array<CubeOperation, LatticeFrame::kNumOperations> &CubeOperations() {
  static const auto operations = MakeCubeOperations();
  return operations;
}

int MaxNorm(const Offset &offset) {
  return std::max({std::abs(offset[0]), std::abs(offset[1]), std::abs(offset[2])});
}

Offset Minus(const Offset &a, const Offset &b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
Offset Plus(const Offset &a, const Offset &b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }

// The twelve directions in the order in which the operations first produce them from (1, 1, 0), with the first
// operation that does so.
struct Directions {
  std::array<Offset, kNumDirections> direction{};
  std::array<size_t, kNumDirections> operation{};
};

Directions MakeDirections() {
  Directions directions{};
  size_t count = 0;
  for (size_t operation = 0; operation < LatticeFrame::kNumOperations; ++operation) {
    const auto image = LatticeFrame::Apply(operation, kFirstNeighbor);
    if (std::find(directions.direction.begin(), directions.direction.begin() + static_cast<long>(count), image) ==
        directions.direction.begin() + static_cast<long>(count)) {
      directions.direction[count] = image;
      directions.operation[count] = operation;
      ++count;
    }
  }
  return directions;
}

const Directions &FirstNeighborDirections() {
  static const auto directions = MakeDirections();
  return directions;
}

// The four operations that keep (1, 1, 0), then the four that turn it into (-1, -1, 0).
std::array<size_t, LatticeFrame::kNumJumpOperations> MakeJumpOperations() {
  std::array<size_t, LatticeFrame::kNumJumpOperations> jump_operations{};
  size_t num_keeping = 0;
  size_t num_exchanging = 0;
  for (size_t operation = 0; operation < LatticeFrame::kNumOperations; ++operation) {
    const auto image = LatticeFrame::Apply(operation, kFirstNeighbor);
    if (image == kFirstNeighbor) {
      jump_operations[num_keeping++] = operation;
    } else if (image == Offset{-1, -1, 0}) {
      jump_operations[4 + num_exchanging++] = operation;
    }
  }
  return jump_operations;
}

const std::array<size_t, LatticeFrame::kNumJumpOperations> &JumpOperations() {
  static const auto jump_operations = MakeJumpOperations();
  return jump_operations;
}

// Throws unless the box is a cube with its edges along x, y and z.
void RequireCube(const cfg::Config &config, const size_t num_cells) {
  const auto &basis = config.GetBasis();
  const double edge = basis[0][0];
  const double tolerance = 1e-6 * std::abs(edge);
  bool is_cube = edge > 0.0;
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      is_cube = is_cube && std::abs(basis[i][j] - (i == j ? edge : 0.0)) <= tolerance;
    }
  }
  if (!is_cube) {
    std::ostringstream message;
    message << "LatticeFrame needs a cubic box with its edges along x, y and z; this one has the edges";
    for (const auto &row : basis) {
      message << " (" << row[0] << ' ' << row[1] << ' ' << row[2] << ')';
    }
    message << " (" << num_cells << " cells per edge if it were a cube)";
    throw std::runtime_error(message.str());
  }
}
}    // namespace

LatticeFrame::LatticeFrame(const cfg::Config &reference_config, const size_t min_cells) {
  const auto &lattice_vector = reference_config.GetLatticeVector();
  const size_t num_sites = lattice_vector.size();
  cells_ = static_cast<size_t>(std::lround(std::cbrt(static_cast<double>(num_sites) / 4.0)));
  if (num_sites == 0 || 4 * cells_ * cells_ * cells_ != num_sites) {
    throw std::runtime_error("LatticeFrame needs a complete FCC lattice of n x n x n cells; the configuration has " +
                             std::to_string(num_sites) + " sites");
  }
  RequireCube(reference_config, cells_);
  if (cells_ < min_cells) {
    throw std::runtime_error("The box has " + std::to_string(cells_) + " cells along an edge, but the clusters of the "
                             "model need at least " + std::to_string(min_cells) +
                             ", so that no cluster meets its own periodic image");
  }
  if (2 * cells_ > static_cast<size_t>(std::numeric_limits<int16_t>::max()) ||
      num_sites > static_cast<size_t>(std::numeric_limits<int32_t>::max())) {
    throw std::runtime_error("LatticeFrame: the box is too large");
  }
  const int period = static_cast<int>(2 * cells_);
  const auto wrap = [period](const long x) { return static_cast<int>(((x % period) + period) % period); };
  coordinates_.resize(num_sites);
  grid_.assign(static_cast<size_t>(period) * static_cast<size_t>(period) * static_cast<size_t>(period), -1);
  const auto &origin = lattice_vector[0].GetRelativePosition();
  for (const auto &lattice : lattice_vector) {
    const auto &relative = lattice.GetRelativePosition();
    const size_t id = lattice.GetId();
    if (id >= num_sites) {
      throw std::runtime_error("LatticeFrame: the lattice ids are not 0 to n - 1");
    }
    std::array<int, 3> coordinate{};
    for (size_t k = 0; k < 3; ++k) {
      const double x = (relative[k] - origin[k]) * static_cast<double>(period);
      if (std::abs(x - std::round(x)) > 1e-3) {
        throw std::runtime_error("LatticeFrame: site " + std::to_string(id) + " is not on the FCC lattice of the box");
      }
      coordinate[k] = wrap(std::lround(x));
      coordinates_[id][k] = static_cast<int16_t>(coordinate[k]);
    }
    auto &entry = grid_[static_cast<size_t>((coordinate[0] * period + coordinate[1]) * period + coordinate[2])];
    if ((coordinate[0] + coordinate[1] + coordinate[2]) % 2 != 0 || entry != -1) {
      throw std::runtime_error("LatticeFrame: site " + std::to_string(id) + " is not on a free site of the FCC "
                               "lattice of the box");
    }
    entry = static_cast<int32_t>(id);
  }
}

size_t LatticeFrame::GetNumSites() const { return coordinates_.size(); }

size_t LatticeFrame::GetNumCells() const { return cells_; }

size_t LatticeFrame::SiteAt(const size_t lattice_id, const Offset &offset) const {
  const long period = static_cast<long>(2 * cells_);
  std::array<long, 3> x{};
  for (size_t k = 0; k < 3; ++k) {
    x[k] = ((coordinates_[lattice_id][k] + static_cast<long>(offset[k])) % period + period) % period;
  }
  const auto id = grid_[static_cast<size_t>((x[0] * period + x[1]) * period + x[2])];
  if (id < 0) {
    throw std::invalid_argument("LatticeFrame::SiteAt: the offset (" + std::to_string(offset[0]) + ", " +
                                std::to_string(offset[1]) + ", " + std::to_string(offset[2]) +
                                ") does not lead to a site of the FCC lattice");
  }
  return static_cast<size_t>(id);
}

Offset LatticeFrame::OffsetBetween(const size_t site, const size_t other) const {
  const int period = static_cast<int>(2 * cells_);
  const int half = static_cast<int>(cells_);
  Offset offset{};
  for (size_t k = 0; k < 3; ++k) {
    const int d = coordinates_[other][k] - coordinates_[site][k] + half;
    offset[k] = ((d % period) + period) % period - half;
  }
  return offset;
}

std::vector<uint32_t> LatticeFrame::SitesAround(const std::vector<Offset> &offsets) const {
  const size_t num_sites = GetNumSites();
  std::vector<uint32_t> sites(num_sites * offsets.size());
  for (size_t lattice_id = 0; lattice_id < num_sites; ++lattice_id) {
    for (size_t n = 0; n < offsets.size(); ++n) {
      sites[lattice_id * offsets.size() + n] = static_cast<uint32_t>(SiteAt(lattice_id, offsets[n]));
    }
  }
  return sites;
}

Offset LatticeFrame::Apply(const size_t operation, const Offset &offset) {
  const auto &op = CubeOperations()[operation];
  return {op.sign[0] * offset[static_cast<size_t>(op.axis[0])], op.sign[1] * offset[static_cast<size_t>(op.axis[1])],
          op.sign[2] * offset[static_cast<size_t>(op.axis[2])]};
}

size_t LatticeFrame::OperationOfJump(const Offset &direction) {
  const auto &directions = FirstNeighborDirections();
  for (size_t k = 0; k < kNumDirections; ++k) {
    if (directions.direction[k] == direction) {
      return directions.operation[k];
    }
  }
  throw std::invalid_argument("LatticeFrame::OperationOfJump: (" + std::to_string(direction[0]) + ", " +
                              std::to_string(direction[1]) + ", " + std::to_string(direction[2]) +
                              ") is not the offset of a first neighbour");
}

Offset LatticeFrame::ApplyOfJump(const size_t jump_operation, const Offset &offset) {
  const auto image = Apply(JumpOperations()[jump_operation], offset);
  return jump_operation < 4 ? image : Plus(image, kFirstNeighbor);
}

JumpSiteTable::JumpSiteTable(const LatticeFrame &frame, const std::vector<Offset> &offsets_in_frame_of_jump)
    : size_(offsets_in_frame_of_jump.size()) {
  // Every offset is taken from the nearer of the two sites, so the list around a site reaches no further than the
  // offsets reach from the jump.
  std::vector<Offset> relative(size_);
  std::vector<uint8_t> from_second(size_);
  for (size_t n = 0; n < size_; ++n) {
    const auto &offset = offsets_in_frame_of_jump[n];
    const auto shifted = Minus(offset, kFirstNeighbor);
    from_second[n] = MaxNorm(shifted) < MaxNorm(offset) ? 1 : 0;
    relative[n] = from_second[n] ? shifted : offset;
  }
  // The list around a site holds all images of these, so that it serves the jumps in all twelve directions.
  std::map<Offset, size_t> position_of;
  for (const auto &offset : relative) {
    for (size_t operation = 0; operation < LatticeFrame::kNumOperations; ++operation) {
      position_of.emplace(LatticeFrame::Apply(operation, offset), 0);
    }
  }
  if (position_of.size() > std::numeric_limits<uint16_t>::max()) {
    throw std::runtime_error("JumpSiteTable: too many sites around a jump");
  }
  std::vector<Offset> around_offsets;
  around_offsets.reserve(position_of.size());
  for (auto &[offset, position] : position_of) {
    position = around_offsets.size();
    around_offsets.push_back(offset);
  }
  num_around_ = around_offsets.size();
  around_ = frame.SitesAround(around_offsets);

  const auto &directions = FirstNeighborDirections();
  position_.resize(kNumDirections * size_);
  of_second_.resize(kNumDirections * size_);
  for (size_t k = 0; k < kNumDirections; ++k) {
    for (size_t n = 0; n < size_; ++n) {
      position_[k * size_ + n] =
          static_cast<uint16_t>(position_of.at(LatticeFrame::Apply(directions.operation[k], relative[n])));
      of_second_[k * size_ + n] = from_second[n];
    }
  }
  const size_t num_sites = frame.GetNumSites();
  neighbors_.resize(num_sites * kNumDirections);
  for (size_t lattice_id = 0; lattice_id < num_sites; ++lattice_id) {
    for (size_t k = 0; k < kNumDirections; ++k) {
      neighbors_[lattice_id * kNumDirections + k] =
          static_cast<uint32_t>(frame.SiteAt(lattice_id, directions.direction[k]));
    }
  }
  // In a box that is too small two offsets would land on one site. The box is a cube, so if the sites of one jump are
  // distinct, those of every jump are.
  if (num_sites > 0 && size_ > 0) {
    auto sites = GetSites({0, neighbors_[0]});
    std::sort(sites.begin(), sites.end());
    if (std::adjacent_find(sites.begin(), sites.end()) != sites.end()) {
      throw std::runtime_error("JumpSiteTable: the box of " + std::to_string(frame.GetNumCells()) +
                               " cells is too small for the sites around a jump; two of them are one site");
    }
  }
}

size_t JumpSiteTable::DirectionOf(const std::pair<size_t, size_t> &lattice_id_jump_pair) const {
  const uint32_t *neighbors = neighbors_.data() + lattice_id_jump_pair.first * kNumDirections;
  for (size_t k = 0; k < kNumDirections; ++k) {
    if (neighbors[k] == lattice_id_jump_pair.second) {
      return k;
    }
  }
  throw std::out_of_range("JumpSiteTable: sites " + std::to_string(lattice_id_jump_pair.first) + " and " +
                          std::to_string(lattice_id_jump_pair.second) + " are not first neighbours");
}

void JumpSiteTable::FillCodes(const cfg::Config &config, const std::array<uint8_t, 256> &code_of,
                              const std::pair<size_t, size_t> &lattice_id_jump_pair, uint8_t *codes) const {
  const size_t k = DirectionOf(lattice_id_jump_pair);
  const uint32_t *lists[2] = {around_.data() + lattice_id_jump_pair.first * num_around_,
                              around_.data() + lattice_id_jump_pair.second * num_around_};
  const uint16_t *position = position_.data() + k * size_;
  const uint8_t *of_second = of_second_.data() + k * size_;
  for (size_t n = 0; n < size_; ++n) {
    const uint32_t site = lists[of_second[n]][position[n]];
    codes[n] = code_of[hash_value(config.GetElementAtLatticeId(site)) & 0xFF];
  }
}

std::vector<size_t> JumpSiteTable::GetSites(const std::pair<size_t, size_t> &lattice_id_jump_pair) const {
  const size_t k = DirectionOf(lattice_id_jump_pair);
  std::vector<size_t> sites(size_);
  for (size_t n = 0; n < size_; ++n) {
    const size_t base = of_second_[k * size_ + n] ? lattice_id_jump_pair.second : lattice_id_jump_pair.first;
    sites[n] = around_[base * num_around_ + position_[k * size_ + n]];
  }
  return sites;
}
}    // namespace pred

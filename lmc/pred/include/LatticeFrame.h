#ifndef LMC_LMC_PRED_INCLUDE_LATTICEFRAME_H_
#define LMC_LMC_PRED_INCLUDE_LATTICEFRAME_H_
#include "Config.h"

#include <array>
#include <cstdint>
#include <utility>
#include <vector>

namespace pred {
// Position of a site against another one in units of half the lattice constant: (1, 1, 0) is a first neighbour.
using Offset = std::array<int, 3>;

// The FCC lattice of a cubic box as whole coordinates. The predictors that read their clusters from the coefficient
// file ask it which site lies at an offset from a site, so that none of them has to know how the sites of a
// configuration are numbered.
class LatticeFrame {
 public:
  // Throws if the box is not a cube of FCC cells along x, y and z with at least `min_cells` cells along an axis.
  LatticeFrame(const cfg::Config &reference_config, size_t min_cells);
  [[nodiscard]] size_t GetNumSites() const;
  [[nodiscard]] size_t GetNumCells() const;
  [[nodiscard]] size_t SiteAt(size_t lattice_id, const Offset &offset) const;
  // Offset of the nearest image of `other` from `site`.
  [[nodiscard]] Offset OffsetBetween(size_t site, size_t other) const;
  // The sites at the offsets from every site: entry lattice_id * offsets.size() + n.
  [[nodiscard]] std::vector<uint32_t> SitesAround(const std::vector<Offset> &offsets) const;

  // The 48 operations of the cube, always in the same order.
  static constexpr size_t kNumOperations = 48;
  [[nodiscard]] static Offset Apply(size_t operation, const Offset &offset);
  // The frame of a jump: the jump from a site to a first neighbour is the jump along (1, 1, 0) turned by one
  // operation. Which operation, of the four that fit, is fixed here once for every direction, so that all classes
  // see the surroundings of a jump in the same orientation. Throws if the offset is not one of the twelve.
  [[nodiscard]] static size_t OperationOfJump(const Offset &direction);
  // The eight operations that map the pair (0, 0, 0), (1, 1, 0) onto itself, as maps of offsets: four keep both
  // sites, four exchange them (an operation of the cube followed by a shift by (1, 1, 0)).
  static constexpr size_t kNumJumpOperations = 8;
  [[nodiscard]] static Offset ApplyOfJump(size_t jump_operation, const Offset &offset);

 private:
  size_t cells_{};
  std::vector<std::array<int16_t, 3>> coordinates_{};    // by lattice id, 0 <= x < 2 * cells_
  std::vector<int32_t> grid_{};                           // lattice id at (x, y, z), -1 where the FCC lattice has no site
};

// The sites at given offsets around a jump, for every jump of the lattice, without a list for every jump: memory is
// one list per site, not one per pair of neighbours.
//
// The offsets are given in the frame of the jump along (1, 1, 0) from the origin. For the jump first -> second the
// elements come back in the order of the offsets, whatever the direction of the jump: two jumps whose surroundings
// agree after a rotation give the same codes.
class JumpSiteTable {
 public:
  JumpSiteTable(const LatticeFrame &frame, const std::vector<Offset> &offsets_in_frame_of_jump);
  [[nodiscard]] size_t Size() const { return size_; }
  // codes[n] = code_of[element at offset n]; `code_of` is indexed by the hash value of an element & 0xFF.
  void FillCodes(const cfg::Config &config, const std::array<uint8_t, 256> &code_of,
                 const std::pair<size_t, size_t> &lattice_id_jump_pair, uint8_t *codes) const;
  // The same sites as lattice ids, for tests.
  [[nodiscard]] std::vector<size_t> GetSites(const std::pair<size_t, size_t> &lattice_id_jump_pair) const;

 private:
  // Which of the twelve directions the second site lies in from the first; throws if they are not first neighbours.
  [[nodiscard]] size_t DirectionOf(const std::pair<size_t, size_t> &lattice_id_jump_pair) const;

  size_t size_{};
  size_t num_around_{};
  std::vector<uint32_t> around_{};       // lattice id * num_around_ + position: sites around every site
  std::vector<uint16_t> position_{};     // direction * size_ + n: position in the list of the first or second site
  std::vector<uint8_t> of_second_{};     // direction * size_ + n: 1 if that list is the one of the second site
  std::vector<uint32_t> neighbors_{};    // lattice id * 12 + direction: the first neighbour in that direction
};
}    // namespace pred
#endif    //LMC_LMC_PRED_INCLUDE_LATTICEFRAME_H_

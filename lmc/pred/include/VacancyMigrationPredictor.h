#ifndef LMC_LMC_PRED_INCLUDE_VACANCYMIGRATIONPREDICTOR_H_
#define LMC_LMC_PRED_INCLUDE_VACANCYMIGRATIONPREDICTOR_H_
#include "Config.h"
#include "FixedKeyCache.hpp"
#include "LatticeEnergyPredictor.h"
#include "LatticeFrame.h"

#include <atomic>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace pred {
// The barrier of a jump from its intrinsic barrier e0, the barrier it would have if it did not change the energy,
// and its energy change de. With t = de / e0 the quartic double well gives
//
//   e0 (1 + 3 t / 16)^3 (1 - t / 16)        for e0 > 0 and |t| < 16 / 3,
//
// where the path has two minima. Beyond that, and for e0 <= 0, the jump has no barrier of its own: the result is
// max(de, 0). The function and its first two derivatives are continuous in de, it is never below max(de, 0), and
// the barriers of a jump and of the jump back differ by de.
[[nodiscard]] double GetBarrierFromIntrinsic(double e0, double de);

// The barrier and the energy change of the jump of an atom into a neighbouring vacancy, from a coefficient file with
// the blocks "energy" and "barrier". The energy change is that of the LatticeEnergyPredictor of the block "energy". The intrinsic barrier
// comes from the block "barrier":
//
//   "link":     "square"                          e0 = eta^2; "identity": e0 = eta;
//                                                 "softplus": e0 = scale * ln(1 + exp(eta / scale))
//   "scale":    0.1                               only with the link "softplus", in eV, above zero
//   "species":  [...]                             optional, the elements of the surroundings; default: those of "energy"
//   "constant": {"Al": c_Al, "Mg": c_Mg, ...}     for every element that can jump
//   "orbits":   [{"sites": [[2,0,0], [1,0,1]],    one cluster of every kind in the frame of the jump: the vacancy at
//                 "weights": {"Al": [...], ...}}] (0,0,0), the jumping atom at (1,1,0); neither is a site of a cluster.
//                                                 A table for every element that can jump, indexed as in "energy".
//
//   eta = constant[jumping element] + sum of weights[jumping element][elements on the cluster]
//
// over all clusters that the eight operations of the jump (LatticeFrame::ApplyOfJump) make of the listed ones, each
// cluster once. Four of the operations exchange the two sites of the jump, so e0 is the same for a jump and for the
// jump back: the two barriers differ by exactly the energy change (detailed balance). A table has to give the same
// value to decorations that an operation of the jump which maps the cluster onto itself maps onto each other; the
// constructor checks it.
//
// The pair of a jump may be given in either order; one of its two sites has to hold the vacancy.
// All functions are const and may be called from several threads.
class VacancyMigrationPredictor {
 public:
  // cache_size: number of jumps whose barrier and energy change are kept; 0 for none. The key of a jump is the
  // jumping element and the elements on all sites that the two numbers depend on, so a cached value is exact.
  VacancyMigrationPredictor(const std::string &predictor_filename, const cfg::Config &reference_config,
                            size_t cache_size = 0);
  // The barrier and the energy change of a jump, with the pair given by lattice ids or by atom ids.
  [[nodiscard]] std::pair<double, double> GetBarrierAndDiffFromAtomIdPair(
      const cfg::Config &config, const std::pair<size_t, size_t> &atom_id_jump_pair) const;
  [[nodiscard]] std::pair<double, double> GetBarrierAndDiffFromLatticeIdPair(
      const cfg::Config &config, const std::pair<size_t, size_t> &lattice_id_jump_pair) const;

  // The parts, without the cache.
  [[nodiscard]] double GetDe(const cfg::Config &config, const std::pair<size_t, size_t> &lattice_id_jump_pair) const;
  [[nodiscard]] double GetE0(const cfg::Config &config, const std::pair<size_t, size_t> &lattice_id_jump_pair) const;
  [[nodiscard]] const LatticeEnergyPredictor &GetEnergyPredictor() const { return energy_predictor_; }
  // Number of sites that the barrier of a jump depends on, the two sites of the jump included.
  [[nodiscard]] size_t GetNumSitesOfJump() const;
  // How many of the barriers computed so far (not taken from the cache) were max(de, 0).
  [[nodiscard]] size_t GetNumWithoutOwnBarrier() const { return num_without_own_barrier_.load(); }

 private:
  enum class Link { kSquare, kIdentity, kSoftplus };
  struct Orbit {
    size_t size{};
    std::vector<std::vector<double>> weights{};    // by code of the jumping element; empty for one that cannot jump
    std::vector<uint16_t> positions{};             // clusters around a jump: positions in the codes of the jump
  };
  // Everything the constructor reads from the file, so that the members can be const and the cache can be made with
  // the length of its keys.
  struct Model;
  [[nodiscard]] static Model ReadModel(const std::string &predictor_filename, const cfg::Config &reference_config);
  VacancyMigrationPredictor(Model &&model, size_t cache_size);

  // The pair with the vacancy first; throws unless exactly one of the two sites holds the vacancy.
  [[nodiscard]] std::pair<size_t, size_t> VacancyFirst(const cfg::Config &config,
                                                       const std::pair<size_t, size_t> &lattice_id_jump_pair) const;
  // codes: elements at the offsets of the jump, vacancy first.
  [[nodiscard]] double E0FromCodes(const uint8_t *codes) const;
  [[nodiscard]] std::pair<double, double> BarrierAndDiffFromCodes(const uint8_t *codes) const;

  const LatticeEnergyPredictor energy_predictor_;
  const Link link_{Link::kSquare};
  const double softplus_scale_{};                    // of the link "softplus", in eV
  const std::vector<double> constant_{};             // by code of the jumping element
  const std::vector<uint8_t> can_jump_{};
  const std::vector<Orbit> orbits_{};
  // The offsets of the energy predictor first, then the sites that only the barrier depends on.
  const std::vector<Offset> jump_offsets_{};
  const JumpSiteTable jump_sites_;
  mutable FixedKeyCache<std::pair<double, double>> cache_;
  mutable std::atomic<size_t> num_without_own_barrier_{0};
};
}    // namespace pred
#endif    //LMC_LMC_PRED_INCLUDE_VACANCYMIGRATIONPREDICTOR_H_

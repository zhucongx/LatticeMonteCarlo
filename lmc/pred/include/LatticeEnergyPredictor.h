#ifndef LMC_LMC_PRED_INCLUDE_LATTICEENERGYPREDICTOR_H_
#define LMC_LMC_PRED_INCLUDE_LATTICEENERGYPREDICTOR_H_
#include "Config.h"
#include "LatticeFrame.h"

#include <array>
#include <cstdint>
#include <map>
#include <nlohmann/json_fwd.hpp>
#include <string>
#include <utility>
#include <vector>

namespace pred {
// The energy of a configuration and of its changes. The clusters are listed in the coefficient file (block
// "energy") instead of being fixed in the code:
//
//   "species": ["Al", "Mg", "X", "Zn"]            the elements; the position in the list is the code of an element
//   "site":    [e_Al, e_Mg, e_X, e_Zn]            energy of a site that holds each of them
//   "orbits":  [{"sites": [[0,0,0], [1,1,0]],     one cluster of every kind: its sites in units of half the lattice
//                "weights": [...]}, ...]          constant, and its energy for every way to put the elements on them,
//                                                 weights[((c_0 * S + c_1) * S + ...) + c_last], S the number of species
//
// The energy is the sum of the site energies and of the weights of all clusters that the 48 operations of the cube
// and the translations make of the listed ones, each cluster once. A table has to give the same energy to decorations
// that an operation of its cluster maps onto each other; the constructor checks it.
//
// One object answers every question about the energy with the same tables, so the answers agree with each other by
// construction: a change of energy is the difference of the energies of the two configurations.
//
// A configuration handed to a function has to have the lattice of the reference configuration and to hold only
// elements that are among the species. The constructor checks the reference configuration and the functions that
// take a new element check that element, but the sites of a configuration are not checked on every call, as that
// would cost more than the call itself: an element that is not among the species would be read past the tables.
//
// All functions are const and may be called from several threads.
class LatticeEnergyPredictor {
 public:
  LatticeEnergyPredictor(const std::string &predictor_filename, const cfg::Config &reference_config);
  [[nodiscard]] double GetEnergy(const cfg::Config &config) const;
  // The elements of two sites, anywhere in the cell, change places.
  [[nodiscard]] double GetDeFromLatticeIdPair(const cfg::Config &config,
                                              const std::pair<size_t, size_t> &lattice_id_pair) const;
  [[nodiscard]] double GetDeFromAtomIdPair(const cfg::Config &config,
                                           const std::pair<size_t, size_t> &atom_id_pair) const;
  // One site takes another element. Throws std::invalid_argument if the element is not among the species.
  [[nodiscard]] double GetDeFromLatticeIdSite(const cfg::Config &config, size_t lattice_id, Element new_element) const;
  [[nodiscard]] double GetDeFromAtomIdSite(const cfg::Config &config, size_t atom_id, Element new_element) const;
  // The energy that a set of sites takes part in: the site energies of these sites and the weights of all clusters
  // that hold at least one of them, each cluster once. Two configurations that differ only on these sites differ in
  // total energy by exactly the difference of these numbers, because every other cluster is the same in both. A site
  // given twice counts once.
  [[nodiscard]] double GetEnergyOfLatticeIdSites(const cfg::Config &config,
                                                 const std::vector<size_t> &lattice_id_list) const;
  [[nodiscard]] double GetEnergyOfAtomIdSites(const cfg::Config &config, const std::vector<size_t> &atom_id_list) const;
  // For every species, the vacancy included, the energy change of putting it on one site of the pure solvent; 0 for
  // the solvent itself. It is computed from the tables for the infinite crystal, which every box the constructor
  // accepts gives as well, as no cluster meets its own image. Throws std::invalid_argument if the solvent is not
  // among the species.
  [[nodiscard]] std::map<Element, double> GetChemicalPotential(Element solvent_element) const;

  // For a model of the jumps and its cache. The energy change of the exchange of two first neighbours is a function
  // of the elements on the sites at GetJumpOffsets() in the frame of the jump (see LatticeFrame.h); the first two
  // offsets are (0, 0, 0) and (1, 1, 0). GetDeFromJumpCodes() takes the codes of the elements on these sites, as a
  // JumpSiteTable of these offsets, or of a longer list that starts with them, fills them with GetCodeTable().
  [[nodiscard]] const std::vector<Offset> &GetJumpOffsets() const { return jump_offsets_; }
  [[nodiscard]] double GetDeFromJumpCodes(const uint8_t *codes) const;

  [[nodiscard]] const std::vector<std::string> &GetSpecies() const { return species_; }
  // Code of an element by its hash value & 0xFF; 0xFF for an element that is not among the species.
  [[nodiscard]] const std::array<uint8_t, 256> &GetCodeTable() const { return code_of_; }
  [[nodiscard]] const LatticeFrame &GetFrame() const { return frame_; }
  // Largest |coordinate| of a site of a cluster against another one, from the file: the box needs more than twice as
  // many half lattice constants along an axis, so that a cluster cannot meet its own image.
  [[nodiscard]] int GetReach() const { return reach_; }
  // Most sites a list of codes may have; the functions keep their codes in arrays of this size on the stack.
  static constexpr size_t kMaxSites = 512;

 private:
  friend class VacancyMigrationPredictor;
  // `energy` is the block "energy" of the file, `filename` only names the file in messages.
  LatticeEnergyPredictor(const nlohmann::json &energy, const std::string &filename,
                         const cfg::Config &reference_config);
  [[nodiscard]] uint8_t CodeAt(const cfg::Config &config, size_t lattice_id) const {
    return code_of_[hash_value(config.GetElementAtLatticeId(lattice_id)) & 0xFF];
  }
  // Position of the offset in site_offsets_, or -1.
  [[nodiscard]] int PositionOfOffset(const Offset &offset) const;
  // Code of an element that has to be among the species; throws std::invalid_argument otherwise.
  [[nodiscard]] uint8_t RequireCode(Element element) const;

  struct Orbit {
    size_t size{};
    std::vector<double> weights{};
    std::vector<uint16_t> around_site{};    // clusters that contain a site: positions in the list of sites around it
    std::vector<uint16_t> at_lowest_site{}; // those of them whose lowest site (in the order of offsets) is that site
    std::vector<uint16_t> around_jump{};    // clusters that contain a site of a jump: positions in GetJumpOffsets()
  };
  LatticeFrame frame_;
  int reach_{};
  size_t num_species_{};
  std::vector<std::string> species_{};
  std::array<uint8_t, 256> code_of_{};
  std::vector<double> site_energy_{};
  std::vector<Orbit> orbits_{};
  std::vector<Offset> site_offsets_{};         // the first one is (0, 0, 0)
  std::vector<int16_t> position_of_offset_{};  // by offset in the cube of +-reach_: position in site_offsets_ or -1
  std::vector<Offset> jump_offsets_{};
  std::vector<uint32_t> sites_around_site_{};  // lattice id * site_offsets_.size() + position
};
}    // namespace pred
#endif    //LMC_LMC_PRED_INCLUDE_LATTICEENERGYPREDICTOR_H_

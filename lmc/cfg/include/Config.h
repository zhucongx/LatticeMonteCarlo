#ifndef LMC_LMC_CFG_INCLUDE_CONFIG_H_
#define LMC_LMC_CFG_INCLUDE_CONFIG_H_
#include "Atom.hpp"
#include "Lattice.hpp"

#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <variant>
#include <vector>

namespace cfg {
class Config {
 public:
  // Constructor
  Config();
  Config(const Matrix_d &basis,
         std::vector<Lattice> lattice_vector,
         std::vector<Atom> atom_vector,
         std::vector<Vector_i>  map_shift_list,
         bool update_neighbor);
  // Getter
  [[nodiscard]] size_t GetNumAtoms() const;
  [[nodiscard]] const Matrix_d &GetBasis() const;
  [[nodiscard]] const std::vector<Lattice> &GetLatticeVector() const;
  [[nodiscard]] const std::vector<Atom> &GetAtomVector() const;
  [[nodiscard]] const std::vector<Vector_i> &GetMapShiftList() const;
  [[nodiscard]] const std::vector<std::vector<size_t>> &GetFirstNeighborsAdjacencyList() const;
  [[nodiscard]] const std::vector<std::vector<size_t>> &GetSecondNeighborsAdjacencyList() const;
  [[nodiscard]] const std::vector<std::vector<size_t>> &GetThirdNeighborsAdjacencyList() const;
  [[nodiscard]] std::vector<size_t> GetFirstNeighborsAtomIdVectorOfAtom(size_t atom_id) const;
  [[nodiscard]] std::vector<size_t> GetSecondNeighborsAtomIdVectorOfAtom(size_t atom_id) const;
  [[nodiscard]] std::vector<size_t> GetThirdNeighborsAtomIdVectorOfAtom(size_t atom_id) const;
  [[nodiscard]] size_t GetAtomIdFromLatticeId(size_t lattice_id) const;
  [[nodiscard]] size_t GetLatticeIdFromAtomId(size_t atom_id) const;
  [[nodiscard]] Element GetElementAtAtomId(size_t atom_id) const;
  // Defined here so that it can be inlined: the barrier cache reads the elements of about 60 sites for every jump.
  [[nodiscard]] Element GetElementAtLatticeId(const size_t lattice_id) const {
    return atom_vector_[lattice_to_atom_vector_[lattice_id]].GetElement();
  }
  [[nodiscard]] std::set<Element> GetElementSetWithoutVacancy() const;
  [[nodiscard]] std::map<Element, std::vector<size_t>> GetElementAtomIdVectorMap() const;
  [[nodiscard]] std::map<Element, size_t> GetElementCountMap() const;
  [[nodiscard]] size_t GetStateHash() const;
  [[nodiscard]] Vector_d GetLatticePairCenter(const std::pair<size_t, size_t> &lattice_id_jump_pair) const;
  [[nodiscard]] Matrix_d GetLatticePairRotationMatrix(const std::pair<size_t, size_t> &lattice_id_jump_pair) const;
  [[nodiscard]] Vector_d GetUnwrappedCartesianPositionOfAtom(size_t atom_id) const;
  [[nodiscard]] Vector_d GetUnwrappedCartesianPositionOfLattice(size_t lattice_id) const;
  [[nodiscard]] size_t GetVacancyAtomId() const;
  [[nodiscard]] size_t GetVacancyLatticeId() const;
  [[nodiscard]] std::unordered_set<size_t>
  GetNeighborsLatticeIdSetOfPair(const std::pair<size_t, size_t> &lattice_id_pair) const;
  [[nodiscard]] std::unordered_set<size_t> GetNeighborsLatticeIdSetOfSite(size_t lattice_id) const;
  [[nodiscard]] std::unordered_set<size_t> GetNeighborsAtomIdSetOfAtom(size_t atom_id) const;
  [[nodiscard]] int FindDistanceLabelBetweenLattice(size_t lattice_id1, size_t lattice_id2) const;
  [[nodiscard]] double GetVacancyConcentration() const;
  [[nodiscard]] std::map<Element, size_t> GetLocalInfoOfLatticeId(size_t lattice_id, size_t shell_number) const;
  [[nodiscard]] Element GetSolventElement() const;
  [[nodiscard]] double GetTotalSoluteMass() const;
  [[nodiscard]] Vector_d GetSoluteCenterOfMass() const;
  // Modify config
  void AtomJump(const std::pair<size_t, size_t> &atom_id_jump_pair);
  void LatticeJump(const std::pair<size_t, size_t> &lattice_id_jump_pair);
  void SetAtomElementTypeAtAtom(size_t atom_id, Element element);
  void SetAtomElementTypeAtLattice(size_t lattice_id, Element element);
  void ReassignLatticeVector();
  // The same for a configuration read without neighbors. If it has the sites of the reference, which was reassigned
  // before, it takes the neighbor lists of the reference; otherwise it finds its own.
  void ReassignLatticeVector(const Config &reference);
  // IO
  static Config ReadConfig(const std::string &filename, bool update_neighbor = true);
  void WriteConfig(const std::string &filename) const;
  void WriteExtendedConfig(const std::string &filename,
                           const std::map<std::string, std::vector<double>> &auxiliary_lists) const;
  using VectorVariant = std::variant<std::vector<int>,
                                     std::vector<size_t>,
                                     std::vector<double>,
                                     std::vector<std::string>,
                                     std::vector<Vector_d>,
                                     std::vector<Vector_i>,
                                     std::vector<std::vector<double>>,
                                     std::vector<std::vector<size_t>>>;
  using ValueVariant = std::variant<int, double, size_t, unsigned long long, std::string, std::vector<double>>;
  void WriteExtendedXyz(const std::string &filename,
                        const std::map<std::string, VectorVariant> &auxiliary_lists,
                        const std::map<std::string, ValueVariant> &global_list) const;
  static Config
  ReadMap(const std::string &lattice_filename, const std::string &element_filename, const std::string &map_filename);
  void WriteLattice(const std::string &filename) const;
  void WriteElement(const std::string &filename) const;
  void WriteMap(const std::string &filename) const;

 private:
  void ReassignLatticeVector(const Config *reference);
  // Private Getter
  [[nodiscard]] const std::vector<size_t> &GetLatticeToAtomVector() const;
  [[nodiscard]] const std::vector<size_t> &GetAtomToLatticeVector() const;
  // Modify config
  void ConvertRelativeToCartesian();
  void ConvertCartesianToRelative();
  void InitializeNeighborsList(size_t num_atoms);
  void UpdateNeighbors();
  // Properties
  Matrix_d basis_{};
  std::vector<Lattice> lattice_vector_{};
  std::vector<Atom> atom_vector_{};
  std::vector<Vector_i> map_shift_list_{};
  std::vector<size_t> lattice_to_atom_vector_{};
  std::vector<size_t> atom_to_lattice_vector_{};
  std::vector<std::vector<size_t>> first_neighbors_adjacency_list_{};
  std::vector<std::vector<size_t>> second_neighbors_adjacency_list_{};
  std::vector<std::vector<size_t>> third_neighbors_adjacency_list_{};
  // std::vector<std::vector<size_t> > fourth_neighbors_adjacency_list_{};
  // std::vector<std::vector<size_t> > fifth_neighbors_adjacency_list_{};
  // std::vector<std::vector<size_t> > sixth_neighbors_adjacency_list_{};
  // std::vector<std::vector<size_t> > seventh_neighbors_adjacency_list_{};
};

void RotateLatticeVector(std::vector<Lattice> &lattice_list, const Matrix_d &rotation_matrix);
Config GenerateFCC(const Factor_t &factors, Element element);
Config GenerateSoluteConfigFromExcitingPure(Config config,
                                            const std::map<Element, size_t> &solute_atom_count,
                                            unsigned long long int seed);
Config GenerateSoluteConfig(const Factor_t &factors,
                            Element solvent_element,
                            const std::map<Element, size_t> &solute_atom_count,
                            unsigned long long int seed);
// Config GenerateClusteredConfigFromExcitingPure(Config config,
//                                             const std::map<Element, size_t> &solute_atom_count);
// Config GenerateClusteredConfig(const Factor_t &factors,
//                             Element solvent_element,
//                             const std::map<Element, size_t> &solute_atom_count);
}    // namespace cfg
#endif    //LMC_LMC_CFG_INCLUDE_CONFIG_H_

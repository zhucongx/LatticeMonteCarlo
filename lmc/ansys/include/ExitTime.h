#ifndef LMC_LMC_ANSYS_INCLUDE_EXITTIME_H
#define LMC_LMC_ANSYS_INCLUDE_EXITTIME_H

#include "Config.h"
#include "LatticeEnergyPredictor.h"
#include "VacancyMigrationPredictor.h"

#include <boost/functional/hash.hpp>
#include <nlohmann/json.hpp>

namespace ansys {
class ExitTime {
 public:
  ExitTime(const cfg::Config &config,
           const Element &solvent_element,
           std::set<Element> element_set,
           const double escape_temperature, // use this for Markov chain escape time
           const double current_temperature,  // use this for vacancy concentration
           const pred::LatticeEnergyPredictor &energy_predictor,
           const pred::VacancyMigrationPredictor &vacancy_migration_predictor,
           const std::map<Element, double> &chemical_potential);

  void GetExitTimeInfo(nlohmann::json &frame_info,
                       std::map<std::string, cfg::Config::VectorVariant> &auxiliary_lists,
                       std::map<std::string, cfg::Config::ValueVariant> &global_list) const;

 protected:
  [[nodiscard]] double BuildMarkovChain(const std::unordered_set<size_t> &atom_id_set,
                                        const std::vector<std::vector<size_t>> &neighbor_atom_id_lists,
                                        const std::vector<std::vector<double>> &migration_barrier_lists,
                                        const std::vector<double> &base_energy_list,
                                        double beta) const;

  [[nodiscard]] std::tuple<
      std::unordered_map<std::pair<size_t, size_t>, std::pair<double, double>, boost::hash<std::pair<size_t, size_t>>>,
      std::vector<std::vector<size_t>>,
      std::vector<std::vector<double>>,
      std::vector<std::vector<double>>>
  GetJumpEnergetics(const std::unordered_set<size_t> &atom_id_set) const;
  [[nodiscard]] std::tuple<std::vector<std::vector<double>>, std::vector<double>, std::vector<double>>
  GetBarrierListAndExitTime() const;
  [[nodiscard]] std::vector<double>
  GetAverageBarriers(const std::unordered_set<size_t> &atom_id_set,
                     const std::unordered_map<std::pair<size_t, size_t>,
                                              std::pair<double, double>,
                                              boost::hash<std::pair<size_t, size_t>>> &pair_energy_map) const;
  // [[nodiscard]] double GetLocalBindingEnergy() const;
  [[nodiscard]] std::map<Element, std::vector<double>> GetBindingEnergy() const; // based on definition in Acta Materialia 2024 Xi
  // [[nodiscard]] std::vector<double> GetSwapEnergy() const; // directly change position of vacancy (different behaviors for clusters with or without vacancy, don't use. )
  [[nodiscard]] std::vector<double> GetProfileEnergy() const; // based on the formation energy change

  [[nodiscard]] double GetMatrixVacancyConcentration() const;
  const cfg::Config &config_;
  const Element solvent_element_;
  const std::set<Element> element_set_;
  const double beta_escape_;
  const double beta_current_;
  const pred::LatticeEnergyPredictor &energy_predictor_;
  const pred::VacancyMigrationPredictor &vacancy_migration_predictor_;
  const std::map<Element, double> chemical_potential_;
};
}    // namespace ansys

#endif    //LMC_LMC_ANSYS_INCLUDE_EXITTIME_H
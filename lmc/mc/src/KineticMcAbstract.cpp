#include "KineticMcAbstract.h"

#include "EnergyPredictor.h"

#include <algorithm>
#include <sstream>

namespace mc {
namespace {
// The event list follows a single vacancy, and the barrier model has no terms for a second vacancy near a jump.
cfg::Config RequireSingleVacancy(cfg::Config config) {
  const auto element_count_map = config.GetElementCountMap();
  const auto it = element_count_map.find(Element(ElementName::X));
  const size_t num_vacancies = it == element_count_map.end() ? 0 : it->second;
  if (num_vacancies != 1) {
    throw std::runtime_error("Kinetic Monte Carlo needs exactly one vacancy (element X) in the configuration, but " +
                             std::to_string(num_vacancies) + " were found");
  }
  return config;
}
}    // namespace

KineticMcFirstAbstract::KineticMcFirstAbstract(cfg::Config config,
                                               const unsigned long long int log_dump_steps,
                                               const unsigned long long int config_dump_steps,
                                               const unsigned long long int maximum_steps,
                                               const unsigned long long int thermodynamic_averaging_steps,
                                               const unsigned long long int restart_steps,
                                               const double restart_energy,
                                               const double restart_time,
                                               const double temperature,
                                               const std::set<Element> &element_set,
                                               const std::string &json_coefficients_filename,
                                               const std::string &time_temperature_filename,
                                               bool is_early_stop,
                                               bool is_solute_disp,
                                               const unsigned long long int seed)
    : McAbstract(RequireSingleVacancy(std::move(config)),
                 log_dump_steps,
                 config_dump_steps,
                 maximum_steps,
                 thermodynamic_averaging_steps,
                 restart_steps,
                 restart_energy,
                 restart_time,
                 temperature,
                 element_set,
                 "kmc_log.txt",
                 seed),
      vacancy_migration_predictor_lru_(json_coefficients_filename, config_, element_set, 100000),
      time_temperature_interpolator_(time_temperature_filename),
      is_time_temperature_interpolator_(!time_temperature_filename.empty()),
      vacancy_lattice_id_(config_.GetVacancyLatticeId()),
      is_early_stop_(is_early_stop),
      is_solute_disp_(is_solute_disp),
      solvent_element_(config_.GetSolventElement()),
      total_solute_mass_(config_.GetTotalSoluteMass()) {
  absolute_energy_ = pred::EnergyPredictor(json_coefficients_filename, element_set).GetEnergy(config_);
}

KineticMcFirstAbstract::~KineticMcFirstAbstract() = default;

void KineticMcFirstAbstract::UpdateTemperature() {
  if (is_time_temperature_interpolator_) {
    temperature_ = time_temperature_interpolator_.GetTemperature(time_);
    beta_ = 1.0 / constants::kBoltzmann / temperature_;
  }
}

void KineticMcFirstAbstract::Dump() const {
  if (is_restarted_) {
    is_restarted_ = false;
    return;
  }
  if (world_rank_ != 0) {
    return;
  }
  if (steps_ == 0) {
    // config_.WriteLattice("lattice.txt");
    // config_.WriteElement("element.txt");
    ofs_ << "steps\ttime\ttemperature\tenergy\tEa\tdE\tselected\tvac1\tvac2\tvac3";
    if (is_solute_disp_) {
      ofs_ << "\tsolute_com1\tsolute_com2\tsolute_com3";
    }
    ofs_ << std::endl;
  }
  if (steps_ % config_dump_steps_ == 0) {
    // config_.WriteMap("map" + std::to_string(step_) + ".txt");
    config_.WriteConfig(std::to_string(steps_) + ".cfg.gz");
  }
  if (steps_ == maximum_steps_) {
    config_.WriteConfig("end.cfg.gz");
  }
  if (steps_ % GetLogDumpInterval(steps_, log_dump_steps_) == 0) {
    ofs_ << steps_ << '\t' << time_ << '\t' << temperature_ << '\t' << energy_ << '\t' << event_k_i_.GetForwardBarrier()
         << '\t' << event_k_i_.GetEnergyChange()
         << '\t' << config_.GetAtomIdFromLatticeId(event_k_i_.GetIdJumpPair().second)
         << '\t' << config_.GetUnwrappedCartesianPositionOfLattice(vacancy_lattice_id_);
    if (is_solute_disp_) {
      ofs_ << '\t' << solute_com_trajectory_;
    }
    ofs_ << std::endl;
  }
  // TODO(perf): For production runs, enlarge log/config dump intervals or disable gzip outputs
  // to avoid I/O stalls impacting step throughput.
}

size_t KineticMcFirstAbstract::SelectEvent() const {
  const double random_number = unit_distribution_(generator_);
  auto it = std::lower_bound(
      event_k_i_list_.begin(), event_k_i_list_.end(), random_number, [](const auto &lhs, double value) {
        return lhs.GetCumulativeProbability() < value;
      });
  // If not find (maybe generated 1), which rarely happens, returns the last event
  if (it == event_k_i_list_.cend()) {
    it--;
  }
  if (world_size_ > 1) {
    int event_id = static_cast<int>(it - event_k_i_list_.cbegin());
    MPI_Bcast(&event_id, 1, MPI_INT, 0, MPI_COMM_WORLD);
    return static_cast<size_t>(event_id);
  } else {
    return static_cast<size_t>(it - event_k_i_list_.cbegin());
  }
}

void KineticMcFirstAbstract::Debug(double one_step_time) const {
  if (world_rank_ == 0) {
    if (std::isnan(one_step_time) or std::isinf(one_step_time) or one_step_time < 0.0) {
      config_.WriteConfig("debug" + std::to_string(steps_) + ".cfg.gz");
      std::cerr << "Invalid time step: " << one_step_time << std::endl;
      std::cerr << "For each event: Energy Barrier, Energy Change, Probability, " << std::endl;
      for (auto &event: event_k_i_list_) {
        std::cerr << event.GetForwardBarrier() << '\t' << event.GetEnergyChange() << '\t'
                  << event.GetCumulativeProbability() << std::endl;
      }
      throw std::runtime_error("Invalid time step");
    }
  }
}

void KineticMcFirstAbstract::OneStepSimulation() {
  UpdateTemperature();
  thermodynamic_averaging_.AddEnergy(energy_);
  BuildEventList();
  // TODO(perf): We rebuild all 12 neighbor events every step. Consider reusing the
  // previous reverse jump and only refreshing events impacted by the vacancy move
  // to reduce predictor calls and cache contention.
  double one_step_time = CalculateTime();
  // Debug(one_step_time);
  event_k_i_ = event_k_i_list_[SelectEvent()];
  CountNegativeBarrier();

  IsEscaped();
  Dump();

  // modify
  time_ += one_step_time;
  energy_ += event_k_i_.GetEnergyChange();
  absolute_energy_ += event_k_i_.GetEnergyChange();

  // Calculate vacancy displacement for this step
  const auto jump_lattice_id = event_k_i_.GetIdJumpPair().second;

  // Update solute center of mass trajectory if is_solute_disp_ is true
  if (is_solute_disp_) {
    Vector_d vacancy_disp = cfg::GetRelativeDistanceVectorLattice(config_.GetLatticeVector()[vacancy_lattice_id_],
                                                                  config_.GetLatticeVector()[jump_lattice_id]) *
        config_.GetBasis();

    // Get the jumping atom's information
    const auto jumping_element = config_.GetElementAtLatticeId(jump_lattice_id);

    // Only update if the jumping atom is a solute atom
    if (jumping_element != solvent_element_) {
      const auto jumping_atom_mass = jumping_element.GetMass();
      // Atom displacement is opposite to vacancy displacement
      solute_com_trajectory_ -= vacancy_disp * (jumping_atom_mass / total_solute_mass_);
    }
  }

  config_.LatticeJump(event_k_i_.GetIdJumpPair());
  ++steps_;
  vacancy_lattice_id_ = jump_lattice_id;
}

void KineticMcFirstAbstract::Simulate() {
  while (steps_ <= maximum_steps_) {
    OneStepSimulation();
  }
  // TODO(perf): For scaling across many cores, prefer running multiple independent trajectories
  // over intra-trajectory OMP/MPI when lock contention dominates.
  if (num_negative_forward_barriers_ + num_negative_backward_barriers_ > 0) {
    std::cerr << "Warning: in this run " << DescribeNegativeBarriers() << std::endl;
  }
}

void KineticMcFirstAbstract::CountNegativeBarrier() {
  // Every rank holds the same selected event. Rank 0 keeps the count, as it writes the log.
  if (world_rank_ != 0) {
    return;
  }
  ++num_selected_jumps_;
  const double forward_barrier = event_k_i_.GetForwardBarrier();
  const double backward_barrier = event_k_i_.GetBackwardBarrier();
  if (forward_barrier < 0.0) {
    ++num_negative_forward_barriers_;
  } else if (backward_barrier < 0.0) {
    ++num_negative_backward_barriers_;
  } else {
    return;
  }
  lowest_barrier_ = std::min({lowest_barrier_, forward_barrier, backward_barrier});
  if (num_negative_forward_barriers_ + num_negative_backward_barriers_ == next_warning_of_negative_barriers_) {
    std::cerr << "Warning: step " << steps_ << ": so far " << DescribeNegativeBarriers() << std::endl;
    next_warning_of_negative_barriers_ *= 10;
  }
}

std::string KineticMcFirstAbstract::DescribeNegativeBarriers() const {
  std::ostringstream description;
  description << num_negative_forward_barriers_ + num_negative_backward_barriers_ << " of " << num_selected_jumps_
              << " jumps had a negative barrier (" << num_negative_forward_barriers_ << " forward, "
              << num_negative_backward_barriers_ << " only backward), the lowest one " << lowest_barrier_ << " eV";
  return description.str();
}

void KineticMcFirstAbstract::IsEscaped() {
  if (is_early_stop_) {
    size_t solvent_count_first = 0;
    size_t solvent_count_second = 0;
    size_t solvent_count_third = 0;
    for (auto neighbor_lattice_id: config_.GetFirstNeighborsAdjacencyList()[vacancy_lattice_id_]) {
      if (config_.GetElementAtLatticeId(neighbor_lattice_id) == solvent_element_) {
        solvent_count_first++;
      }
    }
    for (auto neighbor_lattice_id: config_.GetSecondNeighborsAdjacencyList()[vacancy_lattice_id_]) {
      if (config_.GetElementAtLatticeId(neighbor_lattice_id) == solvent_element_) {
        solvent_count_second++;
      }
    }
    for (auto neighbor_lattice_id: config_.GetThirdNeighborsAdjacencyList()[vacancy_lattice_id_]) {
      if (config_.GetElementAtLatticeId(neighbor_lattice_id) == solvent_element_) {
        solvent_count_third++;
      }
    }
    if (solvent_count_first == constants::kNumFirstNearestNeighbors &&
        solvent_count_second == constants::kNumSecondNearestNeighbors &&
        solvent_count_third == constants::kNumThirdNearestNeighbors) {
      if (world_rank_ == 0) {
        config_.WriteConfig("escaped.cfg.gz");
        std::cout << "t_exit: " << time_ << std::endl;
        std::cout << "steps: " << steps_ << std::endl;
      }
      steps_ = maximum_steps_ + 1;
    }
  }
}

KineticMcSecondAbstract::KineticMcSecondAbstract(cfg::Config config,
                                                 const unsigned long long int log_dump_steps,
                                                 const unsigned long long int config_dump_steps,
                                                 const unsigned long long int maximum_steps,
                                                 const unsigned long long int thermodynamic_averaging_steps,
                                                 const unsigned long long int restart_steps,
                                                 const double restart_energy,
                                                 const double restart_time,
                                                 const double temperature,
                                                 const std::set<Element> &element_set,
                                                 const std::string &json_coefficients_filename,
                                                 const std::string &time_temperature_filename,
                                                 bool is_early_stop,
                                                 bool is_solute_disp,
                                                 const unsigned long long int seed)
    : KineticMcFirstAbstract(std::move(config),
                             log_dump_steps,
                             config_dump_steps,
                             maximum_steps,
                             thermodynamic_averaging_steps,
                             restart_steps,
                             restart_energy,
                             restart_time,
                             temperature,
                             element_set,
                             json_coefficients_filename,
                             time_temperature_filename,
                             is_early_stop,
                             is_solute_disp,
                             seed),
      previous_j_lattice_id_(config_.GetFirstNeighborsAdjacencyList()[vacancy_lattice_id_][0]) {}

void KineticMcSecondAbstract::OneStepSimulation() {
  KineticMcFirstAbstract::OneStepSimulation();
  previous_j_lattice_id_ = event_k_i_.GetIdJumpPair().first;
}

KineticMcSecondAbstract::~KineticMcSecondAbstract() = default;

SecondOrderSums &SecondOrderSums::operator+=(const SecondOrderSums &summands) {
  beta_bar_k += summands.beta_bar_k;
  beta_k += summands.beta_k;
  gamma_bar_k_j += summands.gamma_bar_k_j;
  gamma_k_j += summands.gamma_k_j;
  beta_k_j += summands.beta_k_j;
  alpha_k_j += summands.alpha_k_j;
  ts_numerator += summands.ts_numerator;
  ts_j_numerator += summands.ts_j_numerator;
  return *this;
}

SecondOrderSums KineticMcSecondAbstract::GetSecondOrderSummands(const JumpEvent &event_k_i,
                                                                const double total_rate_i) const {
  const auto probability_k_i = event_k_i.GetProbability();
  const auto probability_i_k = event_k_i.GetBackwardRate() / total_rate_i;
  const double beta_bar_k_i = probability_k_i * probability_i_k;
  const double beta_k_i = probability_k_i * (1 - probability_i_k);
  const bool is_previous_event = event_k_i.GetIdJumpPair().second == previous_j_lattice_id_;

  // Time in first order Kmc, same for all
  const double t_1 = 1 / total_rate_k_ / constants::kPrefactor;
  // Time in neighbors, different for each first jump
  const double t_i = 1 / total_rate_i / constants::kPrefactor;
  return {beta_bar_k_i,
          beta_k_i,
          is_previous_event ? 0.0 : beta_bar_k_i,
          is_previous_event ? 0.0 : beta_k_i,
          is_previous_event ? beta_k_i : 0.0,
          is_previous_event ? probability_k_i : 0.0,
          (t_1 + t_i) * beta_bar_k_i,
          is_previous_event ? 0.0 : (t_1 + t_i) * beta_bar_k_i};
}

double KineticMcSecondAbstract::GetSecondOrderProbability(const JumpEvent &event_k_i,
                                                          const SecondOrderSums &summands,
                                                          const SecondOrderSums &sums) const {
  const double one_over_one_minus_a_j = 1 / (1 - sums.alpha_k_j);
  if (event_k_i.GetIdJumpPair().second == previous_j_lattice_id_) {
    return one_over_one_minus_a_j * (sums.gamma_bar_k_j / sums.beta_k) * sums.beta_k_j;
  }
  return one_over_one_minus_a_j * (1 + sums.gamma_bar_k_j / sums.beta_k) * summands.beta_k;
}

double KineticMcSecondAbstract::GetSecondOrderTime(const SecondOrderSums &sums) const {
  const auto beta_bar_k = sums.beta_bar_k;
  const auto beta_k = sums.beta_k;
  const auto gamma_bar_k_j = sums.gamma_bar_k_j;
  const auto gamma_k_j = sums.gamma_k_j;
  const auto alpha_k_j = sums.alpha_k_j;
  const auto ts = sums.ts_numerator / beta_bar_k;
  const auto ts_j = sums.ts_j_numerator / gamma_bar_k_j;

  const double t_1 = 1 / total_rate_k_ / constants::kPrefactor;
  const double one_over_one_minus_a_j = 1 / (1 - alpha_k_j);
  return one_over_one_minus_a_j * (gamma_k_j * t_1 + gamma_bar_k_j * (ts_j + t_1 + beta_bar_k / beta_k * ts));
}

}    // namespace mc

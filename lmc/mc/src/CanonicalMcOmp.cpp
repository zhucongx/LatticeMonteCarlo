#include "CanonicalMcOmp.h"
#include <omp.h>
namespace mc {
namespace {
// The sites of the FCC lattice with every coordinate between -reach and reach, in units of half the lattice constant.
std::vector<pred::Offset> OffsetsWithinReach(const int reach) {
  std::vector<pred::Offset> offsets;
  for (int x = -reach; x <= reach; ++x) {
    for (int y = -reach; y <= reach; ++y) {
      for (int z = -reach; z <= reach; ++z) {
        if ((x + y + z) % 2 == 0) {
          offsets.push_back({x, y, z});
        }
      }
    }
  }
  return offsets;
}
}    // namespace

CanonicalMcOmp::CanonicalMcOmp(cfg::Config config,
                               const unsigned long long int log_dump_steps,
                               const unsigned long long int config_dump_steps,
                               const unsigned long long int maximum_steps,
                               const unsigned long long int thermodynamic_averaging_steps,
                               const unsigned long long int restart_steps,
                               const double restart_energy,
                               const double temperature,
                               const std::set<Element> &element_set,
                               const std::string &json_coefficients_filename,
                               const unsigned long long int seed)
    : CanonicalMcAbstract(std::move(config),
                          log_dump_steps,
                          config_dump_steps,
                          maximum_steps,
                          thermodynamic_averaging_steps,
                          restart_steps,
                          restart_energy,
                          temperature,
                          element_set,
                          json_coefficients_filename,
                          seed),
      offsets_within_reach_(OffsetsWithinReach(energy_predictor_.GetReach())) {
  if (world_size_ != 1) {
    if (world_rank_ == 0) {
      std::cout << "Must use 1 process for CanonicalMcOmp. Terminating...\n" << std::endl;
    }
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
#pragma omp parallel  default(none) shared(std::cout)
  {
#pragma omp master
    {
      std::cout << "Using " << omp_get_num_threads() << " threads." << std::endl;
      num_threads_ = static_cast<size_t>(omp_get_num_threads());
    }
  }
  event_vector_.reserve(static_cast<size_t>(omp_get_num_threads()));
}
void CanonicalMcOmp::BuildEventVector() {
  event_vector_.clear();
  unavailable_position_.clear();

  std::pair<size_t, size_t> lattice_id_jump_pair;
  for (size_t i = 0; i < num_threads_; ++i) {
    size_t ct = 0;
    do {
      lattice_id_jump_pair = GenerateLatticeIdJumpPair();
      ct++;
      if (ct == 50) {
        break;
      }
    } while (unavailable_position_.find(lattice_id_jump_pair.first) != unavailable_position_.end()
        || unavailable_position_.find(lattice_id_jump_pair.second) != unavailable_position_.end());
    if (ct == 50) {
      break;
    }
    const auto &frame = energy_predictor_.GetFrame();
    for (auto selected_lattice_index: {lattice_id_jump_pair.first, lattice_id_jump_pair.second}) {
      for (const auto &offset: offsets_within_reach_) {
        unavailable_position_.emplace(frame.SiteAt(selected_lattice_index, offset));
      }
    }
    event_vector_.emplace_back(lattice_id_jump_pair, 0);
  }
#pragma omp parallel for default(none)
  for (auto &event: event_vector_) {
    event.second = energy_predictor_.GetDeFromLatticeIdPair(config_, event.first);
  }
}
void CanonicalMcOmp::Simulate() {
  // while (steps_ <= maximum_steps_ * static_cast<unsigned long long int>(initial_temperature_ / decrement_temperature_ + 1)) {
  while (steps_ <= maximum_steps_) {
    BuildEventVector();
    for (auto [lattice_id_jump_pair, dE]: event_vector_) {
      thermodynamic_averaging_.AddEnergy(energy_);
      Dump();
      // UpdateTemperature();
      SelectEvent(lattice_id_jump_pair, dE);
      ++steps_;
    }
  }
}
} // mc
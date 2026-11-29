#ifndef LMC_LMC_MC_INCLUDE_CANONICALMCOMP_H_
#define LMC_LMC_MC_INCLUDE_CANONICALMCOMP_H_
#include <random>
#include <mpi.h>
#include <omp.h>
#include "CanonicalMcAbstract.h"
namespace mc {

class CanonicalMcOmp : public CanonicalMcAbstract {
  public:
    CanonicalMcOmp(cfg::Config config,
                   unsigned long long int log_dump_steps,
                   unsigned long long int config_dump_steps,
                   unsigned long long int maximum_steps,
                   unsigned long long int thermodynamic_averaging_steps,
                   unsigned long long int restart_steps,
                   double restart_energy,
                   double temperature,
                   const std::set<Element> &element_set,
                   const std::string &json_coefficients_filename,
                   unsigned long long int seed);
    void Simulate() override;
  private:
    void BuildEventVector();
    // helpful properties
    // The energy changes of the events of one round are computed on the same configuration, so no cluster of the
    // model may hold sites of two of them: around each chosen site, the sites within the reach of the clusters along
    // every axis are not available to the other events of the round.
    const std::vector<pred::Offset> offsets_within_reach_;
    std::vector<std::pair<std::pair<size_t, size_t>, double> > event_vector_{};
    std::unordered_set<size_t> unavailable_position_{};
    size_t num_threads_{};
};

} // mc

#endif //LMC_LMC_MC_INCLUDE_CANONICALMCOMP_H_

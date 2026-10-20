// Stochastic simulation: Gillespie SSA, explicit and implicit tau-leaping
// (spec 03 §3.12).

#ifndef QSPFORGE_SOLVER_STOCHASTIC_H
#define QSPFORGE_SOLVER_STOCHASTIC_H

#include <cstdint>
#include <string>
#include <vector>

#include "model/compiled_model.h"
#include "model/spec.h"
#include "solver/simulator.h"

namespace qspforge {

struct StochasticOptions {
  std::string method;  // "ssa", "tau_explicit", "tau_implicit"
  std::uint32_t seed = 1;
  std::uint32_t subject = 1;
  std::vector<double> times;
};

// Fixed tau-leaping settings (spec 03 §3.12.4), reported in provenance.
constexpr double kTauEpsilon = 0.03;
constexpr double kCriticalThreshold = 10.0;
constexpr int kSsaStepsWhenTauSmall = 100;

SimulationResult simulate_stochastic(const CompiledModel& model,
                                     const ModelSpec& spec,
                                     const StochasticOptions& options);

// Counter-based random numbers for one stream (purpose = stochastic).
class RandomStream {
 public:
  RandomStream(std::uint32_t seed, std::uint32_t subject)
      : seed_(seed), subject_(subject) {}
  double uniform();
  // Poisson variate: multiplication method for mean < 30, PTRS otherwise.
  double poisson(double mean);
  std::uint64_t draws() const { return index_; }

 private:
  std::uint32_t seed_;
  std::uint32_t subject_;
  std::uint64_t index_ = 0;
};

}  // namespace qspforge

#endif  // QSPFORGE_SOLVER_STOCHASTIC_H

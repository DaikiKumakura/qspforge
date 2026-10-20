// Deterministic simulation driver (spec 03 §3.2-3.10).

#ifndef QSPFORGE_SOLVER_SIMULATOR_H
#define QSPFORGE_SOLVER_SIMULATOR_H

#include <map>
#include <string>
#include <vector>

#include "model/compiled_model.h"
#include "model/spec.h"

namespace qspforge {

struct SimulationOptions {
  std::string solver;  // "cvode_bdf", "cvode_adams", "ida"
  double rtol = 1e-8;
  double atol = 1e-10;
  std::vector<double> times;  // strictly increasing, >= 0
};

// Fixed solver settings (spec D-063), reported in provenance.
constexpr long kMaxStepsPerOutput = 100000;
constexpr int kEventCascadeLimit = 1000;
constexpr double kNegativeTolerance = 10.0;  // times atol

struct SolverStats {
  long steps = 0;
  long rhs_evals = 0;
  long jac_evals = 0;
  long lin_setups = 0;
  long err_test_fails = 0;
  long nonlin_iters = 0;
  long nonlin_conv_fails = 0;
  long root_evals = 0;
};

struct StochasticStats {
  long reactions = 0;       // reaction events fired (all channels)
  long ssa_steps = 0;       // exact SSA steps
  long leaps = 0;           // accepted tau leaps
  long rejected_leaps = 0;  // leaps rejected for negative populations
  double random_draws = 0;  // uniforms consumed
};

struct NonnegativeCorrection {
  std::string id;
  long count = 0;
  double first_time = 0.0;
  double min_value = 0.0;
};

struct EventLogEntry {
  double time;
  std::string event;
  double priority;
  int round;
};

struct DoseLogEntry {
  double time;
  std::string target;
  std::string type;  // "bolus", "infusion start", "infusion end"
  double amount;     // bolus amount or infusion rate
};

struct Discontinuity {
  double time;
  std::string cause;
};

struct SimulationResult {
  std::vector<double> times;
  std::vector<double> values;  // row-major: times x outputs
  std::vector<std::string> output_names;
  SolverStats stats;
  StochasticStats stochastic;
  std::vector<NonnegativeCorrection> corrections;
  std::vector<EventLogEntry> event_log;
  std::vector<DoseLogEntry> dose_log;
  std::vector<DoseSpec> skipped_doses;
  std::vector<Discontinuity> discontinuities;
  std::string solver;
  std::vector<double> initial_values;  // y0 then z0 (after rules)
  std::vector<std::string> initial_names;
  std::vector<double> parameter_values;  // p at time 0
  std::vector<std::string> parameter_names;
};

SimulationResult simulate_model(const CompiledModel& model,
                                const ModelSpec& spec,
                                const SimulationOptions& options);

}  // namespace qspforge

#endif  // QSPFORGE_SOLVER_SIMULATOR_H

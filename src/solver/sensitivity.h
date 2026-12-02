// Local (forward) sensitivity analysis (spec 04 §4.3).
//
// The state sensitivities S = dy/dtheta are integrated together with y as
// one augmented system, so they take part in the step size and error
// control. theta are declared parameter values.

#ifndef QSPFORGE_SOLVER_SENSITIVITY_H
#define QSPFORGE_SOLVER_SENSITIVITY_H

#include <string>
#include <vector>

#include "model/compiled_model.h"
#include "model/spec.h"
#include "solver/simulator.h"

namespace qspforge {

struct SensitivityResult {
  std::vector<double> times;
  std::vector<std::string> output_names;
  std::vector<std::string> parameter_names;
  // values: [time][output]; sens: [time][output][parameter]
  std::vector<double> values;
  std::vector<double> sens;
  SolverStats stats;
  std::string solver;
};

// theta_slots: declared slots (CompiledModel::declared_slot) of the
// parameters. Models with events or algebraic rules are not supported.
SensitivityResult sensitivity_model(const CompiledModel& model,
                                    const RunInputs& run,
                                    const SimulationOptions& options,
                                    const std::vector<int>& theta_slots,
                                    const std::vector<std::string>& names);

}  // namespace qspforge

#endif  // QSPFORGE_SOLVER_SENSITIVITY_H

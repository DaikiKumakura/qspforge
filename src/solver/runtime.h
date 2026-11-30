// Run-time pieces shared by the deterministic and stochastic simulators:
// program evaluation, initial values, outputs, doses and events
// (spec 03 §3.3-3.6, §3.12).

#ifndef QSPFORGE_SOLVER_RUNTIME_H
#define QSPFORGE_SOLVER_RUNTIME_H

#include <functional>
#include <string>
#include <vector>

#include "model/compiled_model.h"
#include "model/spec.h"
#include "solver/simulator.h"

namespace qspforge {

std::string format_number(double x);

// A tape with its registers and the static-segment version it last saw.
struct Program {
  const Tape* tape = nullptr;
  std::vector<double> registers;
  long version = -1;

  void bind(const Tape& t) {
    tape = &t;
    registers.assign(static_cast<std::size_t>(t.n_registers()) + 1, 0.0);
  }
  double output(int i) const { return tape->output(registers.data(), i); }
};

// Owns the input vector [time, y, z, p, u] and evaluates programs on it.
class Evaluator {
 public:
  explicit Evaluator(const CompiledModel& m);

  void set_time(double t) { inputs[0] = t; }
  void set_state(const double* y);
  void set_p(int j, double v);
  void set_u(int m, double v);
  double p(int j) const { return inputs[model.p_slot(j)]; }
  void eval(Program& prog);

  const CompiledModel& model;
  std::vector<double> inputs;
  Program rhs, jac, out, roots, events, propensities, propensity_jac;

 private:
  long version_ = 0;
};

// Evaluates the initial-value program and sets p; fills `state` ([y; z]).
void compute_initial_values(const CompiledModel& m, Evaluator& ev,
                            const std::vector<double>& inputs,
                            std::vector<double>& state);

// Writes outputs for row `row` of `result` at time t and state s.
void emit_outputs(const CompiledModel& m, Evaluator& ev, SimulationResult& r,
                  std::size_t row, double t, const std::vector<double>& s);

// Applies bolus doses at time t to `state` and sets infusion rates for the
// infusions active at t. Returns true if any dose started or ended at t.
bool apply_doses(const CompiledModel& m, const std::vector<DoseSpec>& doses,
                 Evaluator& ev,
                 std::vector<double>& state, double t, SimulationResult& r);

// Earliest dose start or infusion end strictly after t.
double next_dose_time(const std::vector<DoseSpec>& doses, double t);

// Event triggers, cascades and delayed events (spec 03 §3.5).
class EventEngine {
 public:
  enum class LeafMode {
    kCrossing,  // continuous states: g == 0 keeps the previous value
    kDirect     // discrete states: comparisons evaluated as written
  };

  EventEngine(const CompiledModel& m, Evaluator& ev,
              std::vector<double>& state, SimulationResult& result,
              LeafMode mode);

  // Called after each group of simultaneous event assignments (DAE
  // consistency); may modify the state.
  std::function<void(double)> after_group;

  void initialise(double t);
  // Root return from a continuous solver with crossing directions.
  void process_roots(double t, const std::vector<int>& dirs);
  // Re-evaluates leaves (direct mode) and runs any events now triggered.
  void process_state_change(double t);
  // At a known discontinuity time: time leaves crossing at t and delayed
  // events due at t take part.
  void process_scheduled(double t);
  // Earliest time-leaf threshold or delayed event strictly after t.
  double next_time(double t);

  bool empty() const { return m_.events().empty(); }
  bool state_changed() const { return state_changed_; }
  void clear_state_changed() { state_changed_ = false; }

 private:
  struct DelayedEvent {
    double time;
    int event;
    std::vector<double> values;
    long order;
  };

  const CompiledModel& m_;
  Evaluator& ev_;
  std::vector<double>& state_;
  SimulationResult& result_;
  LeafMode mode_;
  std::vector<bool> leaf_state_;
  std::vector<bool> trigger_prev_;
  std::vector<DelayedEvent> delayed_;
  long delayed_order_ = 0;
  bool state_changed_ = false;

  void evaluate_program(double t);
  void refresh_leaves(double t);
  bool trigger_value(const CompiledEvent& e, int node) const;
  std::vector<double> assignment_values(const CompiledEvent& e) const;
  void apply_assignments(const CompiledEvent& e,
                         const std::vector<double>& values, double t);
  void run(double t, bool include_scheduled);
};

}  // namespace qspforge

#endif  // QSPFORGE_SOLVER_RUNTIME_H

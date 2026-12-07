// Compiled form of a validated model (spec 06 §6.4).
//
// Input vector layout shared by all run-time programs:
//   [time][y: differential variables][z: algebraic variables]
//   [p: parameters and constant volumes][u: infusion rates]
// Species are always represented by their amounts. Assignment-rule targets
// have no slot: their expressions are inlined into the graph.
//
// Initial values are computed by a separate program whose inputs are the
// declared values (after variants) of all components, so that initial and
// assignment rules are evaluated together in dependency order
// (spec 02 §2.9, 03 §3.3).

#ifndef QSPFORGE_MODEL_COMPILED_MODEL_H
#define QSPFORGE_MODEL_COMPILED_MODEL_H

#include <map>
#include <string>
#include <vector>

#include "expression/graph.h"
#include "model/spec.h"

namespace qspforge {

struct Variable {
  std::string id;
  std::string kind;  // "species", "state", "parameter", "compartment"
  bool nonnegative = false;
};

// Boolean structure of an event trigger over comparison leaves.
struct TriggerNode {
  enum class Kind { kLeaf, kAnd, kOr, kNot } kind;
  int leaf = -1;
  std::vector<int> children;  // indices into Trigger::nodes
};

struct TriggerLeaf {
  Op op;           // kLt, kLe, kGt, kGe (comparison g op 0, g = lhs - rhs)
  bool scheduled;  // time-only: g = time - threshold
  int g_output;    // output index in the event program (g value)
  int root_index;  // index among solver root functions (-1 if scheduled)
  int threshold_output;  // scheduled leaves: output index of threshold
};

struct EventAssignmentTarget {
  enum class Kind { kY, kP } kind;
  int index;               // y index or p index
  bool concentration;      // species concentration: value * volume
  int volume_output = -1;  // event program output with the volume
  int value_output;        // event program output with the value
};

struct CompiledEvent {
  std::string id;
  double delay;
  double priority;
  bool trigger_initial_value;
  bool persistent;
  bool use_values_from_trigger_time;
  bool values_at_trigger;
  std::vector<TriggerNode> nodes;  // nodes[0] is the root
  std::vector<EventAssignmentTarget> assignments;
};

// A stochastic reaction channel (spec 03 §3.12): irreversible reactions give
// one channel, reversible reactions a forward and a reverse channel.
struct ReactionChannel {
  std::string reaction;
  bool reverse = false;
  std::vector<std::pair<int, double>> change;     // (y index, amount change)
  std::vector<std::pair<int, double>> reactants;  // (y index, coefficient)
  double order = 0.0;                             // sum of reactant coefs
  bool depends_on_time = false;
};

class CompiledModel {
 public:
  explicit CompiledModel(const ModelSpec& spec, bool optimize = true);

  // Layout.
  int n_y() const { return static_cast<int>(y_vars_.size()); }
  int n_z() const { return static_cast<int>(z_vars_.size()); }
  int n_p() const { return static_cast<int>(p_ids_.size()); }
  int n_u() const { return static_cast<int>(u_species_.size()); }
  int n_inputs() const { return 1 + n_y() + n_z() + n_p() + n_u(); }
  int y_slot(int i) const { return 1 + i; }
  int z_slot(int k) const { return 1 + n_y() + k; }
  int p_slot(int j) const { return 1 + n_y() + n_z() + j; }
  int u_slot(int m) const { return 1 + n_y() + n_z() + n_p() + m; }
  bool is_dae() const { return n_z() > 0; }

  const std::vector<Variable>& y_vars() const { return y_vars_; }
  const std::vector<Variable>& z_vars() const { return z_vars_; }
  const std::vector<std::string>& p_ids() const { return p_ids_; }
  // y index of the species fed by each infusion slot.
  const std::vector<int>& u_species() const { return u_species_; }
  int infusion_slot_of_species(int y_index) const;
  int y_index_of(const std::string& id) const;
  int p_index_of(const std::string& id) const;
  // y indices of compartments whose volume is a differential variable.
  const std::vector<int>& volume_y() const { return volume_y_; }

  // Programs. RHS outputs: f (n_y) then algebraic residuals g (n_z).
  const Tape& rhs() const { return rhs_; }
  // Jacobian entries d(rhs output row)/d(variable col), col in [0, n_y+n_z).
  const Tape& jacobian() const { return jacobian_; }
  const std::vector<std::pair<int, int>>& jacobian_pattern() const {
    return jacobian_pattern_;
  }
  const Tape& outputs() const { return outputs_; }
  const std::vector<std::string>& output_names() const { return output_names_; }
  // Root functions for state-dependent trigger comparisons.
  const Tape& roots() const { return roots_; }
  int n_roots() const { return n_roots_; }
  // Event program: leaf g values, thresholds, assignment values, volumes.
  const Tape& events_program() const { return events_; }
  const std::vector<CompiledEvent>& events() const { return compiled_events_; }
  const std::vector<TriggerLeaf>& leaves() const { return leaves_; }

  // Stochastic channels: propensities (amount per time) and their Jacobian
  // with respect to y (pattern: (channel, y index)).
  const std::vector<ReactionChannel>& channels() const { return channels_; }
  const Tape& propensities() const { return propensities_; }
  const Tape& propensity_jacobian() const { return propensity_jacobian_; }
  const std::vector<std::pair<int, int>>& propensity_jacobian_pattern() const {
    return propensity_jacobian_pattern_;
  }

  // Initial values: inputs are the declared values (initial_inputs()),
  // outputs are y0 (n_y), z0 (n_z), p0 (n_p).
  const Tape& initial() const { return initial_; }
  const std::vector<double>& initial_inputs() const { return initial_inputs_; }
  // Slot of a declared value (compartment volume, species/state initial
  // value, parameter value) in initial_inputs(); -1 if unknown.
  int declared_slot(const std::string& id) const {
    auto it = declared_slot_.find(id);
    return it == declared_slot_.end() ? -1 : it->second;
  }
  const ModelSpec& spec() const { return spec_; }

  // Programs for forward sensitivity analysis (spec 04 §4.3), built on first
  // use: derivatives of the right-hand side and outputs with respect to the
  // parameter slots and of the initial values with respect to the declared
  // values. Not thread-safe; call once before running threads.
  struct SensitivityPrograms {
    Tape param_jac;  // d f_i / d p_j, pattern (row i, p index j)
    std::vector<std::pair<int, int>> param_jac_pattern;
    Tape out_jac_y;  // d output_o / d y_i, pattern (o, i)
    std::vector<std::pair<int, int>> out_jac_y_pattern;
    Tape out_jac_p;  // d output_o / d p_j, pattern (o, j)
    std::vector<std::pair<int, int>> out_jac_p_pattern;
    Tape init_jac;  // d [y0; p0] / d declared value, pattern (output, slot)
    std::vector<std::pair<int, int>> init_jac_pattern;
  };
  const SensitivityPrograms& sensitivity_programs() const;

  // Static-slot mask for run-time programs (p and u slots).
  std::vector<bool> static_slots() const;

  int graph_size() const { return graph_.size(); }

 private:
  ModelSpec spec_;
  mutable ExprGraph graph_;
  mutable ExprGraph init_graph_;
  std::vector<int> rhs_nodes_;
  std::vector<int> output_nodes_;
  std::vector<int> init_nodes_;
  mutable bool sens_built_ = false;
  mutable SensitivityPrograms sens_;

  std::vector<Variable> y_vars_;
  std::vector<Variable> z_vars_;
  std::vector<std::string> p_ids_;
  std::vector<int> u_species_;
  std::vector<int> volume_y_;
  std::map<std::string, int> y_index_;
  std::map<std::string, int> z_index_;
  std::map<std::string, int> p_index_;
  std::map<int, int> u_of_y_;

  std::map<std::string, const RuleSpec*> rule_of_;
  std::map<std::string, const OdeSpec*> ode_of_;
  std::map<std::string, const CompartmentSpec*> compartment_of_;
  std::map<std::string, const SpeciesSpec*> species_of_;
  std::map<std::string, const ObservableSpec*> observable_of_;

  // Run-time graph construction.
  std::map<std::string, int> memo_value_;
  std::map<std::string, int> memo_amount_;
  std::map<std::string, int> memo_rule_;
  std::vector<int> f_nodes_;
  std::vector<char> f_state_;  // 0 = not built, 1 = in progress, 2 = done
  std::map<std::string, int> dvdt_memo_;
  std::vector<int> reaction_rate_nodes_;
  std::vector<int> channel_nodes_;
  std::vector<ReactionChannel> channels_;
  Tape propensities_, propensity_jacobian_;
  std::vector<std::pair<int, int>> propensity_jacobian_pattern_;

  Tape rhs_, jacobian_, outputs_, roots_, events_, initial_;
  std::vector<std::pair<int, int>> jacobian_pattern_;
  std::vector<std::string> output_names_;
  int n_roots_ = 0;
  std::vector<CompiledEvent> compiled_events_;
  std::vector<TriggerLeaf> leaves_;

  // Initial graph construction.
  std::map<std::string, int> init_memo_value_;
  std::map<std::string, int> init_memo_amount_;
  std::map<std::string, int> declared_slot_;
  std::vector<double> initial_inputs_;

  void build_layout();
  int lower(const std::string& text, const std::string& expected,
            bool allow_observables, const std::string& what);
  int resolve(const std::string& name, bool amount);
  int value_node(const std::string& id);
  int amount_node(const std::string& species);
  int volume_node(const std::string& compartment);
  int rule_node(const std::string& id);
  int f_node(int y_index);
  int build_f(int y_index);
  int dvdt_node(const std::string& compartment);
  void build_reactions();
  void build_events(std::vector<int>& event_outputs);
  int build_trigger(const struct AstNode& ast, CompiledEvent& event,
                    std::vector<int>& event_outputs);
  void build_initial();
  int init_resolve(const std::string& name, bool amount);
  int init_value(const std::string& id);
  int init_amount(const std::string& species);
};

}  // namespace qspforge

#endif  // QSPFORGE_MODEL_COMPILED_MODEL_H

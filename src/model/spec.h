// Normalised model description passed from R after validation
// (spec 06 §6.2). R resolves reaction equations, targets, unit conversion
// factors between amount units, variants and dose schedules; native code
// receives plain data.

#ifndef QSPFORGE_MODEL_SPEC_H
#define QSPFORGE_MODEL_SPEC_H

#include <string>
#include <vector>

#include "expression/check.h"
#include "native.h"

namespace qspforge {

struct CompartmentSpec {
  std::string id;
  double volume;  // declared value after variants
};

struct SpeciesSpec {
  std::string id;
  std::string compartment;
  double initial;  // declared value after variants (initial_type units)
  bool initial_is_amount;
  bool nonnegative;
  bool boundary;
};

struct StateSpec {
  std::string id;
  double initial;
  bool nonnegative;
};

struct ParameterSpec {
  std::string id;
  double value;
};

struct OdeSpec {
  std::string target;
  std::string kind;   // "species", "state", "parameter", "compartment"
  std::string basis;  // "", "amount", "concentration"
  std::string rhs;
  std::string expected;  // unit the rhs must have
};

struct RuleSpec {
  std::string target;  // component ID
  bool target_amount;  // amount(target)
  std::string type;    // "initial", "assignment", "algebraic"
  std::string expression;
  std::string expected;  // "" for algebraic rules
};

struct StoichiometrySpec {
  std::string species;
  double coefficient;  // net (products - reactants)
  double factor;       // reference amount unit -> species amount unit
  double reactant;     // coefficient on the reactant side (0 if absent)
  double product;      // coefficient on the product side (0 if absent)
};

struct ReactionSpec {
  std::string id;
  std::string basis;        // "concentration" or "amount"
  std::string compartment;  // concentration basis: compartment volume used
  std::string expected;     // unit of the rate expression(s)
  std::string forward;      // rate (irreversible) or forward rate
  std::string reverse;      // "" if irreversible
  std::vector<StoichiometrySpec> stoichiometry;
};

struct AssignmentSpec {
  std::string target;
  bool target_amount;
  std::string expression;
  std::string expected;
};

struct EventSpec {
  std::string id;
  std::string trigger;
  double delay;
  double priority;
  bool trigger_initial_value;
  bool persistent;
  bool use_values_from_trigger_time;
  bool values_at_trigger;  // zero-delay events too (SBML semantics)
  std::vector<AssignmentSpec> assignments;
};

struct ObservableSpec {
  std::string id;
  std::string expression;
  std::string unit;
};

struct DoseSpec {
  std::string target;
  double time;
  double amount;  // applied amount in the species amount unit
  bool infusion;
  double rate;  // applied rate in species amount unit per time (infusion)
  double end_time;
};

struct ModelSpec {
  std::string time_unit;
  SymbolTable symbols;
  bool lenient = false;  // unit_check = "report"
  std::vector<CompartmentSpec> compartments;
  std::vector<SpeciesSpec> species;
  std::vector<StateSpec> states;
  std::vector<ParameterSpec> parameters;
  std::vector<OdeSpec> odes;
  std::vector<RuleSpec> rules;
  std::vector<ReactionSpec> reactions;
  std::vector<EventSpec> events;
  std::vector<ObservableSpec> observables;
  std::vector<std::string> outputs;  // IDs or amount(ID)
  std::vector<DoseSpec> doses;
};

// Values that change from run to run without changing the compiled model.
struct RunInputs {
  std::vector<double> initial_inputs;  // declared values, in slot order
  std::vector<DoseSpec> doses;
};

ModelSpec model_spec_from_r(SEXP spec);

// Dose table: list(target, time, amount, infusion, rate, end_time).
std::vector<DoseSpec> doses_from_r(SEXP doses);

}  // namespace qspforge

#endif  // QSPFORGE_MODEL_SPEC_H

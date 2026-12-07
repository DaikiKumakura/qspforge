#include "model/compiled_model.h"

#include <algorithm>
#include <functional>
#include <set>

#include "errors.h"
#include "expression/check.h"
#include "expression/lower.h"
#include "expression/parser.h"

namespace qspforge {

namespace {

// Parses, checks and lowers one expression into `graph`.
int lower_into(ExprGraph& graph, const SymbolResolver& resolve,
               const SymbolTable& symbols, const Unit& time_unit,
               const std::string& text, const std::string& expected,
               bool allow_observables, const std::string& what, bool lenient) {
  CheckContext context;
  context.symbols = &symbols;
  context.time_unit = time_unit;
  context.allow_observables = allow_observables;
  context.lenient = lenient;
  AstPtr ast = parse_expression(text);
  CheckedExpression checked = check_expression(text, *ast, context);
  if (!expected.empty()) {
    coerce_to_unit(checked, Unit::parse(expected), text, what, lenient);
  } else if (checked.boolean) {
    throw Error(ErrorKind::kExpression,
                "Invalid expression '" + text + "': " + what +
                    " must be numeric, not a condition.");
  }
  return lower_to_graph(*checked.ast, graph, resolve);
}

Op flip(Op op) {
  switch (op) {
    case Op::kLt:
      return Op::kGt;
    case Op::kLe:
      return Op::kGe;
    case Op::kGt:
      return Op::kLt;
    case Op::kGe:
      return Op::kLe;
    default:
      return op;
  }
}

Op comparison_op(const std::string& op) {
  if (op == "<") return Op::kLt;
  if (op == "<=") return Op::kLe;
  if (op == ">") return Op::kGt;
  if (op == ">=") return Op::kGe;
  throw Error(ErrorKind::kValidation,
              "'" + op + "' cannot be used in event triggers.");
}

}  // namespace

CompiledModel::CompiledModel(const ModelSpec& spec, bool optimize)
    : spec_(spec), graph_(optimize), init_graph_(optimize) {
  for (const auto& r : spec_.rules) rule_of_[r.target] = &r;
  for (const auto& o : spec_.odes) ode_of_[o.target] = &o;
  for (const auto& c : spec_.compartments) compartment_of_[c.id] = &c;
  for (const auto& s : spec_.species) species_of_[s.id] = &s;
  for (const auto& o : spec_.observables) observable_of_[o.id] = &o;

  build_layout();
  build_reactions();

  // Right-hand side and algebraic residuals.
  f_nodes_.assign(n_y(), -1);
  f_state_.assign(n_y(), 0);
  std::vector<int> rhs_outputs;
  for (int i = 0; i < n_y(); ++i) rhs_outputs.push_back(f_node(i));
  for (int k = 0; k < n_z(); ++k) {
    const RuleSpec* rule = rule_of_.at(z_vars_[k].id);
    rhs_outputs.push_back(
        lower(rule->expression, "", false,
              "the algebraic rule for '" + rule->target + "'"));
  }

  // Jacobian with respect to y and z.
  std::vector<int> jac_outputs;
  const int first_var_slot = 1;
  const int last_var_slot = n_y() + n_z();  // inclusive
  for (int row = 0; row < static_cast<int>(rhs_outputs.size()); ++row) {
    for (int slot : graph_.slots_used(rhs_outputs[row])) {
      if (slot < first_var_slot || slot > last_var_slot) continue;
      const int d = graph_.derivative(rhs_outputs[row], slot);
      if (graph_.is_constant(d, 0.0)) continue;
      jacobian_pattern_.emplace_back(row, slot - first_var_slot);
      jac_outputs.push_back(d);
    }
  }

  // Outputs.
  std::vector<int> output_nodes;
  for (const auto& name : spec_.outputs) {
    output_names_.push_back(name);
    if (name.rfind("amount(", 0) == 0) {
      output_nodes.push_back(amount_node(name.substr(7, name.size() - 8)));
    } else {
      output_nodes.push_back(resolve(name, false));
    }
  }

  // Events.
  std::vector<int> event_outputs;
  std::vector<int> root_nodes;
  build_events(event_outputs);
  for (const auto& leaf : leaves_) {
    if (!leaf.scheduled) root_nodes.push_back(event_outputs[leaf.g_output]);
  }
  n_roots_ = static_cast<int>(root_nodes.size());

  rhs_nodes_ = rhs_outputs;
  output_nodes_ = output_nodes;
  const std::vector<bool> statics = static_slots();
  rhs_ = Tape(graph_, rhs_outputs, statics);
  jacobian_ = Tape(graph_, jac_outputs, statics);
  outputs_ = Tape(graph_, output_nodes, statics);
  roots_ = Tape(graph_, root_nodes, statics);
  events_ = Tape(graph_, event_outputs, statics);

  std::vector<int> prop_jac_outputs;
  for (int c = 0; c < static_cast<int>(channel_nodes_.size()); ++c) {
    for (int slot : graph_.slots_used(channel_nodes_[c])) {
      if (slot < 1 || slot > n_y()) continue;
      const int d = graph_.derivative(channel_nodes_[c], slot);
      if (graph_.is_constant(d, 0.0)) continue;
      propensity_jacobian_pattern_.emplace_back(c, slot - 1);
      prop_jac_outputs.push_back(d);
    }
  }
  propensities_ = Tape(graph_, channel_nodes_, statics);
  propensity_jacobian_ = Tape(graph_, prop_jac_outputs, statics);

  build_initial();
}

std::vector<bool> CompiledModel::static_slots() const {
  std::vector<bool> out(n_inputs(), false);
  for (int j = 0; j < n_p(); ++j) out[p_slot(j)] = true;
  for (int m = 0; m < n_u(); ++m) out[u_slot(m)] = true;
  return out;
}

int CompiledModel::y_index_of(const std::string& id) const {
  auto it = y_index_.find(id);
  return it == y_index_.end() ? -1 : it->second;
}

int CompiledModel::p_index_of(const std::string& id) const {
  auto it = p_index_.find(id);
  return it == p_index_.end() ? -1 : it->second;
}

int CompiledModel::infusion_slot_of_species(int y_index) const {
  auto it = u_of_y_.find(y_index);
  return it == u_of_y_.end() ? -1 : it->second;
}

// ---------------------------------------------------------------------------
// Layout

void CompiledModel::build_layout() {
  auto rule_type = [&](const std::string& id) -> std::string {
    auto it = rule_of_.find(id);
    return it == rule_of_.end() ? "" : it->second->type;
  };
  auto place = [&](const std::string& id, const std::string& kind,
                   bool nonnegative, bool can_be_parameter) {
    const std::string type = rule_type(id);
    if (type == "assignment") return;
    if (type == "algebraic") {
      z_index_[id] = n_z();
      z_vars_.push_back({id, kind, nonnegative});
      return;
    }
    if (!can_be_parameter || ode_of_.count(id) > 0) {
      y_index_[id] = n_y();
      y_vars_.push_back({id, kind, nonnegative});
      return;
    }
    p_index_[id] = n_p();
    p_ids_.push_back(id);
  };
  for (const auto& s : spec_.species)
    place(s.id, "species", s.nonnegative, false);
  for (const auto& s : spec_.states) place(s.id, "state", s.nonnegative, false);
  for (const auto& c : spec_.compartments)
    place(c.id, "compartment", false, true);
  for (const auto& p : spec_.parameters) place(p.id, "parameter", false, true);

  for (const auto& c : spec_.compartments) {
    auto it = y_index_.find(c.id);
    if (it != y_index_.end()) volume_y_.push_back(it->second);
  }

  std::set<int> infused;
  for (const auto& d : spec_.doses) {
    const int yi = y_index_of(d.target);
    if (yi < 0) {
      throw Error(ErrorKind::kValidation,
                  "Invalid dose target '" + d.target + "'.", "dose", d.target);
    }
    if (d.infusion) infused.insert(yi);
  }
  for (int yi : infused) {
    u_of_y_[yi] = static_cast<int>(u_species_.size());
    u_species_.push_back(yi);
  }
}

// ---------------------------------------------------------------------------
// Run-time graph

int CompiledModel::lower(const std::string& text, const std::string& expected,
                         bool allow_observables, const std::string& what) {
  return lower_into(
      graph_,
      [this](const std::string& name, bool amount) {
        return resolve(name, amount);
      },
      spec_.symbols, Unit::parse(spec_.time_unit), text, expected,
      allow_observables, what, spec_.lenient);
}

int CompiledModel::resolve(const std::string& name, bool amount) {
  if (name == "time") return graph_.variable(0);
  if (amount) return amount_node(name);
  auto sp = species_of_.find(name);
  if (sp != species_of_.end()) {
    return graph_.binary(Op::kDiv, amount_node(name),
                         volume_node(sp->second->compartment));
  }
  auto obs = observable_of_.find(name);
  if (obs != observable_of_.end()) {
    const std::string key = "observable:" + name;
    auto memo = memo_value_.find(key);
    if (memo != memo_value_.end()) return memo->second;
    const int node = lower(obs->second->expression, obs->second->unit, true,
                           "observable '" + name + "'");
    memo_value_[key] = node;
    return node;
  }
  return value_node(name);
}

int CompiledModel::value_node(const std::string& id) {
  auto memo = memo_value_.find(id);
  if (memo != memo_value_.end()) return memo->second;
  int node;
  auto rule = rule_of_.find(id);
  if (rule != rule_of_.end() && rule->second->type == "assignment") {
    node = rule_node(id);
  } else if (y_index_.count(id)) {
    node = graph_.variable(y_slot(y_index_.at(id)));
  } else if (z_index_.count(id)) {
    node = graph_.variable(z_slot(z_index_.at(id)));
  } else if (p_index_.count(id)) {
    node = graph_.variable(p_slot(p_index_.at(id)));
  } else {
    throw Error(ErrorKind::kGeneric, "internal error: unknown symbol " + id);
  }
  memo_value_[id] = node;
  return node;
}

int CompiledModel::amount_node(const std::string& species) {
  auto memo = memo_amount_.find(species);
  if (memo != memo_amount_.end()) return memo->second;
  int node;
  auto rule = rule_of_.find(species);
  if (rule != rule_of_.end() && rule->second->type == "assignment") {
    node = rule_node(species);
    if (!rule->second->target_amount) {
      node = graph_.binary(Op::kMul, node,
                           volume_node(species_of_.at(species)->compartment));
    }
  } else if (y_index_.count(species)) {
    node = graph_.variable(y_slot(y_index_.at(species)));
  } else if (z_index_.count(species)) {
    node = graph_.variable(z_slot(z_index_.at(species)));
  } else {
    throw Error(ErrorKind::kGeneric,
                "internal error: unknown species " + species);
  }
  memo_amount_[species] = node;
  return node;
}

int CompiledModel::volume_node(const std::string& compartment) {
  return value_node(compartment);
}

int CompiledModel::rule_node(const std::string& id) {
  auto memo = memo_rule_.find(id);
  if (memo != memo_rule_.end()) return memo->second;
  const RuleSpec* rule = rule_of_.at(id);
  const int node =
      lower(rule->expression, rule->expected, false,
            "the " + rule->type + " rule for '" + rule->target + "'");
  memo_rule_[id] = node;
  return node;
}

void CompiledModel::build_reactions() {
  for (const auto& r : spec_.reactions) {
    const bool by_volume = r.basis == "concentration";
    auto amount_rate = [&](int rate) {
      return by_volume
                 ? graph_.binary(Op::kMul, rate, volume_node(r.compartment))
                 : rate;
    };
    const int forward = lower(r.forward, r.expected, false,
                              "the rate of reaction '" + r.id + "'");
    int rate = forward;
    int reverse = -1;
    if (!r.reverse.empty()) {
      reverse = lower(r.reverse, r.expected, false,
                      "the reverse rate of reaction '" + r.id + "'");
      rate = graph_.binary(Op::kSub, forward, reverse);
    }
    reaction_rate_nodes_.push_back(amount_rate(rate));

    // Stochastic channels (boundary species do not change).
    for (int direction = 0; direction < (reverse >= 0 ? 2 : 1); ++direction) {
      ReactionChannel channel;
      channel.reaction = r.id;
      channel.reverse = direction == 1;
      const double sign = direction == 0 ? 1.0 : -1.0;
      for (const auto& st : r.stoichiometry) {
        const int yi = y_index_of(st.species);
        const double from = direction == 0 ? st.reactant : st.product;
        if (from > 0 && yi >= 0) {
          channel.reactants.emplace_back(yi, from);
          channel.order += from;
        }
        if (st.coefficient == 0.0 || yi < 0) continue;
        if (species_of_.at(st.species)->boundary) continue;
        channel.change.emplace_back(yi, sign * st.coefficient * st.factor);
      }
      const int node = amount_rate(direction == 0 ? forward : reverse);
      for (int slot : graph_.slots_used(node)) {
        if (slot == 0) channel.depends_on_time = true;
      }
      channel_nodes_.push_back(node);
      channels_.push_back(channel);
    }
  }
}

int CompiledModel::f_node(int y_index) {
  if (f_state_[y_index] == 2) return f_nodes_[y_index];
  if (f_state_[y_index] == 1) {
    throw Error(ErrorKind::kValidation,
                "The equations for '" + y_vars_[y_index].id +
                    "' depend on their own time derivative through a "
                    "dynamic compartment volume.",
                y_vars_[y_index].kind, y_vars_[y_index].id);
  }
  f_state_[y_index] = 1;
  f_nodes_[y_index] = build_f(y_index);
  f_state_[y_index] = 2;
  return f_nodes_[y_index];
}

int CompiledModel::build_f(int y_index) {
  const Variable& var = y_vars_[y_index];
  std::vector<int> terms;
  auto ode = ode_of_.find(var.id);

  if (var.kind == "species") {
    const SpeciesSpec* s = species_of_.at(var.id);
    if (!s->boundary) {
      for (std::size_t r = 0; r < spec_.reactions.size(); ++r) {
        for (const auto& st : spec_.reactions[r].stoichiometry) {
          if (st.species != var.id || st.coefficient == 0.0) continue;
          const double scale = st.coefficient * st.factor;
          terms.push_back(graph_.binary(Op::kMul, reaction_rate_nodes_[r],
                                        graph_.constant(scale)));
        }
      }
    }
    if (ode != ode_of_.end()) {
      const OdeSpec* o = ode->second;
      const std::string what = "the right-hand side of d(" + var.id + ")/dt";
      const int rhs = lower(o->rhs, o->expected, false, what);
      if (o->basis == "amount") {
        terms.push_back(rhs);
      } else {
        // dA/dt = V dC/dt + C dV/dt
        const int volume = volume_node(s->compartment);
        terms.push_back(graph_.binary(Op::kMul, volume, rhs));
        const int dvdt = dvdt_node(s->compartment);
        if (!graph_.is_constant(dvdt, 0.0)) {
          const int conc = resolve(var.id, false);
          terms.push_back(graph_.binary(Op::kMul, conc, dvdt));
        }
      }
    }
    const int u = infusion_slot_of_species(y_index);
    if (u >= 0) terms.push_back(graph_.variable(u_slot(u)));
  } else if (ode != ode_of_.end()) {
    const OdeSpec* o = ode->second;
    terms.push_back(lower(o->rhs, o->expected, false,
                          "the right-hand side of d(" + var.id + ")/dt"));
  }

  if (terms.empty()) return graph_.constant(0.0);
  int sum = terms[0];
  for (std::size_t i = 1; i < terms.size(); ++i) {
    sum = graph_.binary(Op::kAdd, sum, terms[i]);
  }
  return sum;
}

int CompiledModel::dvdt_node(const std::string& compartment) {
  auto memo = dvdt_memo_.find(compartment);
  if (memo != dvdt_memo_.end()) return memo->second;
  int node;
  if (y_index_.count(compartment)) {
    node = f_node(y_index_.at(compartment));
  } else if (rule_of_.count(compartment) &&
             rule_of_.at(compartment)->type == "assignment") {
    // dV/dt = sum_j dV/dy_j * f_j + dV/dtime
    const int volume = rule_node(compartment);
    node = graph_.constant(0.0);
    bool first = true;
    for (int slot : graph_.slots_used(volume)) {
      int term;
      if (slot == 0) {
        term = graph_.derivative(volume, 0);
      } else if (slot >= 1 && slot <= n_y()) {
        const int d = graph_.derivative(volume, slot);
        if (graph_.is_constant(d, 0.0)) continue;
        term = graph_.binary(Op::kMul, d, f_node(slot - 1));
      } else if (slot > n_y() && slot <= n_y() + n_z()) {
        throw Error(ErrorKind::kValidation,
                    "The volume of '" + compartment +
                        "' depends on an algebraic variable; concentration-"
                        "basis ODEs in it are not supported.",
                    "compartment", compartment,
                    "Use basis = \"amount\" for species ODEs in this "
                    "compartment.");
      } else {
        continue;  // parameters and infusion rates are piecewise constant
      }
      if (graph_.is_constant(term, 0.0)) continue;
      node = first ? term : graph_.binary(Op::kAdd, node, term);
      first = false;
    }
  } else {
    node = graph_.constant(0.0);
  }
  dvdt_memo_[compartment] = node;
  return node;
}

// ---------------------------------------------------------------------------
// Events

namespace {

bool is_time_var(const ExprGraph& g, int node) {
  return g.node(node).op == Op::kVar && g.node(node).slot == 0;
}

// node == time * k with constant k > 0: returns k, otherwise 0.
double scaled_time_factor(const ExprGraph& g, int node) {
  if (is_time_var(g, node)) return 1.0;
  const GraphNode& n = g.node(node);
  if (n.op != Op::kMul) return 0.0;
  if (is_time_var(g, n.a) && g.node(n.b).op == Op::kConst &&
      g.node(n.b).value > 0) {
    return g.node(n.b).value;
  }
  if (is_time_var(g, n.b) && g.node(n.a).op == Op::kConst &&
      g.node(n.a).value > 0) {
    return g.node(n.a).value;
  }
  return 0.0;
}

}  // namespace

int CompiledModel::build_trigger(const AstNode& ast, CompiledEvent& event,
                                 std::vector<int>& event_outputs) {
  TriggerNode node;
  if (ast.kind == AstNode::Kind::kBinary &&
      (ast.text == "&&" || ast.text == "||")) {
    node.kind =
        ast.text == "&&" ? TriggerNode::Kind::kAnd : TriggerNode::Kind::kOr;
    const int index = static_cast<int>(event.nodes.size());
    event.nodes.push_back(node);
    const int a = build_trigger(*ast.args[0], event, event_outputs);
    const int b = build_trigger(*ast.args[1], event, event_outputs);
    event.nodes[index].children = {a, b};
    return index;
  }
  if (ast.kind == AstNode::Kind::kUnary && ast.text == "!") {
    node.kind = TriggerNode::Kind::kNot;
    const int index = static_cast<int>(event.nodes.size());
    event.nodes.push_back(node);
    const int a = build_trigger(*ast.args[0], event, event_outputs);
    event.nodes[index].children = {a};
    return index;
  }
  if (ast.kind != AstNode::Kind::kBinary) {
    throw Error(ErrorKind::kValidation,
                "Unsupported trigger structure in event '" + event.id + "'.",
                "event", event.id);
  }
  const Op op = comparison_op(ast.text);
  auto resolver = [this](const std::string& name, bool amount) {
    return resolve(name, amount);
  };
  const int a = lower_to_graph(*ast.args[0], graph_, resolver);
  const int b = lower_to_graph(*ast.args[1], graph_, resolver);

  TriggerLeaf leaf;
  leaf.op = op;
  leaf.scheduled = false;
  leaf.root_index = -1;
  leaf.threshold_output = -1;
  auto static_only = [&](int n) {
    for (int slot : graph_.slots_used(n)) {
      if (slot <= n_y() + n_z()) return false;  // time, y or z
    }
    return true;
  };
  int threshold = -1;
  const double ka = scaled_time_factor(graph_, a);
  const double kb = scaled_time_factor(graph_, b);
  if (ka > 0 && static_only(b)) {
    threshold = ka == 1.0 ? b : graph_.binary(Op::kDiv, b, graph_.constant(ka));
  } else if (kb > 0 && static_only(a)) {
    threshold = kb == 1.0 ? a : graph_.binary(Op::kDiv, a, graph_.constant(kb));
    leaf.op = flip(op);
  }
  int g;
  if (threshold >= 0) {
    leaf.scheduled = true;
    g = graph_.binary(Op::kSub, graph_.variable(0), threshold);
    leaf.threshold_output = static_cast<int>(event_outputs.size());
    event_outputs.push_back(threshold);
  } else {
    g = graph_.binary(Op::kSub, a, b);
    leaf.root_index = 0;  // assigned after all events are built
  }
  leaf.g_output = static_cast<int>(event_outputs.size());
  event_outputs.push_back(g);
  node.kind = TriggerNode::Kind::kLeaf;
  node.leaf = static_cast<int>(leaves_.size());
  leaves_.push_back(leaf);
  event.nodes.push_back(node);
  return static_cast<int>(event.nodes.size()) - 1;
}

void CompiledModel::build_events(std::vector<int>& event_outputs) {
  const Unit time_unit = Unit::parse(spec_.time_unit);
  for (const auto& e : spec_.events) {
    CompiledEvent event;
    event.id = e.id;
    event.delay = e.delay;
    event.priority = e.priority;
    event.trigger_initial_value = e.trigger_initial_value;
    event.persistent = e.persistent;
    event.use_values_from_trigger_time = e.use_values_from_trigger_time;
    event.values_at_trigger = e.values_at_trigger;

    CheckContext context;
    context.symbols = &spec_.symbols;
    context.time_unit = time_unit;
    context.lenient = spec_.lenient;
    AstPtr ast = parse_expression(e.trigger);
    CheckedExpression trigger = check_expression(e.trigger, *ast, context);
    require_boolean(trigger, e.trigger, "the trigger of event '" + e.id + "'");
    // Root node is built first so that it has index 0.
    build_trigger(*trigger.ast, event, event_outputs);

    for (const auto& a : e.assignments) {
      EventAssignmentTarget target;
      target.concentration = false;
      const int yi = y_index_of(a.target);
      const int pi = p_index_of(a.target);
      if (yi >= 0) {
        target.kind = EventAssignmentTarget::Kind::kY;
        target.index = yi;
        target.concentration =
            y_vars_[yi].kind == "species" && !a.target_amount;
      } else if (pi >= 0) {
        target.kind = EventAssignmentTarget::Kind::kP;
        target.index = pi;
      } else {
        throw Error(ErrorKind::kValidation,
                    "Event '" + e.id + "' cannot assign '" + a.target + "'.",
                    "event", e.id);
      }
      if (target.concentration) {
        target.volume_output = static_cast<int>(event_outputs.size());
        event_outputs.push_back(
            volume_node(species_of_.at(a.target)->compartment));
      }
      target.value_output = static_cast<int>(event_outputs.size());
      event_outputs.push_back(lower(
          a.expression, a.expected, false,
          "the assignment to '" + a.target + "' in event '" + e.id + "'"));
      event.assignments.push_back(target);
    }
    compiled_events_.push_back(event);
  }
  int next_root = 0;
  for (auto& leaf : leaves_) {
    if (!leaf.scheduled) leaf.root_index = next_root++;
  }
}

// ---------------------------------------------------------------------------
// Initial values

void CompiledModel::build_initial() {
  for (const auto& c : spec_.compartments) {
    declared_slot_[c.id] = static_cast<int>(initial_inputs_.size());
    initial_inputs_.push_back(c.volume);
  }
  for (const auto& s : spec_.species) {
    declared_slot_[s.id] = static_cast<int>(initial_inputs_.size());
    initial_inputs_.push_back(s.initial);
  }
  for (const auto& s : spec_.states) {
    declared_slot_[s.id] = static_cast<int>(initial_inputs_.size());
    initial_inputs_.push_back(s.initial);
  }
  for (const auto& p : spec_.parameters) {
    declared_slot_[p.id] = static_cast<int>(initial_inputs_.size());
    initial_inputs_.push_back(p.value);
  }

  std::vector<int> outputs;
  for (const auto& v : y_vars_) {
    outputs.push_back(v.kind == "species" ? init_amount(v.id)
                                          : init_value(v.id));
  }
  for (const auto& v : z_vars_) {
    outputs.push_back(v.kind == "species" ? init_amount(v.id)
                                          : init_value(v.id));
  }
  for (const auto& id : p_ids_) outputs.push_back(init_value(id));
  init_nodes_ = outputs;
  initial_ = Tape(init_graph_, outputs,
                  std::vector<bool>(initial_inputs_.size(), false));
}

const CompiledModel::SensitivityPrograms& CompiledModel::sensitivity_programs()
    const {
  if (sens_built_) return sens_;
  const int p_first = p_slot(0);
  const int p_last = p_first + n_p() - 1;
  const std::vector<bool> statics = static_slots();
  // d f_i / d p_j
  std::vector<int> nodes;
  for (int row = 0; row < n_y(); ++row) {
    for (int slot : graph_.slots_used(rhs_nodes_[row])) {
      if (n_p() == 0 || slot < p_first || slot > p_last) continue;
      const int d = graph_.derivative(rhs_nodes_[row], slot);
      if (graph_.is_constant(d, 0.0)) continue;
      sens_.param_jac_pattern.emplace_back(row, slot - p_first);
      nodes.push_back(d);
    }
  }
  sens_.param_jac = Tape(graph_, nodes, statics);
  // d output_o / d y_i and d output_o / d p_j
  std::vector<int> ny_nodes, np_nodes;
  for (int o = 0; o < static_cast<int>(output_nodes_.size()); ++o) {
    for (int slot : graph_.slots_used(output_nodes_[o])) {
      const bool is_y = slot >= 1 && slot <= n_y();
      const bool is_p = n_p() > 0 && slot >= p_first && slot <= p_last;
      if (!is_y && !is_p) continue;
      const int d = graph_.derivative(output_nodes_[o], slot);
      if (graph_.is_constant(d, 0.0)) continue;
      if (is_y) {
        sens_.out_jac_y_pattern.emplace_back(o, slot - 1);
        ny_nodes.push_back(d);
      } else {
        sens_.out_jac_p_pattern.emplace_back(o, slot - p_first);
        np_nodes.push_back(d);
      }
    }
  }
  sens_.out_jac_y = Tape(graph_, ny_nodes, statics);
  sens_.out_jac_p = Tape(graph_, np_nodes, statics);
  // d [y0; p0] / d declared value (the algebraic part is not included: the
  // rows are y0 (n_y) then p0 (n_p), after skipping z0)
  std::vector<int> init_out;
  for (int i = 0; i < n_y(); ++i) {
    const int row = static_cast<int>(sens_.init_jac_pattern.size());
    (void)row;
    for (int slot : init_graph_.slots_used(init_nodes_[i])) {
      const int d = init_graph_.derivative(init_nodes_[i], slot);
      if (init_graph_.is_constant(d, 0.0)) continue;
      sens_.init_jac_pattern.emplace_back(i, slot);
      init_out.push_back(d);
    }
  }
  for (int j = 0; j < n_p(); ++j) {
    const int node = init_nodes_[n_y() + n_z() + j];
    for (int slot : init_graph_.slots_used(node)) {
      const int d = init_graph_.derivative(node, slot);
      if (init_graph_.is_constant(d, 0.0)) continue;
      sens_.init_jac_pattern.emplace_back(n_y() + j, slot);
      init_out.push_back(d);
    }
  }
  sens_.init_jac = Tape(init_graph_, init_out,
                        std::vector<bool>(initial_inputs_.size(), false));
  sens_built_ = true;
  return sens_;
}

int CompiledModel::init_resolve(const std::string& name, bool amount) {
  if (name == "time") return init_graph_.constant(0.0);
  if (amount) return init_amount(name);
  auto sp = species_of_.find(name);
  if (sp != species_of_.end()) {
    return init_graph_.binary(Op::kDiv, init_amount(name),
                              init_value(sp->second->compartment));
  }
  return init_value(name);
}

int CompiledModel::init_value(const std::string& id) {
  auto memo = init_memo_value_.find(id);
  if (memo != init_memo_value_.end()) return memo->second;
  int node;
  auto rule = rule_of_.find(id);
  if (rule != rule_of_.end() &&
      (rule->second->type == "initial" || rule->second->type == "assignment")) {
    node = lower_into(
        init_graph_,
        [this](const std::string& name, bool amount) {
          return init_resolve(name, amount);
        },
        spec_.symbols, Unit::parse(spec_.time_unit), rule->second->expression,
        rule->second->expected, false,
        "the " + rule->second->type + " rule for '" + rule->second->target +
            "'",
        spec_.lenient);
  } else {
    node = init_graph_.variable(declared_slot_.at(id));
  }
  init_memo_value_[id] = node;
  return node;
}

int CompiledModel::init_amount(const std::string& species) {
  auto memo = init_memo_amount_.find(species);
  if (memo != init_memo_amount_.end()) return memo->second;
  const SpeciesSpec* s = species_of_.at(species);
  int node;
  auto rule = rule_of_.find(species);
  if (rule != rule_of_.end() &&
      (rule->second->type == "initial" || rule->second->type == "assignment")) {
    node = init_value(species);  // the rule expression
    if (!rule->second->target_amount) {
      node = init_graph_.binary(Op::kMul, node, init_value(s->compartment));
    }
  } else {
    node = init_graph_.variable(declared_slot_.at(species));
    if (!s->initial_is_amount) {
      node = init_graph_.binary(Op::kMul, node, init_value(s->compartment));
    }
  }
  init_memo_amount_[species] = node;
  return node;
}

}  // namespace qspforge

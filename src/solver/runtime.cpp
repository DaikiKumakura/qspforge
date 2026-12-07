#include "solver/runtime.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

#include "errors.h"

namespace qspforge {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

bool leaf_value_from_g(Op op, double g) {
  switch (op) {
    case Op::kGt:
      return g > 0;
    case Op::kGe:
      return g >= 0;
    case Op::kLt:
      return g < 0;
    case Op::kLe:
      return g <= 0;
    default:
      return false;
  }
}

// Value just after g crosses zero in direction dir (+1 rising).
bool leaf_value_after_crossing(Op op, int dir) {
  if (op == Op::kGt || op == Op::kGe) return dir > 0;
  return dir < 0;
}

}  // namespace

std::string format_number(double x) {
  std::ostringstream os;
  os.precision(15);
  os << x;
  return os.str();
}

// ---------------------------------------------------------------------------
// Evaluator

Evaluator::Evaluator(const CompiledModel& m)
    : model(m), inputs(m.n_inputs(), 0.0) {
  rhs.bind(m.rhs());
  jac.bind(m.jacobian());
  out.bind(m.outputs());
  roots.bind(m.roots());
  events.bind(m.events_program());
  propensities.bind(m.propensities());
  propensity_jac.bind(m.propensity_jacobian());
}

void Evaluator::set_state(const double* y) {
  const int n = model.n_y() + model.n_z();
  for (int i = 0; i < n; ++i) inputs[1 + i] = y[i];
}

void Evaluator::set_p(int j, double v) {
  inputs[model.p_slot(j)] = v;
  ++version_;
}

void Evaluator::set_u(int m, double v) {
  if (inputs[model.u_slot(m)] != v) {
    inputs[model.u_slot(m)] = v;
    ++version_;
  }
}

void Evaluator::eval(Program& prog) {
  if (prog.version != version_) {
    prog.tape->evaluate_static(inputs.data(), prog.registers.data());
    prog.version = version_;
  }
  prog.tape->evaluate(inputs.data(), prog.registers.data());
}

// ---------------------------------------------------------------------------
// Initial values, outputs, doses

void compute_initial_values(const CompiledModel& m, Evaluator& ev,
                            const std::vector<double>& inputs,
                            std::vector<double>& state) {
  const Tape& init = m.initial();
  std::vector<double> regs(static_cast<std::size_t>(init.n_registers()) + 1);
  init.evaluate_static(inputs.data(), regs.data());
  init.evaluate(inputs.data(), regs.data());
  const int n = m.n_y() + m.n_z();
  state.assign(n, 0.0);
  for (int i = 0; i < n; ++i) {
    state[i] = init.output(regs.data(), i);
    if (!std::isfinite(state[i])) {
      const std::string id =
          i < m.n_y() ? m.y_vars()[i].id : m.z_vars()[i - m.n_y()].id;
      throw Error(ErrorKind::kSolver,
                  "The initial value of '" + id + "' is not finite.", "solver",
                  id);
    }
  }
  for (int j = 0; j < m.n_p(); ++j) {
    const double v = init.output(regs.data(), n + j);
    if (!std::isfinite(v)) {
      throw Error(ErrorKind::kSolver,
                  "The initial value of '" + m.p_ids()[j] + "' is not finite.",
                  "solver", m.p_ids()[j]);
    }
    ev.set_p(j, v);
  }
  for (int u = 0; u < m.n_u(); ++u) ev.set_u(u, 0.0);
}

void emit_outputs(const CompiledModel& m, Evaluator& ev, SimulationResult& r,
                  std::size_t row, double t, const std::vector<double>& s) {
  ev.set_time(t);
  ev.set_state(s.data());
  ev.eval(ev.out);
  const int n_out = static_cast<int>(m.output_names().size());
  for (int j = 0; j < n_out; ++j) {
    const double v = ev.out.output(j);
    if (!std::isfinite(v)) {
      throw Error(ErrorKind::kSolver,
                  "Output '" + m.output_names()[j] +
                      "' is not finite at time " + format_number(t) + ".",
                  "solver", m.output_names()[j]);
    }
    r.values[row * n_out + j] = v;
  }
}

bool apply_doses(const CompiledModel& m, const std::vector<DoseSpec>& doses,
                 Evaluator& ev,
                 std::vector<double>& state, double t, SimulationResult& r) {
  bool any = false;
  for (const auto& d : doses) {
    const int yi = m.y_index_of(d.target);
    if (d.time == t && !d.infusion) {
      state[yi] += d.amount;
      r.dose_log.push_back({t, d.target, "bolus", d.amount});
      any = true;
    }
    if (d.infusion && d.time == t) {
      r.dose_log.push_back({t, d.target, "infusion start", d.rate});
      any = true;
    }
    if (d.infusion && d.end_time == t) {
      r.dose_log.push_back({t, d.target, "infusion end", d.rate});
      any = true;
    }
  }
  // Infusion rates are recomputed from the active infusions (no drift).
  std::vector<double> rates(m.n_u(), 0.0);
  for (const auto& d : doses) {
    if (d.infusion && d.time <= t && t < d.end_time) {
      rates[m.infusion_slot_of_species(m.y_index_of(d.target))] += d.rate;
    }
  }
  for (int u = 0; u < m.n_u(); ++u) ev.set_u(u, rates[u]);
  if (any) r.discontinuities.push_back({t, "dose"});
  return any;
}

double next_dose_time(const std::vector<DoseSpec>& doses, double t) {
  double next = kInf;
  for (const auto& d : doses) {
    if (d.time > t) next = std::min(next, d.time);
    if (d.infusion && d.end_time > t) next = std::min(next, d.end_time);
  }
  return next;
}

// ---------------------------------------------------------------------------
// EventEngine

EventEngine::EventEngine(const CompiledModel& m, Evaluator& ev,
                         std::vector<double>& state, SimulationResult& result,
                         LeafMode mode)
    : m_(m), ev_(ev), state_(state), result_(result), mode_(mode),
      leaf_state_(m.leaves().size(), false),
      trigger_prev_(m.events().size(), false) {}

void EventEngine::evaluate_program(double t) {
  ev_.set_time(t);
  ev_.set_state(state_.data());
  ev_.eval(ev_.events);
}

// Initial leaf values (spec D-042): state leaves use the comparison as
// written; time leaves count as switched at their threshold.
void EventEngine::initialise(double t) {
  if (empty()) return;
  evaluate_program(t);
  for (std::size_t i = 0; i < m_.leaves().size(); ++i) {
    const TriggerLeaf& leaf = m_.leaves()[i];
    const double g = ev_.events.output(leaf.g_output);
    if (leaf.scheduled && g == 0.0) {
      leaf_state_[i] = leaf_value_after_crossing(leaf.op, +1);
    } else {
      leaf_state_[i] = leaf_value_from_g(leaf.op, g);
    }
  }
  for (std::size_t e = 0; e < m_.events().size(); ++e) {
    trigger_prev_[e] = m_.events()[e].trigger_initial_value;
  }
}

void EventEngine::refresh_leaves(double t) {
  evaluate_program(t);
  for (std::size_t i = 0; i < m_.leaves().size(); ++i) {
    const TriggerLeaf& leaf = m_.leaves()[i];
    const double g = ev_.events.output(leaf.g_output);
    if (mode_ == LeafMode::kDirect && !leaf.scheduled) {
      leaf_state_[i] = leaf_value_from_g(leaf.op, g);
    } else if (g != 0.0) {
      leaf_state_[i] = leaf_value_from_g(leaf.op, g);
    }
  }
}

bool EventEngine::trigger_value(const CompiledEvent& e, int node) const {
  const TriggerNode& n = e.nodes[node];
  switch (n.kind) {
    case TriggerNode::Kind::kLeaf:
      return leaf_state_[n.leaf];
    case TriggerNode::Kind::kAnd:
      return trigger_value(e, n.children[0]) && trigger_value(e, n.children[1]);
    case TriggerNode::Kind::kOr:
      return trigger_value(e, n.children[0]) || trigger_value(e, n.children[1]);
    case TriggerNode::Kind::kNot:
      return !trigger_value(e, n.children[0]);
  }
  return false;
}

std::vector<double> EventEngine::assignment_values(
    const CompiledEvent& e) const {
  std::vector<double> values;
  for (const auto& a : e.assignments) {
    double v = ev_.events.output(a.value_output);
    if (a.concentration) v *= ev_.events.output(a.volume_output);
    values.push_back(v);
  }
  return values;
}

void EventEngine::apply_assignments(const CompiledEvent& e,
                                    const std::vector<double>& values,
                                    double t) {
  for (std::size_t k = 0; k < e.assignments.size(); ++k) {
    const auto& a = e.assignments[k];
    if (!std::isfinite(values[k])) {
      throw Error(ErrorKind::kEvent,
                  "Event '" + e.id + "' assigned a non-finite value at time " +
                      format_number(t) + ".",
                  "event", e.id);
    }
    if (a.kind == EventAssignmentTarget::Kind::kY) {
      state_[a.index] = values[k];
    } else {
      ev_.set_p(a.index, values[k]);
    }
  }
}

void EventEngine::process_roots(double t, const std::vector<int>& dirs) {
  if (empty()) return;
  refresh_leaves(t);
  for (std::size_t i = 0; i < m_.leaves().size(); ++i) {
    const TriggerLeaf& leaf = m_.leaves()[i];
    if (!leaf.scheduled && dirs[leaf.root_index] != 0) {
      leaf_state_[i] = leaf_value_after_crossing(leaf.op, dirs[leaf.root_index]);
    }
  }
  run(t, false);
  state_changed_ = true;
}

void EventEngine::process_state_change(double t) {
  if (empty()) return;
  refresh_leaves(t);
  run(t, false);
}

void EventEngine::process_scheduled(double t) {
  if (empty()) return;
  refresh_leaves(t);
  for (std::size_t i = 0; i < m_.leaves().size(); ++i) {
    const TriggerLeaf& leaf = m_.leaves()[i];
    if (leaf.scheduled && ev_.events.output(leaf.g_output) == 0.0) {
      leaf_state_[i] = leaf_value_after_crossing(leaf.op, +1);
    }
  }
  run(t, true);
}

double EventEngine::next_time(double t) {
  double next = kInf;
  if (empty()) return next;
  evaluate_program(t);
  for (const auto& leaf : m_.leaves()) {
    if (!leaf.scheduled) continue;
    const double thr = ev_.events.output(leaf.threshold_output);
    if (thr > t) next = std::min(next, thr);
  }
  for (const auto& d : delayed_) {
    if (d.time > t) next = std::min(next, d.time);
  }
  return next;
}

// Event execution at time t (spec 03 §3.5.2).
void EventEngine::run(double t, bool include_scheduled) {
  const auto& events = m_.events();
  struct Pending {
    int event;
    std::vector<double> values;  // empty: compute at execution
    long order;
  };
  std::vector<Pending> pending;
  long order = 0;

  if (include_scheduled) {
    std::vector<DelayedEvent> keep;
    std::sort(delayed_.begin(), delayed_.end(),
              [](const DelayedEvent& a, const DelayedEvent& b) {
                return a.order < b.order;
              });
    for (auto& d : delayed_) {
      if (d.time == t) {
        pending.push_back({d.event, d.values, order++});
      } else {
        keep.push_back(d);
      }
    }
    delayed_ = keep;
  }

  int executed = 0;
  int round = 0;
  bool first = true;
  while (true) {
    if (!first) refresh_leaves(t);
    first = false;
    evaluate_program(t);
    for (std::size_t e = 0; e < events.size(); ++e) {
      const bool now = trigger_value(events[e], 0);
      if (now && !trigger_prev_[e]) {
        const CompiledEvent& ce = events[e];
        if (ce.delay > 0.0) {
          DelayedEvent d;
          d.time = t + ce.delay;
          d.event = static_cast<int>(e);
          if (ce.use_values_from_trigger_time) d.values = assignment_values(ce);
          d.order = delayed_order_++;
          delayed_.push_back(d);
        } else {
          // SBML models (values_at_trigger): values are fixed when the trigger
          // fires, before higher-priority events of the same instant run.
          pending.push_back({static_cast<int>(e),
                             ce.values_at_trigger
                                 ? assignment_values(ce)
                                 : std::vector<double>(),
                             order++});
        }
      }
      trigger_prev_[e] = now;
    }
    // Non-persistent events are cancelled if their trigger became false
    // before they run (also through higher-priority events of the same
    // instant).
    pending.erase(std::remove_if(pending.begin(), pending.end(),
                                 [&](const Pending& p) {
                                   const CompiledEvent& ce = events[p.event];
                                   return !ce.persistent &&
                                          !trigger_value(ce, 0);
                                 }),
                  pending.end());
    if (pending.empty()) break;

    double best = -kInf;
    for (const auto& p : pending) best = std::max(best, events[p.event].priority);
    std::vector<Pending> group, rest;
    for (auto& p : pending) {
      (events[p.event].priority == best ? group : rest).push_back(p);
    }
    pending = rest;

    std::vector<std::vector<double>> values;
    for (const auto& p : group) {
      values.push_back(p.values.empty() ? assignment_values(events[p.event])
                                        : p.values);
    }
    for (std::size_t g = 0; g < group.size(); ++g) {
      apply_assignments(events[group[g].event], values[g], t);
      result_.event_log.push_back({t, events[group[g].event].id, best, round});
    }
    executed += static_cast<int>(group.size());
    if (executed > kEventCascadeLimit) {
      throw Error(ErrorKind::kEvent,
                  "More than " + std::to_string(kEventCascadeLimit) +
                      " events were executed at time " + format_number(t) +
                      "; the events trigger each other indefinitely.",
                  "event", events[group[0].event].id,
                  "Check that event assignments do not re-trigger the same "
                  "events.");
    }
    ++round;
    state_changed_ = true;
    if (after_group) after_group(t);
  }
  if (executed > 0) result_.discontinuities.push_back({t, "event"});
}

}  // namespace qspforge

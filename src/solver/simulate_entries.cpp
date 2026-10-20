// Native entry points for model compilation and deterministic simulation.

#include <string>
#include <vector>

#include "model/compiled_model.h"
#include "model/spec.h"
#include "native.h"
#include "solver/simulator.h"
#include "solver/stochastic.h"

namespace {

using qspforge::Error;
using qspforge::ErrorKind;

cpp11::writable::doubles named_doubles(const std::vector<double>& values,
                                       const std::vector<std::string>& names) {
  cpp11::writable::doubles out(static_cast<R_xlen_t>(values.size()));
  cpp11::writable::strings nm(static_cast<R_xlen_t>(names.size()));
  for (std::size_t i = 0; i < values.size(); ++i) {
    out[static_cast<R_xlen_t>(i)] = values[i];
    nm[static_cast<R_xlen_t>(i)] = names[i];
  }
  out.names() = nm;
  return out;
}

SEXP result_to_sexp(const qspforge::SimulationResult& res);

}  // namespace

extern "C" {

// Evaluates initial values and the right-hand side at time `time` and state
// `state` (y then z); state = NULL uses the initial values. For tests of the
// compiled equations.
SEXP qspforge_model_rhs_(SEXP spec_, SEXP time_, SEXP state_,
                         SEXP optimize_) {
  return qspforge::guard([&]() -> SEXP {
    using namespace cpp11::literals;
    const qspforge::ModelSpec spec = qspforge::model_spec_from_r(spec_);
    const qspforge::CompiledModel model(spec, cpp11::as_cpp<bool>(optimize_));
    const int n = model.n_y() + model.n_z();

    const qspforge::Tape& init = model.initial();
    std::vector<double> init_regs(
        static_cast<std::size_t>(init.n_registers()) + 1);
    init.evaluate_static(model.initial_inputs().data(), init_regs.data());
    init.evaluate(model.initial_inputs().data(), init_regs.data());

    std::vector<double> inputs(model.n_inputs(), 0.0);
    inputs[0] = cpp11::as_cpp<double>(time_);
    std::vector<double> initial_state(n);
    for (int i = 0; i < n; ++i) initial_state[i] = init.output(init_regs.data(), i);
    for (int j = 0; j < model.n_p(); ++j) {
      inputs[model.p_slot(j)] = init.output(init_regs.data(), n + j);
    }
    if (state_ == R_NilValue) {
      for (int i = 0; i < n; ++i) inputs[1 + i] = initial_state[i];
    } else {
      cpp11::doubles state(state_);
      if (state.size() != n) {
        throw Error(ErrorKind::kGeneric, "state has the wrong length.");
      }
      for (int i = 0; i < n; ++i) inputs[1 + i] = state[i];
    }

    const qspforge::Tape& rhs = model.rhs();
    std::vector<double> regs(static_cast<std::size_t>(rhs.n_registers()) + 1);
    rhs.evaluate_static(inputs.data(), regs.data());
    rhs.evaluate(inputs.data(), regs.data());
    std::vector<double> f(n);
    for (int i = 0; i < n; ++i) f[i] = rhs.output(regs.data(), i);

    std::vector<std::string> names;
    for (const auto& v : model.y_vars()) names.push_back(v.id);
    for (const auto& v : model.z_vars()) names.push_back(v.id);
    std::vector<double> p(model.n_p());
    for (int j = 0; j < model.n_p(); ++j) p[j] = inputs[model.p_slot(j)];

    // Jacobian as a dense matrix (row-major list of triplets).
    const qspforge::Tape& jac = model.jacobian();
    std::vector<double> jregs(static_cast<std::size_t>(jac.n_registers()) + 1);
    jac.evaluate_static(inputs.data(), jregs.data());
    jac.evaluate(inputs.data(), jregs.data());
    cpp11::writable::integers jrow, jcol;
    cpp11::writable::doubles jval;
    const auto& pattern = model.jacobian_pattern();
    for (std::size_t k = 0; k < pattern.size(); ++k) {
      jrow.push_back(pattern[k].first + 1);
      jcol.push_back(pattern[k].second + 1);
      jval.push_back(jac.output(jregs.data(), static_cast<int>(k)));
    }

    return cpp11::writable::list(
        {"initial"_nm = named_doubles(initial_state, names),
         "rhs"_nm = named_doubles(f, names),
         "parameters"_nm = named_doubles(p, model.p_ids()),
         "jacobian"_nm = cpp11::writable::list(
             {"row"_nm = jrow, "col"_nm = jcol, "value"_nm = jval}),
         "n_y"_nm = cpp11::as_sexp(model.n_y()),
         "n_z"_nm = cpp11::as_sexp(model.n_z()),
         "n_roots"_nm = cpp11::as_sexp(model.n_roots()),
         "graph_size"_nm = cpp11::as_sexp(model.graph_size())});
  });
}

// options: list(solver, rtol, atol, times, optimize)
SEXP qspforge_simulate_(SEXP spec_, SEXP options_) {
  return qspforge::guard([&]() -> SEXP {
    using namespace cpp11::literals;
    const qspforge::ModelSpec spec = qspforge::model_spec_from_r(spec_);
    cpp11::list options(options_);
    const qspforge::CompiledModel model(
        spec, cpp11::as_cpp<bool>(options["optimize"]));
    qspforge::SimulationOptions opt;
    opt.solver = cpp11::as_cpp<std::string>(options["solver"]);
    opt.rtol = cpp11::as_cpp<double>(options["rtol"]);
    opt.atol = cpp11::as_cpp<double>(options["atol"]);
    cpp11::doubles times(options["times"]);
    for (R_xlen_t i = 0; i < times.size(); ++i) opt.times.push_back(times[i]);

    return result_to_sexp(qspforge::simulate_model(model, spec, opt));
  });
}

// options: list(method, seed, subject, times, optimize)
SEXP qspforge_simulate_stochastic_(SEXP spec_, SEXP options_) {
  return qspforge::guard([&]() -> SEXP {
    const qspforge::ModelSpec spec = qspforge::model_spec_from_r(spec_);
    cpp11::list options(options_);
    const qspforge::CompiledModel model(
        spec, cpp11::as_cpp<bool>(options["optimize"]));
    qspforge::StochasticOptions opt;
    opt.method = cpp11::as_cpp<std::string>(options["method"]);
    opt.seed = static_cast<std::uint32_t>(cpp11::as_cpp<double>(options["seed"]));
    opt.subject =
        static_cast<std::uint32_t>(cpp11::as_cpp<double>(options["subject"]));
    cpp11::doubles times(options["times"]);
    for (R_xlen_t i = 0; i < times.size(); ++i) opt.times.push_back(times[i]);
    return result_to_sexp(qspforge::simulate_stochastic(model, spec, opt));
  });
}

}  // extern "C"

namespace {
SEXP result_to_sexp(const qspforge::SimulationResult& res) {
    using namespace cpp11::literals;
    const R_xlen_t n_t = static_cast<R_xlen_t>(res.times.size());
    const R_xlen_t n_o = static_cast<R_xlen_t>(res.output_names.size());
    cpp11::writable::doubles_matrix<> values(n_t, n_o);
    for (R_xlen_t i = 0; i < n_t; ++i) {
      for (R_xlen_t j = 0; j < n_o; ++j) {
        values(i, j) = res.values[static_cast<std::size_t>(i * n_o + j)];
      }
    }

    cpp11::writable::strings corr_id;
    cpp11::writable::doubles corr_count, corr_first, corr_min;
    for (const auto& c : res.corrections) {
      corr_id.push_back(c.id);
      corr_count.push_back(static_cast<double>(c.count));
      corr_first.push_back(c.first_time);
      corr_min.push_back(c.min_value);
    }
    cpp11::writable::doubles ev_time, ev_priority;
    cpp11::writable::strings ev_id;
    cpp11::writable::integers ev_round;
    for (const auto& e : res.event_log) {
      ev_time.push_back(e.time);
      ev_id.push_back(e.event);
      ev_priority.push_back(e.priority);
      ev_round.push_back(e.round);
    }
    cpp11::writable::doubles dl_time, dl_amount;
    cpp11::writable::strings dl_target, dl_type;
    for (const auto& d : res.dose_log) {
      dl_time.push_back(d.time);
      dl_target.push_back(d.target);
      dl_type.push_back(d.type);
      dl_amount.push_back(d.amount);
    }
    cpp11::writable::doubles sk_time;
    cpp11::writable::strings sk_target;
    for (const auto& d : res.skipped_doses) {
      sk_time.push_back(d.time);
      sk_target.push_back(d.target);
    }
    cpp11::writable::doubles dc_time;
    cpp11::writable::strings dc_cause;
    for (const auto& d : res.discontinuities) {
      dc_time.push_back(d.time);
      dc_cause.push_back(d.cause);
    }

    const auto& s = res.stats;
    return cpp11::writable::list(
        {"values"_nm = values,
         "outputs"_nm = cpp11::as_sexp(res.output_names),
         "solver"_nm = cpp11::as_sexp(res.solver.c_str()),
         "stats"_nm = cpp11::writable::list(
             {"steps"_nm = cpp11::as_sexp(static_cast<double>(s.steps)),
              "rhs_evals"_nm = cpp11::as_sexp(static_cast<double>(s.rhs_evals)),
              "jac_evals"_nm = cpp11::as_sexp(static_cast<double>(s.jac_evals)),
              "lin_setups"_nm =
                  cpp11::as_sexp(static_cast<double>(s.lin_setups)),
              "err_test_fails"_nm =
                  cpp11::as_sexp(static_cast<double>(s.err_test_fails)),
              "nonlin_iters"_nm =
                  cpp11::as_sexp(static_cast<double>(s.nonlin_iters)),
              "nonlin_conv_fails"_nm =
                  cpp11::as_sexp(static_cast<double>(s.nonlin_conv_fails)),
              "root_evals"_nm =
                  cpp11::as_sexp(static_cast<double>(s.root_evals))}),
         "corrections"_nm = cpp11::writable::list(
             {"component_id"_nm = corr_id, "count"_nm = corr_count,
              "first_time"_nm = corr_first, "min_value"_nm = corr_min}),
         "event_log"_nm = cpp11::writable::list(
             {"time"_nm = ev_time, "event_id"_nm = ev_id,
              "priority"_nm = ev_priority, "round"_nm = ev_round}),
         "dose_log"_nm = cpp11::writable::list(
             {"time"_nm = dl_time, "target"_nm = dl_target,
              "type"_nm = dl_type, "amount"_nm = dl_amount}),
         "skipped_doses"_nm = cpp11::writable::list(
             {"time"_nm = sk_time, "target"_nm = sk_target}),
         "discontinuities"_nm = cpp11::writable::list(
             {"time"_nm = dc_time, "cause"_nm = dc_cause}),
         "initial_values"_nm =
             named_doubles(res.initial_values, res.initial_names),
         "parameter_values"_nm =
             named_doubles(res.parameter_values, res.parameter_names),
         "stochastic"_nm = cpp11::writable::list(
             {"reactions"_nm = cpp11::as_sexp(
                  static_cast<double>(res.stochastic.reactions)),
              "ssa_steps"_nm = cpp11::as_sexp(
                  static_cast<double>(res.stochastic.ssa_steps)),
              "leaps"_nm =
                  cpp11::as_sexp(static_cast<double>(res.stochastic.leaps)),
              "rejected_leaps"_nm = cpp11::as_sexp(
                  static_cast<double>(res.stochastic.rejected_leaps)),
              "random_draws"_nm =
                  cpp11::as_sexp(res.stochastic.random_draws)})});
}
}  // namespace

extern "C" {

// Test hook: n Poisson variates with the given mean from the stochastic
// stream (seed, subject).
SEXP qspforge_poisson_(SEXP seed_, SEXP subject_, SEXP mean_, SEXP n_) {
  return qspforge::guard([&]() -> SEXP {
    qspforge::RandomStream rng(
        static_cast<std::uint32_t>(cpp11::as_cpp<double>(seed_)),
        static_cast<std::uint32_t>(cpp11::as_cpp<double>(subject_)));
    const double mean = cpp11::as_cpp<double>(mean_);
    const R_xlen_t n = static_cast<R_xlen_t>(cpp11::as_cpp<double>(n_));
    cpp11::writable::doubles out(n);
    for (R_xlen_t i = 0; i < n; ++i) out[i] = rng.poisson(mean);
    return out;
  });
}

}  // extern "C"

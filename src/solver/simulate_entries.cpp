// Native entry points for model compilation and deterministic simulation.

#include <algorithm>
#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "model/compiled_model.h"
#include "model/spec.h"
#include "native.h"
#include "solver/sensitivity.h"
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

    const qspforge::RunInputs run{model.initial_inputs(), spec.doses};
    return result_to_sexp(qspforge::simulate_model(model, run, opt));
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
    const qspforge::RunInputs run{model.initial_inputs(), spec.doses};
    return result_to_sexp(qspforge::simulate_stochastic(model, run, opt));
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

// ---------------------------------------------------------------------------
// Compile once, run many (spec 06 §6.2).

namespace {

struct ModelHandle {
  std::unique_ptr<qspforge::CompiledModel> model;
};

using HandlePtr = cpp11::external_pointer<ModelHandle>;

qspforge::RunInputs run_inputs(const qspforge::CompiledModel& m, SEXP run_) {
  cpp11::list run(run_);
  qspforge::RunInputs out;
  out.initial_inputs = m.initial_inputs();
  SEXP overrides = run["overrides"];
  if (overrides != R_NilValue) {
    cpp11::doubles values(overrides);
    cpp11::strings names(values.attr("names"));
    for (R_xlen_t i = 0; i < values.size(); ++i) {
      const std::string id(names[i]);
      const int slot = m.declared_slot(id);
      if (slot < 0) {
        throw qspforge::Error(qspforge::ErrorKind::kValidation,
                              "Unknown value '" + id + "' in the run inputs.",
                              "model", id);
      }
      out.initial_inputs[slot] = values[i];
    }
  }
  out.doses = qspforge::doses_from_r(run["doses"]);
  return out;
}

struct RunOptions {
  bool stochastic = false;
  qspforge::SimulationOptions ode;
  qspforge::StochasticOptions sto;
};

RunOptions run_options(SEXP options_) {
  cpp11::list options(options_);
  RunOptions out;
  out.stochastic = cpp11::as_cpp<bool>(options["stochastic"]);
  cpp11::doubles times(options["times"]);
  std::vector<double> t(times.begin(), times.end());
  if (out.stochastic) {
    out.sto.method = cpp11::as_cpp<std::string>(options["method"]);
    out.sto.seed =
        static_cast<std::uint32_t>(cpp11::as_cpp<double>(options["seed"]));
    out.sto.subject = 1;
    out.sto.times = t;
  } else {
    out.ode.solver = cpp11::as_cpp<std::string>(options["solver"]);
    out.ode.rtol = cpp11::as_cpp<double>(options["rtol"]);
    out.ode.atol = cpp11::as_cpp<double>(options["atol"]);
    out.ode.times = t;
  }
  return out;
}

qspforge::SimulationResult run_one(const qspforge::CompiledModel& model,
                                   const qspforge::RunInputs& run,
                                   RunOptions options, unsigned subject) {
  if (options.stochastic) {
    options.sto.subject = subject;
    return qspforge::simulate_stochastic(model, run, options.sto);
  }
  return qspforge::simulate_model(model, run, options.ode);
}

}  // namespace

extern "C" {

// Compiles a model description once; the result is an external pointer.
SEXP qspforge_compile_(SEXP spec_, SEXP optimize_) {
  return qspforge::guard([&]() -> SEXP {
    const qspforge::ModelSpec spec = qspforge::model_spec_from_r(spec_);
    auto handle = std::make_unique<ModelHandle>();
    handle->model = std::make_unique<qspforge::CompiledModel>(
        spec, cpp11::as_cpp<bool>(optimize_));
    return HandlePtr(handle.release());
  });
}

// One run on a compiled model. run: list(overrides, doses); options: see
// run_options().
SEXP qspforge_run_(SEXP handle_, SEXP run_, SEXP options_) {
  return qspforge::guard([&]() -> SEXP {
    HandlePtr handle(handle_);
    const qspforge::RunInputs run = run_inputs(*handle->model, run_);
    return result_to_sexp(run_one(*handle->model, run, run_options(options_), 1));
  });
}

// Local sensitivities of the outputs with respect to declared parameter
// values (spec 04 §4.3). `theta` is a character vector of parameter IDs; the
// result holds values [time, output] and sens [time, output, parameter].
SEXP qspforge_sensitivity_(SEXP handle_, SEXP run_, SEXP options_,
                           SEXP theta_) {
  return qspforge::guard([&]() -> SEXP {
    using namespace cpp11::literals;
    HandlePtr handle(handle_);
    const qspforge::CompiledModel& model = *handle->model;
    const qspforge::RunInputs run = run_inputs(model, run_);
    const RunOptions options = run_options(options_);
    if (options.stochastic) {
      throw qspforge::Error(qspforge::ErrorKind::kValidation,
                            "Sensitivity analysis needs a deterministic solver.");
    }
    cpp11::strings theta(theta_);
    std::vector<int> slots;
    std::vector<std::string> names;
    for (R_xlen_t k = 0; k < theta.size(); ++k) {
      const std::string id(theta[k]);
      const int slot = model.declared_slot(id);
      if (slot < 0) {
        throw qspforge::Error(qspforge::ErrorKind::kValidation,
                              "Unknown parameter '" + id + "'.", "model", id);
      }
      slots.push_back(slot);
      names.push_back(id);
    }
    const qspforge::SensitivityResult res =
        qspforge::sensitivity_model(model, run, options.ode, slots, names);
    const R_xlen_t n_t = static_cast<R_xlen_t>(res.times.size());
    const R_xlen_t n_o = static_cast<R_xlen_t>(res.output_names.size());
    const R_xlen_t K = static_cast<R_xlen_t>(names.size());
    cpp11::writable::doubles_matrix<> values(n_t, n_o);
    for (R_xlen_t i = 0; i < n_t; ++i) {
      for (R_xlen_t j = 0; j < n_o; ++j) values(i, j) = res.values[i * n_o + j];
    }
    cpp11::writable::doubles sens(n_t * n_o * K);
    for (R_xlen_t i = 0; i < n_t; ++i) {
      for (R_xlen_t j = 0; j < n_o; ++j) {
        for (R_xlen_t k = 0; k < K; ++k) {
          sens[i + n_t * (j + n_o * k)] = res.sens[(i * n_o + j) * K + k];
        }
      }
    }
    cpp11::writable::integers dims({static_cast<int>(n_t), static_cast<int>(n_o),
                                    static_cast<int>(K)});
    sens.attr("dim") = dims;
    cpp11::writable::strings out_names;
    for (const auto& nm : res.output_names) out_names.push_back(nm);
    return cpp11::writable::list(
        {"values"_nm = values, "sens"_nm = sens, "outputs"_nm = out_names,
         "steps"_nm = static_cast<int>(res.stats.steps),
         "rhs_evals"_nm = static_cast<int>(res.stats.rhs_evals)});
  });
}

// Many runs that differ in declared values only (a population): values are
// returned as an array [time, output, subject]. overrides is a numeric
// matrix (subjects x values) with column names; run$doses is shared. Runs
// are distributed over `cores` threads; the result does not depend on the
// number of threads (each run is independent and seeded by its index).
SEXP qspforge_run_many_(SEXP handle_, SEXP run_, SEXP overrides_,
                        SEXP options_, SEXP cores_) {
  return qspforge::guard([&]() -> SEXP {
    using namespace cpp11::literals;
    HandlePtr handle(handle_);
    const qspforge::CompiledModel& model = *handle->model;
    const qspforge::RunInputs base = run_inputs(model, run_);
    const RunOptions options = run_options(options_);

    cpp11::doubles_matrix<> overrides(overrides_);
    const R_xlen_t n = overrides.nrow();
    std::vector<int> slots;
    if (overrides.ncol() > 0) {
      SEXP dimnames = Rf_getAttrib(overrides_, R_DimNamesSymbol);
      if (dimnames == R_NilValue || VECTOR_ELT(dimnames, 1) == R_NilValue) {
        throw qspforge::Error(qspforge::ErrorKind::kGeneric,
                              "The population matrix needs column names.");
      }
      cpp11::strings names(VECTOR_ELT(dimnames, 1));
      for (R_xlen_t j = 0; j < overrides.ncol(); ++j) {
        const int slot = model.declared_slot(std::string(names[j]));
        if (slot < 0) {
          throw qspforge::Error(
              qspforge::ErrorKind::kValidation,
              "Unknown value '" + std::string(names[j]) + "' in the population.",
              "model", std::string(names[j]));
        }
        slots.push_back(slot);
      }
    }
    // Subject IDs select the random stream of stochastic runs; by default
    // the row number (1-based).
    std::vector<unsigned> subjects(static_cast<std::size_t>(n));
    for (R_xlen_t i = 0; i < n; ++i) {
      subjects[static_cast<std::size_t>(i)] = static_cast<unsigned>(i + 1);
    }
    {
      cpp11::list opts(options_);
      cpp11::strings opt_names(opts.names());
      for (R_xlen_t k = 0; k < opts.size(); ++k) {
        if (std::string(opt_names[k]) != "subjects") continue;
        cpp11::integers ids(opts[k]);
        if (ids.size() != n) {
          throw qspforge::Error(qspforge::ErrorKind::kGeneric,
                                "One subject ID per run is needed.");
        }
        for (R_xlen_t i = 0; i < n; ++i) {
          if (ids[i] < 1) {
            throw qspforge::Error(qspforge::ErrorKind::kGeneric,
                                  "Subject IDs must be positive.");
          }
          subjects[static_cast<std::size_t>(i)] = static_cast<unsigned>(ids[i]);
        }
      }
    }
    const std::size_t n_t = options.stochastic ? options.sto.times.size()
                                               : options.ode.times.size();
    const std::size_t n_o = model.output_names().size();
    std::vector<double> values(n_t * n_o * static_cast<std::size_t>(n), 0.0);
    std::vector<std::string> failure(static_cast<std::size_t>(n));

    std::atomic<R_xlen_t> next(0);
    auto worker = [&]() {
      while (true) {
        const R_xlen_t i = next.fetch_add(1);
        if (i >= n) break;
        try {
          qspforge::RunInputs run = base;
          for (std::size_t j = 0; j < slots.size(); ++j) {
            run.initial_inputs[slots[j]] = overrides(i, j);
          }
          const qspforge::SimulationResult res =
              run_one(model, run, options, subjects[static_cast<std::size_t>(i)]);
          std::copy(res.values.begin(), res.values.end(),
                    values.begin() +
                        static_cast<std::ptrdiff_t>(n_t * n_o *
                                                    static_cast<std::size_t>(i)));
        } catch (const std::exception& e) {
          failure[static_cast<std::size_t>(i)] = e.what();
        }
      }
    };
    const int cores = std::max(
        1, std::min<int>(cpp11::as_cpp<int>(cores_), static_cast<int>(n)));
    if (cores == 1) {
      worker();
    } else {
      std::vector<std::thread> pool;
      for (int c = 0; c < cores; ++c) pool.emplace_back(worker);
      for (auto& th : pool) th.join();
    }

    // values are stored subject-major with time fastest then output:
    // index = ((i * n_o) + o) * n_t + t after the transpose below.
    cpp11::writable::doubles out(static_cast<R_xlen_t>(values.size()));
    for (R_xlen_t i = 0; i < n; ++i) {
      for (std::size_t t = 0; t < n_t; ++t) {
        for (std::size_t o = 0; o < n_o; ++o) {
          out[static_cast<R_xlen_t>((static_cast<std::size_t>(i) * n_o + o) * n_t + t)] =
              values[(static_cast<std::size_t>(i) * n_t + t) * n_o + o];
        }
      }
    }
    cpp11::writable::strings fail_msg;
    cpp11::writable::integers fail_idx;
    for (R_xlen_t i = 0; i < n; ++i) {
      if (!failure[static_cast<std::size_t>(i)].empty()) {
        fail_idx.push_back(static_cast<int>(i + 1));
        fail_msg.push_back(failure[static_cast<std::size_t>(i)]);
      }
    }
    cpp11::writable::integers dims(
        {static_cast<int>(n_t), static_cast<int>(n_o), static_cast<int>(n)});
    out.attr("dim") = dims;
    return cpp11::writable::list({"values"_nm = out, "failed"_nm = fail_idx,
                                  "messages"_nm = fail_msg});
  });
}

}  // extern "C"

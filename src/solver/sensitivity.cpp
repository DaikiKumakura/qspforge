#include "solver/sensitivity.h"

#include <cvodes/cvodes.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>

#include "errors.h"
#include "solver/runtime.h"

namespace qspforge {

namespace {

struct Data {
  Evaluator* ev = nullptr;
  const CompiledModel::SensitivityPrograms* sp = nullptr;
  Program param_jac;
  int n = 0;   // differential variables
  int np = 0;  // parameter slots
  int K = 0;   // parameters of interest
  std::vector<double> dp0;  // np x K, column-major: dp0[j + np * k]
  std::vector<double> J;    // n x n, column-major
  std::vector<double> G;    // n x np, column-major
  bool nonfinite = false;
  double nonfinite_time = 0.0;
  std::string sundials_message;
};

void refresh_static(Data& d) {
  const Evaluator& ev = *d.ev;
  d.param_jac.tape->evaluate_static(ev.inputs.data(), d.param_jac.registers.data());
}

// Evaluates f, the Jacobian J and the parameter Jacobian G at (t, y).
bool evaluate_all(Data& d, double t, const double* y) {
  Evaluator& ev = *d.ev;
  ev.set_time(t);
  ev.set_state(y);
  ev.eval(ev.rhs);
  ev.eval(ev.jac);
  d.param_jac.tape->evaluate(ev.inputs.data(), d.param_jac.registers.data());
  std::fill(d.J.begin(), d.J.end(), 0.0);
  const auto& pat = ev.model.jacobian_pattern();
  for (std::size_t k = 0; k < pat.size(); ++k) {
    const double v = ev.jac.output(static_cast<int>(k));
    if (!std::isfinite(v)) return false;
    d.J[static_cast<std::size_t>(pat[k].first) +
        static_cast<std::size_t>(d.n) * static_cast<std::size_t>(pat[k].second)] = v;
  }
  std::fill(d.G.begin(), d.G.end(), 0.0);
  const auto& gp = d.sp->param_jac_pattern;
  for (std::size_t k = 0; k < gp.size(); ++k) {
    const double v = d.param_jac.output(static_cast<int>(k));
    if (!std::isfinite(v)) return false;
    d.G[static_cast<std::size_t>(gp[k].first) +
        static_cast<std::size_t>(d.n) * static_cast<std::size_t>(gp[k].second)] = v;
  }
  return true;
}

int sens_rhs(sunrealtype t, N_Vector x, N_Vector xdot, void* user) {
  auto* d = static_cast<Data*>(user);
  if (!evaluate_all(*d, t, NV_DATA_S(x))) {
    d->nonfinite = true;
    d->nonfinite_time = t;
    return 1;
  }
  const int n = d->n;
  const double* xs = NV_DATA_S(x);
  double* out = NV_DATA_S(xdot);
  for (int i = 0; i < n; ++i) {
    const double f = d->ev->rhs.output(i);
    if (!std::isfinite(f)) {
      d->nonfinite = true;
      d->nonfinite_time = t;
      return 1;
    }
    out[i] = f;
  }
  for (int k = 0; k < d->K; ++k) {
    const double* S = xs + n + static_cast<std::size_t>(n) * k;
    double* Sd = out + n + static_cast<std::size_t>(n) * k;
    for (int i = 0; i < n; ++i) {
      double v = 0.0;
      for (int c = 0; c < n; ++c) v += d->J[i + static_cast<std::size_t>(n) * c] * S[c];
      for (int j = 0; j < d->np; ++j) {
        v += d->G[i + static_cast<std::size_t>(n) * j] *
             d->dp0[j + static_cast<std::size_t>(d->np) * k];
      }
      Sd[i] = v;
    }
  }
  return 0;
}

// Block-diagonal approximation of the Jacobian: J for y and for every
// sensitivity column. The coupling terms are left out; the Newton iteration
// only needs an approximate matrix.
int sens_jac(sunrealtype t, N_Vector x, N_Vector, SUNMatrix Jm, void* user,
             N_Vector, N_Vector, N_Vector) {
  auto* d = static_cast<Data*>(user);
  if (!evaluate_all(*d, t, NV_DATA_S(x))) {
    d->nonfinite = true;
    d->nonfinite_time = t;
    return 1;
  }
  SUNMatZero(Jm);
  const int n = d->n;
  for (int b = 0; b <= d->K; ++b) {
    for (int c = 0; c < n; ++c) {
      for (int r = 0; r < n; ++r) {
        const double v = d->J[r + static_cast<std::size_t>(n) * c];
        if (v != 0.0) SM_ELEMENT_D(Jm, b * n + r, b * n + c) = v;
      }
    }
  }
  return 0;
}

void error_handler(int, const char* func, const char*, const char* msg,
                   SUNErrCode, void* user_data, SUNContext) {
  auto* d = static_cast<Data*>(user_data);
  d->sundials_message = std::string(func ? func : "") + ": " +
                        std::string(msg ? msg : "");
}

struct Deleters {
  struct Vec { void operator()(_generic_N_Vector* v) const { N_VDestroy(v); } };
  struct Mat { void operator()(_generic_SUNMatrix* m) const { SUNMatDestroy(m); } };
  struct Lin { void operator()(_generic_SUNLinearSolver* l) const { SUNLinSolFree(l); } };
};

[[noreturn]] void fail(Data& d, const std::string& what, int flag, double t) {
  std::string message;
  if (d.nonfinite) {
    message = "The model produced a non-finite value (NaN or Inf) while "
              "computing sensitivities at time " +
              format_number(d.nonfinite_time) + ".";
  } else {
    message = "The solver failed while computing sensitivities at time " +
              format_number(t) + " (" + what + ", flag " +
              std::to_string(flag) + ")";
    if (!d.sundials_message.empty()) message += ": " + d.sundials_message;
    message += ".";
  }
  throw Error(ErrorKind::kSolver, message, "solver", "");
}

}  // namespace

SensitivityResult sensitivity_model(const CompiledModel& m, const RunInputs& run,
                                    const SimulationOptions& opt,
                                    const std::vector<int>& theta_slots,
                                    const std::vector<std::string>& names) {
  if (m.is_dae()) {
    throw Error(ErrorKind::kValidation,
                "Sensitivity analysis is not available for models with "
                "algebraic rules.",
                "solver", "");
  }
  if (!m.events().empty()) {
    throw Error(ErrorKind::kValidation,
                "Sensitivity analysis is not available for models with "
                "events: the dependence of event times on the parameters is "
                "not implemented.",
                "solver", "");
  }
  if (opt.solver != "cvode_bdf" && opt.solver != "cvode_adams") {
    throw Error(ErrorKind::kValidation,
                "Sensitivity analysis uses the CVODE solvers.", "solver",
                opt.solver);
  }
  const auto& sp = m.sensitivity_programs();
  const int n = m.n_y();
  const int np = m.n_p();
  const int K = static_cast<int>(theta_slots.size());
  const int n_out = static_cast<int>(m.output_names().size());
  std::map<int, int> theta_index;
  for (int k = 0; k < K; ++k) theta_index[theta_slots[k]] = k;

  Evaluator ev(m);
  std::vector<double> state;
  compute_initial_values(m, ev, run.initial_inputs, state);

  Data d;
  d.ev = &ev;
  d.sp = &sp;
  d.n = n;
  d.np = np;
  d.K = K;
  d.param_jac.bind(sp.param_jac);
  d.J.assign(static_cast<std::size_t>(n) * n, 0.0);
  d.G.assign(static_cast<std::size_t>(n) * std::max(np, 1), 0.0);
  d.dp0.assign(static_cast<std::size_t>(std::max(np, 1)) * std::max(K, 1), 0.0);

  // Derivatives of the initial values with respect to the declared values.
  std::vector<double> S0(static_cast<std::size_t>(n) * std::max(K, 1), 0.0);
  {
    std::vector<double> regs(static_cast<std::size_t>(sp.init_jac.n_registers()) + 1);
    sp.init_jac.evaluate_static(run.initial_inputs.data(), regs.data());
    sp.init_jac.evaluate(run.initial_inputs.data(), regs.data());
    for (std::size_t q = 0; q < sp.init_jac_pattern.size(); ++q) {
      auto it = theta_index.find(sp.init_jac_pattern[q].second);
      if (it == theta_index.end()) continue;
      const double v = sp.init_jac.output(regs.data(), static_cast<int>(q));
      const int row = sp.init_jac_pattern[q].first;
      if (row < n) {
        S0[static_cast<std::size_t>(row) + static_cast<std::size_t>(n) * it->second] = v;
      } else {
        d.dp0[static_cast<std::size_t>(row - n) +
              static_cast<std::size_t>(np) * it->second] = v;
      }
    }
  }
  refresh_static(d);

  Program oy, op;
  oy.bind(sp.out_jac_y);
  op.bind(sp.out_jac_p);
  SensitivityResult res;
  res.times = opt.times;
  res.output_names = m.output_names();
  res.parameter_names = names;
  res.solver = opt.solver;
  res.values.assign(opt.times.size() * n_out, 0.0);
  res.sens.assign(opt.times.size() * n_out * std::max(K, 1), 0.0);

  SUNContext ctx = nullptr;
  if (SUNContext_Create(SUN_COMM_NULL, &ctx) != 0) {
    throw Error(ErrorKind::kSolver, "Failed to create SUNDIALS context.");
  }
  struct CtxGuard {
    SUNContext* c;
    ~CtxGuard() { SUNContext_Free(c); }
  } guard{&ctx};
  SUNContext_ClearErrHandlers(ctx);
  SUNContext_PushErrHandler(ctx, error_handler, &d);

  if (n == 0) {
    throw Error(ErrorKind::kSolver,
                "Local sensitivity needs at least one ODE state; this model "
                "has none.",
                "solver", "");
  }
  const sunindextype N = static_cast<sunindextype>(n) * (K + 1);
  std::unique_ptr<_generic_N_Vector, Deleters::Vec> x(N_VNew_Serial(N, ctx));
  if (!x) throw Error(ErrorKind::kSolver, "N_VNew_Serial failed.");
  double* xd = NV_DATA_S(x.get());
  std::fill(xd, xd + N, 0.0);
  std::copy(state.begin(), state.begin() + n, xd);
  for (int k = 0; k < K; ++k) {
    for (int i = 0; i < n; ++i) {
      xd[n + static_cast<std::size_t>(n) * k + i] =
          S0[static_cast<std::size_t>(i) + static_cast<std::size_t>(n) * k];
    }
  }

  void* mem = CVodeCreate(opt.solver == "cvode_bdf" ? CV_BDF : CV_ADAMS, ctx);
  if (mem == nullptr) throw Error(ErrorKind::kSolver, "CVodeCreate failed.");
  struct MemGuard {
    void** m;
    ~MemGuard() { CVodeFree(m); }
  } mguard{&mem};
  std::unique_ptr<_generic_SUNMatrix, Deleters::Mat> A(SUNDenseMatrix(N, N, ctx));
  std::unique_ptr<_generic_SUNLinearSolver, Deleters::Lin> LS(
      SUNLinSol_Dense(x.get(), A.get(), ctx));
  if (!A || !LS) throw Error(ErrorKind::kSolver, "Dense solver setup failed.");
  auto check = [&](int flag, const char* what, double t) {
    if (flag < 0) fail(d, what, flag, t);
  };
  double t = 0.0;
  check(CVodeInit(mem, sens_rhs, t, x.get()), "CVodeInit", t);
  check(CVodeSStolerances(mem, opt.rtol, opt.atol), "CVodeSStolerances", t);
  check(CVodeSetUserData(mem, &d), "CVodeSetUserData", t);
  check(CVodeSetMaxNumSteps(mem, kMaxStepsPerOutput), "CVodeSetMaxNumSteps", t);
  check(CVodeSetLinearSolver(mem, LS.get(), A.get()), "CVodeSetLinearSolver", t);
  check(CVodeSetJacFn(mem, sens_jac), "CVodeSetJacFn", t);

  SimulationResult scratch;  // dose log is not used here
  std::vector<double> y(state.begin(), state.begin() + n);
  auto apply_at = [&](double time) {
    std::copy(xd, xd + n, y.begin());
    std::vector<double> full(y);
    apply_doses(m, run.doses, ev, full, time, scratch);
    std::copy(full.begin(), full.begin() + n, xd);
    refresh_static(d);
    check(CVodeReInit(mem, time, x.get()), "CVodeReInit", time);
  };

  auto emit = [&](std::size_t row, double time) {
    ev.set_time(time);
    ev.set_state(xd);
    ev.eval(ev.out);
    oy.tape->evaluate_static(ev.inputs.data(), oy.registers.data());
    oy.tape->evaluate(ev.inputs.data(), oy.registers.data());
    op.tape->evaluate_static(ev.inputs.data(), op.registers.data());
    op.tape->evaluate(ev.inputs.data(), op.registers.data());
    for (int o = 0; o < n_out; ++o) {
      const double v = ev.out.output(o);
      if (!std::isfinite(v)) {
        throw Error(ErrorKind::kSolver,
                    "Output '" + m.output_names()[o] + "' is not finite at time " +
                        format_number(time) + ".",
                    "solver", m.output_names()[o]);
      }
      res.values[row * n_out + o] = v;
    }
    for (int k = 0; k < K; ++k) {
      std::vector<double> g(n_out, 0.0);
      for (std::size_t q = 0; q < sp.out_jac_y_pattern.size(); ++q) {
        g[sp.out_jac_y_pattern[q].first] +=
            oy.output(static_cast<int>(q)) *
            xd[n + static_cast<std::size_t>(n) * k + sp.out_jac_y_pattern[q].second];
      }
      for (std::size_t q = 0; q < sp.out_jac_p_pattern.size(); ++q) {
        g[sp.out_jac_p_pattern[q].first] +=
            op.output(static_cast<int>(q)) *
            d.dp0[static_cast<std::size_t>(sp.out_jac_p_pattern[q].second) +
                  static_cast<std::size_t>(np) * k];
      }
      for (int o = 0; o < n_out; ++o) {
        res.sens[(row * n_out + o) * K + k] = g[o];
      }
    }
  };

  // Time 0: doses, then outputs at time 0.
  apply_at(0.0);
  std::size_t next_out = 0;
  while (next_out < opt.times.size() && opt.times[next_out] == 0.0) {
    emit(next_out++, 0.0);
  }
  while (next_out < opt.times.size()) {
    const double tout = opt.times[next_out];
    // discontinuities up to and including tout
    for (;;) {
      const double td = next_dose_time(run.doses, t);
      if (!(td <= tout)) break;
      if (td > t) {
        check(CVodeSetStopTime(mem, td), "CVodeSetStopTime", t);
        const int flag = CVode(mem, td, x.get(), &t, CV_NORMAL);
        if (flag < 0) fail(d, "CVode", flag, t);
        t = td;
      }
      apply_at(td);
    }
    if (t < tout) {
      check(CVodeSetStopTime(mem, tout), "CVodeSetStopTime", t);
      const int flag = CVode(mem, tout, x.get(), &t, CV_NORMAL);
      if (flag < 0) fail(d, "CVode", flag, t);
      t = tout;
    }
    emit(next_out++, tout);
  }
  long v;
  CVodeGetNumSteps(mem, &v);
  res.stats.steps = v;
  CVodeGetNumRhsEvals(mem, &v);
  res.stats.rhs_evals = v;
  CVodeGetNumJacEvals(mem, &v);
  res.stats.jac_evals = v;
  return res;
}

}  // namespace qspforge

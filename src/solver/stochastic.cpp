#include "solver/stochastic.h"

#include <kinsol/kinsol.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>

#include "errors.h"
#include "solver/runtime.h"
#include "util/random.h"

namespace qspforge {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

}  // namespace

// ---------------------------------------------------------------------------
// Random numbers

double RandomStream::uniform() {
  return stream_uniform(seed_, subject_, RandomPurpose::kStochastic, index_++);
}

double RandomStream::poisson(double mean) {
  if (!(mean >= 0.0) || !std::isfinite(mean)) {
    throw Error(ErrorKind::kSolver,
                "Invalid Poisson mean " + format_number(mean) + ".");
  }
  if (mean == 0.0) return 0.0;
  if (mean < 30.0) {
    // Knuth's multiplication method.
    const double limit = std::exp(-mean);
    double product = uniform();
    double k = 0.0;
    while (product > limit) {
      product *= uniform();
      k += 1.0;
    }
    return k;
  }
  // PTRS: transformed rejection with squeeze (Hormann 1993).
  const double slam = std::sqrt(mean);
  const double loglam = std::log(mean);
  const double b = 0.931 + 2.53 * slam;
  const double a = -0.059 + 0.02483 * b;
  const double invalpha = 1.1239 + 1.1328 / (b - 3.4);
  const double vr = 0.9277 - 3.6224 / (b - 2.0);
  while (true) {
    const double U = uniform() - 0.5;
    const double V = uniform();
    const double us = 0.5 - std::fabs(U);
    const double k = std::floor((2.0 * a / us + b) * U + mean + 0.43);
    if (us >= 0.07 && V <= vr) return k;
    if (k < 0.0 || (us < 0.013 && V > us)) continue;
    if (std::log(V) + std::log(invalpha) - std::log(a / (us * us) + b) <=
        -mean + k * loglam - std::lgamma(k + 1.0)) {
      return k;
    }
  }
}

namespace {

// ---------------------------------------------------------------------------
// Implicit tau-leaping system (Rathinam et al. 2003), solved with KINSOL:
//   F(x) = x - x0 - sum_j nu_j (P_j - a_j(x0) tau) - tau sum_j nu_j a_j(x)
// over the non-critical channels.

struct ImplicitData {
  Evaluator* ev = nullptr;
  const CompiledModel* model = nullptr;
  const std::vector<double>* x0 = nullptr;
  const std::vector<double>* counts = nullptr;  // P_j
  const std::vector<double>* a0 = nullptr;      // a_j(x0)
  const std::vector<char>* noncritical = nullptr;
  double time = 0.0;
  double tau = 0.0;
  std::string message;
};

int implicit_residual(N_Vector x, N_Vector f, void* user_data) {
  auto* d = static_cast<ImplicitData*>(user_data);
  const CompiledModel& m = *d->model;
  const int n = m.n_y();
  const double* xv = NV_DATA_S(x);
  double* fv = NV_DATA_S(f);
  d->ev->set_time(d->time);
  d->ev->set_state(xv);
  d->ev->eval(d->ev->propensities);
  for (int i = 0; i < n; ++i) fv[i] = xv[i] - (*d->x0)[i];
  const auto& channels = m.channels();
  for (std::size_t j = 0; j < channels.size(); ++j) {
    if (!(*d->noncritical)[j]) continue;
    const double aj = d->ev->propensities.output(static_cast<int>(j));
    if (!std::isfinite(aj)) return 1;
    const double drive =
        (*d->counts)[j] - (*d->a0)[j] * d->tau + d->tau * aj;
    for (const auto& c : channels[j].change) fv[c.first] -= c.second * drive;
  }
  return 0;
}

int implicit_jacobian(N_Vector x, N_Vector, SUNMatrix J, void* user_data,
                      N_Vector, N_Vector) {
  auto* d = static_cast<ImplicitData*>(user_data);
  const CompiledModel& m = *d->model;
  d->ev->set_time(d->time);
  d->ev->set_state(NV_DATA_S(x));
  d->ev->eval(d->ev->propensity_jac);
  SUNMatZero(J);
  for (int i = 0; i < m.n_y(); ++i) SM_ELEMENT_D(J, i, i) = 1.0;
  const auto& pattern = m.propensity_jacobian_pattern();
  const auto& channels = m.channels();
  for (std::size_t k = 0; k < pattern.size(); ++k) {
    const int j = pattern[k].first;
    const int col = pattern[k].second;
    if (!(*d->noncritical)[j]) continue;
    const double da = d->ev->propensity_jac.output(static_cast<int>(k));
    if (!std::isfinite(da)) return 1;
    for (const auto& c : channels[j].change) {
      SM_ELEMENT_D(J, c.first, col) -= d->tau * c.second * da;
    }
  }
  return 0;
}

void kinsol_error_handler(int, const char* func, const char*, const char* msg,
                          SUNErrCode, void* user_data, SUNContext) {
  auto* d = static_cast<ImplicitData*>(user_data);
  d->message = std::string(func ? func : "") + ": " + (msg ? msg : "");
}

class ImplicitSolver {
 public:
  ImplicitSolver(const CompiledModel& m, Evaluator& ev) : n_(m.n_y()) {
    if (SUNContext_Create(SUN_COMM_NULL, &ctx_) != 0) {
      throw Error(ErrorKind::kSolver, "Failed to create SUNDIALS context.");
    }
    data_.ev = &ev;
    data_.model = &m;
    SUNContext_ClearErrHandlers(ctx_);
    SUNContext_PushErrHandler(ctx_, kinsol_error_handler, &data_);
    x_ = N_VNew_Serial(n_, ctx_);
    scale_ = N_VNew_Serial(n_, ctx_);
    N_VConst(1.0, scale_);
    A_ = SUNDenseMatrix(n_, n_, ctx_);
    LS_ = SUNLinSol_Dense(x_, A_, ctx_);
    mem_ = KINCreate(ctx_);
    if (!x_ || !scale_ || !A_ || !LS_ || !mem_ ||
        KINInit(mem_, implicit_residual, x_) < 0 ||
        KINSetUserData(mem_, &data_) < 0 ||
        KINSetLinearSolver(mem_, LS_, A_) < 0 ||
        KINSetJacFn(mem_, implicit_jacobian) < 0 ||
        KINSetFuncNormTol(mem_, 1e-10) < 0 ||
        KINSetNumMaxIters(mem_, 100) < 0) {
      cleanup();
      throw Error(ErrorKind::kSolver, "KINSOL setup failed.");
    }
  }
  ~ImplicitSolver() { cleanup(); }
  ImplicitSolver(const ImplicitSolver&) = delete;
  ImplicitSolver& operator=(const ImplicitSolver&) = delete;

  // Solves for x; returns false if KINSOL does not converge.
  bool solve(double t, double tau, const std::vector<double>& x0,
             const std::vector<double>& counts, const std::vector<double>& a0,
             const std::vector<char>& noncritical, std::vector<double>& x) {
    data_.time = t;
    data_.tau = tau;
    data_.x0 = &x0;
    data_.counts = &counts;
    data_.a0 = &a0;
    data_.noncritical = &noncritical;
    // Explicit tau-leap estimate as the initial guess.
    for (int i = 0; i < n_; ++i) NV_Ith_S(x_, i) = x0[i];
    const auto& channels = data_.model->channels();
    for (std::size_t j = 0; j < channels.size(); ++j) {
      if (!noncritical[j]) continue;
      for (const auto& c : channels[j].change) {
        NV_Ith_S(x_, c.first) += c.second * counts[j];
      }
    }
    const int flag = KINSol(mem_, x_, KIN_LINESEARCH, scale_, scale_);
    if (flag < 0) return false;
    x.assign(NV_DATA_S(x_), NV_DATA_S(x_) + n_);
    return true;
  }

 private:
  int n_;
  SUNContext ctx_ = nullptr;
  N_Vector x_ = nullptr;
  N_Vector scale_ = nullptr;
  SUNMatrix A_ = nullptr;
  SUNLinearSolver LS_ = nullptr;
  void* mem_ = nullptr;
  ImplicitData data_;

  void cleanup() {
    if (mem_) KINFree(&mem_);
    if (LS_) SUNLinSolFree(LS_);
    if (A_) SUNMatDestroy(A_);
    if (scale_) N_VDestroy(scale_);
    if (x_) N_VDestroy(x_);
    if (ctx_) SUNContext_Free(&ctx_);
    mem_ = nullptr;
    LS_ = nullptr;
    A_ = nullptr;
    scale_ = nullptr;
    x_ = nullptr;
    ctx_ = nullptr;
  }
};

// ---------------------------------------------------------------------------
// Simulation

class StochasticSimulation {
 public:
  StochasticSimulation(const CompiledModel& m, const RunInputs& run,
                       const StochasticOptions& opt)
      : m_(m), run_(run), opt_(opt), ev_(m), state_(m.n_y(), 0.0),
        events_(m, ev_, state_, result_, EventEngine::LeafMode::kDirect),
        rng_(opt.seed, opt.subject), a_(m.channels().size(), 0.0),
        reacting_(m.n_y(), 0) {
    for (const auto& c : m.channels()) {
      for (const auto& ch : c.change) reacting_[ch.first] = 1;
      for (const auto& r : c.reactants) reacting_[r.first] = 1;
    }
  }

  SimulationResult run() {
    result_.solver = opt_.method;
    result_.times = opt_.times;
    result_.output_names = m_.output_names();
    result_.values.assign(opt_.times.size() * m_.output_names().size(), 0.0);

    compute_initial_values(m_, ev_, run_.initial_inputs, state_);
    check_integer(0.0, "initial");

    double t = 0.0;
    apply_doses(m_, run_.doses, ev_, state_, t, result_);
    check_integer(t, "dose");
    events_.initialise(t);
    events_.process_scheduled(t);
    check_integer(t, "event");
    record_initial();
    while (next_out_ < opt_.times.size() && opt_.times[next_out_] == 0.0) {
      emit_outputs(m_, ev_, result_, next_out_++, t, state_);
    }

    if (opt_.method == "tau_implicit") {
      implicit_ = std::make_unique<ImplicitSolver>(m_, ev_);
    }
    const double t_end = opt_.times.empty() ? 0.0 : opt_.times.back();
    while (next_out_ < opt_.times.size()) {
      const double t_disc =
          std::min(next_dose_time(run_.doses, t), events_.next_time(t));
      const double t_limit = std::min(t_disc, t_end);
      if (opt_.method == "ssa") {
        t = ssa_step(t, t_limit, t_disc);
      } else {
        t = tau_step(t, t_limit, t_disc);
      }
    }

    for (const auto& d : run_.doses) {
      if (d.time > t_end) result_.skipped_doses.push_back(d);
    }
    result_.stochastic.random_draws = static_cast<double>(rng_.draws());
    return result_;
  }

 private:
  const CompiledModel& m_;
  const RunInputs& run_;
  const StochasticOptions& opt_;
  Evaluator ev_;
  std::vector<double> state_;
  SimulationResult result_;
  EventEngine events_;
  RandomStream rng_;
  std::vector<double> a_;
  std::vector<char> reacting_;
  std::size_t next_out_ = 0;
  std::unique_ptr<ImplicitSolver> implicit_;

  void record_initial() {
    result_.initial_values = state_;
    for (const auto& v : m_.y_vars()) result_.initial_names.push_back(v.id);
    for (int j = 0; j < m_.n_p(); ++j) {
      result_.parameter_values.push_back(ev_.p(j));
      result_.parameter_names.push_back(m_.p_ids()[j]);
    }
  }

  void check_integer(double t, const char* what) {
    for (int i = 0; i < m_.n_y(); ++i) {
      if (!reacting_[i]) continue;
      if (state_[i] != std::floor(state_[i]) || !std::isfinite(state_[i])) {
        throw Error(ErrorKind::kValidation,
                    "Stochastic simulation needs whole numbers of molecules, "
                    "but '" + m_.y_vars()[i].id + "' is " +
                        format_number(state_[i]) + " after the " + what +
                        " values at time " + format_number(t) + ".",
                    "species", m_.y_vars()[i].id);
      }
      if (state_[i] < 0) negative_error(t, i);
    }
  }

  [[noreturn]] void negative_error(double t, int i) {
    throw Error(ErrorKind::kSolver,
                "The number of '" + m_.y_vars()[i].id + "' became negative (" +
                    format_number(state_[i]) + ") at time " +
                    format_number(t) + ".",
                "species", m_.y_vars()[i].id,
                "Check that each propensity is zero when its reactants are "
                "absent.");
  }

  double compute_propensities(double t) {
    ev_.set_time(t);
    ev_.set_state(state_.data());
    ev_.eval(ev_.propensities);
    double total = 0.0;
    for (std::size_t j = 0; j < a_.size(); ++j) {
      const double v = ev_.propensities.output(static_cast<int>(j));
      if (!std::isfinite(v) || v < 0.0) {
        const ReactionChannel& c = m_.channels()[j];
        throw Error(ErrorKind::kSolver,
                    "The propensity of reaction '" + c.reaction + "'" +
                        (c.reverse ? " (reverse)" : "") + " is " +
                        format_number(v) + " at time " + format_number(t) +
                        "; propensities must be finite and non-negative.",
                    "reaction", c.reaction);
      }
      a_[j] = v;
      total += v;
    }
    return total;
  }

  void emit_before(double t_new) {
    while (next_out_ < opt_.times.size() && opt_.times[next_out_] < t_new) {
      emit_outputs(m_, ev_, result_, next_out_, opt_.times[next_out_], state_);
      ++next_out_;
    }
  }

  void emit_at(double t) {
    while (next_out_ < opt_.times.size() && opt_.times[next_out_] == t) {
      emit_outputs(m_, ev_, result_, next_out_++, t, state_);
    }
  }

  void fire(std::size_t j, double count) {
    for (const auto& c : m_.channels()[j].change) {
      state_[c.first] += c.second * count;
    }
  }

  // After a state change at t_new (reaction or leap), and on reaching a
  // known discontinuity, process events and doses, then emit outputs at
  // t_new (right-continuous).
  void finish_step(double t_new, bool changed, double t_limit, double t_disc) {
    if (changed) {
      for (int i = 0; i < m_.n_y(); ++i) {
        if (reacting_[i] && state_[i] < 0) negative_error(t_new, i);
      }
      events_.process_state_change(t_new);
      check_integer(t_new, "event");
    }
    if (t_new == t_limit && t_limit == t_disc) {
      apply_doses(m_, run_.doses, ev_, state_, t_new, result_);
      check_integer(t_new, "dose");
      events_.process_scheduled(t_new);
      check_integer(t_new, "event");
    }
    emit_at(t_new);
  }

  // One Gillespie direct-method step (or a jump to t_limit).
  double ssa_step(double t, double t_limit, double t_disc) {
    const double a0 = compute_propensities(t);
    double t_new = t_limit;
    bool reaction = false;
    if (a0 > 0.0) {
      const double tau = -std::log(rng_.uniform()) / a0;
      if (t + tau < t_limit) {
        t_new = t + tau;
        reaction = true;
      }
    }
    emit_before(t_new);
    if (reaction) {
      const double target = rng_.uniform() * a0;
      double cumulative = 0.0;
      std::size_t chosen = a_.size() - 1;
      for (std::size_t j = 0; j < a_.size(); ++j) {
        cumulative += a_[j];
        if (target < cumulative) {
          chosen = j;
          break;
        }
      }
      while (a_[chosen] == 0.0 && chosen > 0) --chosen;  // rounding guard
      fire(chosen, 1.0);
      ++result_.stochastic.reactions;
      ++result_.stochastic.ssa_steps;
    }
    finish_step(t_new, reaction, t_limit, t_disc);
    return t_new;
  }

  // Highest-order-of-reaction factor g_i (Cao, Gillespie & Petzold 2006).
  double hor_factor(int i, double x) const {
    double best = 1.0;
    for (const auto& c : m_.channels()) {
      double coef = 0.0;
      for (const auto& r : c.reactants) {
        if (r.first == i) coef = r.second;
      }
      if (coef == 0.0) continue;
      double g = c.order;
      if (c.order == 2.0 && coef == 2.0) {
        g = x > 1.0 ? 2.0 + 1.0 / (x - 1.0) : 2.0;
      } else if (c.order == 3.0 && coef == 2.0) {
        g = x > 1.0 ? 1.5 * (2.0 + 1.0 / (x - 1.0)) : 3.0;
      } else if (c.order == 3.0 && coef == 3.0) {
        g = x > 2.0 ? 3.0 + 1.0 / (x - 1.0) + 2.0 / (x - 2.0) : 3.0;
      }
      best = std::max(best, g);
    }
    return best;
  }

  // One tau leap (explicit or implicit), falling back to SSA steps when the
  // leap would be too small (spec 03 §3.12.4-3.12.5).
  double tau_step(double t, double t_limit, double t_disc) {
    const double a0 = compute_propensities(t);
    if (a0 == 0.0) {
      emit_before(t_limit);
      finish_step(t_limit, false, t_limit, t_disc);
      return t_limit;
    }
    const std::size_t nc = a_.size();
    std::vector<char> critical(nc, 0), noncritical(nc, 0);
    for (std::size_t j = 0; j < nc; ++j) {
      if (a_[j] == 0.0) continue;
      double L = kInf;
      for (const auto& c : m_.channels()[j].change) {
        if (c.second < 0) {
          L = std::min(L, std::floor(state_[c.first] / -c.second));
        }
      }
      if (L < kCriticalThreshold) {
        critical[j] = 1;
      } else {
        noncritical[j] = 1;
      }
    }
    // Candidate leap for the non-critical channels.
    double tau1 = kInf;
    for (int i = 0; i < m_.n_y(); ++i) {
      if (!reacting_[i]) continue;
      bool is_reactant = false;
      for (const auto& c : m_.channels()) {
        for (const auto& r : c.reactants) {
          if (r.first == i) is_reactant = true;
        }
      }
      if (!is_reactant) continue;
      double mu = 0.0, sigma2 = 0.0;
      for (std::size_t j = 0; j < nc; ++j) {
        if (!noncritical[j]) continue;
        for (const auto& c : m_.channels()[j].change) {
          if (c.first == i) {
            mu += c.second * a_[j];
            sigma2 += c.second * c.second * a_[j];
          }
        }
      }
      const double bound =
          std::max(kTauEpsilon * state_[i] / hor_factor(i, state_[i]), 1.0);
      if (mu != 0.0) tau1 = std::min(tau1, bound / std::fabs(mu));
      if (sigma2 != 0.0) tau1 = std::min(tau1, bound * bound / sigma2);
    }

    if (tau1 < kCriticalThreshold / a0) {
      double tt = t;
      for (int s = 0; s < kSsaStepsWhenTauSmall && tt < t_limit; ++s) {
        tt = ssa_step(tt, t_limit, t_disc);
      }
      return tt;
    }

    while (true) {
      double a0c = 0.0;
      for (std::size_t j = 0; j < nc; ++j) {
        if (critical[j]) a0c += a_[j];
      }
      const double tau2 = a0c > 0.0 ? -std::log(rng_.uniform()) / a0c : kInf;
      double tau = std::min(tau1, tau2);
      bool fire_critical = tau2 <= tau1;
      if (t + tau >= t_limit) {
        tau = t_limit - t;
        fire_critical = false;
      }
      std::vector<double> counts(nc, 0.0);
      for (std::size_t j = 0; j < nc; ++j) {
        if (noncritical[j]) counts[j] = rng_.poisson(a_[j] * tau);
      }
      std::size_t chosen = nc;
      if (fire_critical) {
        const double target = rng_.uniform() * a0c;
        double cumulative = 0.0;
        for (std::size_t j = 0; j < nc; ++j) {
          if (!critical[j]) continue;
          cumulative += a_[j];
          chosen = j;
          if (target < cumulative) break;
        }
      }

      std::vector<double> proposal = state_;
      bool ok = true;
      if (opt_.method == "tau_implicit") {
        std::vector<double> x_star;
        ok = implicit_->solve(t, tau, state_, counts, a_, noncritical, x_star);
        if (ok) {
          // Rathinam rounding of the implicit increments.
          ev_.set_time(t);
          ev_.set_state(x_star.data());
          ev_.eval(ev_.propensities);
          for (std::size_t j = 0; j < nc; ++j) {
            if (!noncritical[j]) continue;
            const double aj = ev_.propensities.output(static_cast<int>(j));
            counts[j] = std::max(
                0.0, std::round(counts[j] - a_[j] * tau + aj * tau));
          }
        }
      }
      if (ok) {
        for (std::size_t j = 0; j < nc; ++j) {
          if (counts[j] == 0.0) continue;
          for (const auto& c : m_.channels()[j].change) {
            proposal[c.first] += c.second * counts[j];
          }
        }
        if (chosen < nc) {
          for (const auto& c : m_.channels()[chosen].change) {
            proposal[c.first] += c.second;
          }
        }
        for (int i = 0; i < m_.n_y(); ++i) {
          if (reacting_[i] && proposal[i] < 0) ok = false;
        }
      }
      if (!ok) {
        ++result_.stochastic.rejected_leaps;
        tau1 /= 2.0;
        if (tau1 < 1e-14 * std::max(1.0, t)) {
          throw Error(ErrorKind::kSolver,
                      "Tau-leaping could not find an acceptable step at time " +
                          format_number(t) + ".",
                      "solver", opt_.method,
                      "Use solver = \"ssa\" for this model.");
        }
        continue;
      }

      const double t_new = t + tau;
      emit_before(t_new);
      double fired = chosen < nc ? 1.0 : 0.0;
      for (double k : counts) fired += k;
      state_ = proposal;
      result_.stochastic.reactions += static_cast<long>(fired);
      ++result_.stochastic.leaps;
      finish_step(t_new, fired > 0.0, t_limit, t_disc);
      return t_new;
    }
  }
};

}  // namespace

SimulationResult simulate_stochastic(const CompiledModel& model,
                                     const RunInputs& run,
                                     const StochasticOptions& options) {
  if (model.n_z() > 0) {
    throw Error(ErrorKind::kValidation,
                "Stochastic solvers cannot be used with algebraic rules.",
                "solver", options.method);
  }
  for (const auto& c : model.channels()) {
    if (c.depends_on_time) {
      throw Error(ErrorKind::kValidation,
                  "The propensity of reaction '" + c.reaction +
                      "' depends on time; stochastic solvers need "
                      "propensities that are constant between events.",
                  "reaction", c.reaction);
    }
  }
  StochasticSimulation sim(model, run, options);
  return sim.run();
}

}  // namespace qspforge

#include "solver/simulator.h"

#include <cvodes/cvodes.h>
#include <idas/idas.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>

#include "errors.h"
#include "solver/runtime.h"

namespace qspforge {

namespace {

struct CallbackData {
  Evaluator* ev = nullptr;
  int n_y = 0;
  int n_z = 0;
  bool nonfinite = false;
  double nonfinite_time = 0.0;
  std::string nonfinite_what;
  std::string sundials_message;
};

void note_nonfinite(CallbackData* c, double t, const std::string& what) {
  if (!c->nonfinite) {
    c->nonfinite = true;
    c->nonfinite_time = t;
    c->nonfinite_what = what;
  }
}

std::string row_name(const CompiledModel& m, int row) {
  if (row < m.n_y()) return "d(" + m.y_vars()[row].id + ")/dt";
  return "the algebraic rule for '" + m.z_vars()[row - m.n_y()].id + "'";
}

// --- CVODE callbacks -------------------------------------------------------

int cv_rhs(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data) {
  auto* c = static_cast<CallbackData*>(user_data);
  c->ev->set_time(t);
  c->ev->set_state(NV_DATA_S(y));
  c->ev->eval(c->ev->rhs);
  double* out = NV_DATA_S(ydot);
  for (int i = 0; i < c->n_y; ++i) {
    const double v = c->ev->rhs.output(i);
    if (!std::isfinite(v)) {
      note_nonfinite(c, t, row_name(c->ev->model, i));
      return 1;
    }
    out[i] = v;
  }
  // A model without ODE states is solved with one constant placeholder
  // state, because SUNDIALS needs a vector of length >= 1.
  for (sunindextype i = c->n_y; i < NV_LENGTH_S(ydot); ++i) out[i] = 0.0;
  return 0;
}

int cv_jac(sunrealtype t, N_Vector y, N_Vector, SUNMatrix J, void* user_data,
           N_Vector, N_Vector, N_Vector) {
  auto* c = static_cast<CallbackData*>(user_data);
  c->ev->set_time(t);
  c->ev->set_state(NV_DATA_S(y));
  c->ev->eval(c->ev->jac);
  SUNMatZero(J);
  const auto& pattern = c->ev->model.jacobian_pattern();
  for (std::size_t k = 0; k < pattern.size(); ++k) {
    const double v = c->ev->jac.output(static_cast<int>(k));
    if (!std::isfinite(v)) {
      note_nonfinite(c, t, "the Jacobian of " +
                               row_name(c->ev->model, pattern[k].first));
      return 1;
    }
    SM_ELEMENT_D(J, pattern[k].first, pattern[k].second) = v;
  }
  return 0;
}

int cv_roots(sunrealtype t, N_Vector y, sunrealtype* gout, void* user_data) {
  auto* c = static_cast<CallbackData*>(user_data);
  c->ev->set_time(t);
  c->ev->set_state(NV_DATA_S(y));
  c->ev->eval(c->ev->roots);
  for (int i = 0; i < c->ev->model.n_roots(); ++i) {
    gout[i] = c->ev->roots.output(i);
  }
  return 0;
}

// --- IDA callbacks ---------------------------------------------------------

int ida_res(sunrealtype t, N_Vector yy, N_Vector yp, N_Vector rr,
            void* user_data) {
  auto* c = static_cast<CallbackData*>(user_data);
  c->ev->set_time(t);
  c->ev->set_state(NV_DATA_S(yy));
  c->ev->eval(c->ev->rhs);
  const double* ypd = NV_DATA_S(yp);
  double* r = NV_DATA_S(rr);
  const int n = c->n_y + c->n_z;
  for (int i = 0; i < n; ++i) {
    const double v = c->ev->rhs.output(i);
    if (!std::isfinite(v)) {
      note_nonfinite(c, t, row_name(c->ev->model, i));
      return 1;
    }
    r[i] = i < c->n_y ? ypd[i] - v : v;
  }
  return 0;
}

int ida_jac(sunrealtype t, sunrealtype cj, N_Vector yy, N_Vector, N_Vector,
            SUNMatrix J, void* user_data, N_Vector, N_Vector, N_Vector) {
  auto* c = static_cast<CallbackData*>(user_data);
  c->ev->set_time(t);
  c->ev->set_state(NV_DATA_S(yy));
  c->ev->eval(c->ev->jac);
  SUNMatZero(J);
  for (int i = 0; i < c->n_y; ++i) SM_ELEMENT_D(J, i, i) = cj;
  const auto& pattern = c->ev->model.jacobian_pattern();
  for (std::size_t k = 0; k < pattern.size(); ++k) {
    const double v = c->ev->jac.output(static_cast<int>(k));
    if (!std::isfinite(v)) {
      note_nonfinite(c, t, "the Jacobian of " +
                               row_name(c->ev->model, pattern[k].first));
      return 1;
    }
    const int row = pattern[k].first;
    const int col = pattern[k].second;
    SM_ELEMENT_D(J, row, col) += row < c->n_y ? -v : v;
  }
  return 0;
}

int ida_roots(sunrealtype t, N_Vector yy, N_Vector, sunrealtype* gout,
              void* user_data) {
  auto* c = static_cast<CallbackData*>(user_data);
  c->ev->set_time(t);
  c->ev->set_state(NV_DATA_S(yy));
  c->ev->eval(c->ev->roots);
  for (int i = 0; i < c->ev->model.n_roots(); ++i) {
    gout[i] = c->ev->roots.output(i);
  }
  return 0;
}

void error_handler(int, const char* func, const char*, const char* msg,
                   SUNErrCode, void* user_data, SUNContext) {
  auto* c = static_cast<CallbackData*>(user_data);
  c->sundials_message = std::string(func ? func : "") + ": " +
                        std::string(msg ? msg : "");
}

// --- RAII ------------------------------------------------------------------

class Context {
 public:
  Context() {
    if (SUNContext_Create(SUN_COMM_NULL, &ctx_) != 0) {
      throw Error(ErrorKind::kSolver, "Failed to create SUNDIALS context.");
    }
  }
  ~Context() { SUNContext_Free(&ctx_); }
  Context(const Context&) = delete;
  Context& operator=(const Context&) = delete;
  SUNContext get() const { return ctx_; }

 private:
  SUNContext ctx_ = nullptr;
};

struct VectorDeleter {
  void operator()(_generic_N_Vector* v) const { N_VDestroy(v); }
};
struct MatrixDeleter {
  void operator()(_generic_SUNMatrix* m) const { SUNMatDestroy(m); }
};
struct LinSolDeleter {
  void operator()(_generic_SUNLinearSolver* ls) const { SUNLinSolFree(ls); }
};
using VectorPtr = std::unique_ptr<_generic_N_Vector, VectorDeleter>;
using MatrixPtr = std::unique_ptr<_generic_SUNMatrix, MatrixDeleter>;
using LinSolPtr = std::unique_ptr<_generic_SUNLinearSolver, LinSolDeleter>;

// ---------------------------------------------------------------------------
// Steppers

enum class StepResult { kStep, kStop, kRoot };

class Stepper {
 public:
  virtual ~Stepper() = default;
  // (Re)starts integration at t from `state` ([y; z]); for DAEs the
  // algebraic part of `state` is made consistent and written back.
  virtual void restart(double t, std::vector<double>& state) = 0;
  virtual StepResult step(double t_stop, double& t) = 0;
  virtual void current(std::vector<double>& state) = 0;
  virtual void interpolate(double t, std::vector<double>& state) = 0;
  virtual void root_directions(std::vector<int>& dirs) = 0;
  virtual void collect_stats(SolverStats& stats) = 0;
};

[[noreturn]] void solver_failure(CallbackData& data, const std::string& what,
                                 int flag, double t) {
  std::string message;
  if (data.nonfinite) {
    message = "The model produced a non-finite value (NaN or Inf) in " +
              data.nonfinite_what + " at time " +
              format_number(data.nonfinite_time) + ".";
  } else {
    message = "The solver failed at time " + format_number(t) + " (" + what +
              ", flag " + std::to_string(flag) + ")";
    if (!data.sundials_message.empty()) {
      message += ": " + data.sundials_message;
    }
    message += ".";
  }
  throw Error(ErrorKind::kSolver, message, "solver", "",
              data.nonfinite ? "Check the expressions for division by zero, "
                               "log of non-positive values or overflow."
                             : "Check the model for very stiff or unbounded "
                               "dynamics, or try tighter tolerances.");
}

class CvodeStepper : public Stepper {
 public:
  CvodeStepper(SUNContext ctx, const CompiledModel& m, CallbackData& data,
               bool bdf, double rtol, double atol)
      : ctx_(ctx), model_(m), data_(data), bdf_(bdf), rtol_(rtol),
        atol_(atol) {
    // At least one entry: a model without ODE states gets a constant
    // placeholder state (see cv_rhs).
    n_ = std::max(1, m.n_y());
    y_.reset(N_VNew_Serial(n_, ctx));
    tmp_.reset(N_VNew_Serial(n_, ctx));
    N_VConst(0.0, y_.get());
    if (!y_ || !tmp_) throw Error(ErrorKind::kSolver, "N_VNew_Serial failed.");
  }
  ~CvodeStepper() override {
    if (mem_ != nullptr) CVodeFree(&mem_);
  }

  void restart(double t, std::vector<double>& state) override {
    std::copy(state.begin(), state.begin() + model_.n_y(), NV_DATA_S(y_.get()));
    if (mem_ == nullptr) {
      mem_ = CVodeCreate(bdf_ ? CV_BDF : CV_ADAMS, ctx_);
      if (mem_ == nullptr) throw Error(ErrorKind::kSolver, "CVodeCreate failed.");
      check(CVodeInit(mem_, cv_rhs, t, y_.get()), "CVodeInit", t);
      check(CVodeSStolerances(mem_, rtol_, atol_), "CVodeSStolerances", t);
      check(CVodeSetUserData(mem_, &data_), "CVodeSetUserData", t);
      check(CVodeSetMaxNumSteps(mem_, kMaxStepsPerOutput), "CVodeSetMaxNumSteps",
            t);
      // Both BDF and Adams use Newton iteration with a dense direct solver
      // and the analytic Jacobian. For Adams this needs fewer right-hand-side
      // evaluations than fixed-point iteration and is faster on small
      // models (docs/session-log.md 7.1b).
      A_.reset(SUNDenseMatrix(n_, n_, ctx_));
      LS_.reset(SUNLinSol_Dense(y_.get(), A_.get(), ctx_));
      if (!A_ || !LS_) throw Error(ErrorKind::kSolver, "Dense solver setup failed.");
      check(CVodeSetLinearSolver(mem_, LS_.get(), A_.get()),
            "CVodeSetLinearSolver", t);
      check(CVodeSetJacFn(mem_, cv_jac), "CVodeSetJacFn", t);
      if (model_.n_roots() > 0) {
        check(CVodeRootInit(mem_, model_.n_roots(), cv_roots), "CVodeRootInit",
              t);
        check(CVodeSetNoInactiveRootWarn(mem_), "CVodeSetNoInactiveRootWarn", t);
      }
    } else {
      collect_stats(pending_);
      check(CVodeReInit(mem_, t, y_.get()), "CVodeReInit", t);
    }
  }

  StepResult step(double t_stop, double& t) override {
    check(CVodeSetStopTime(mem_, t_stop), "CVodeSetStopTime", t);
    const int flag = CVode(mem_, t_stop, y_.get(), &t, CV_ONE_STEP);
    if (flag < 0) solver_failure(data_, "CVode", flag, t);
    if (flag == CV_ROOT_RETURN) return StepResult::kRoot;
    if (flag == CV_TSTOP_RETURN) return StepResult::kStop;
    return StepResult::kStep;
  }

  void current(std::vector<double>& state) override {
    std::copy(NV_DATA_S(y_.get()), NV_DATA_S(y_.get()) + model_.n_y(),
              state.begin());
  }

  void interpolate(double t, std::vector<double>& state) override {
    check(CVodeGetDky(mem_, t, 0, tmp_.get()), "CVodeGetDky", t);
    std::copy(NV_DATA_S(tmp_.get()), NV_DATA_S(tmp_.get()) + model_.n_y(),
              state.begin());
  }

  void root_directions(std::vector<int>& dirs) override {
    dirs.assign(model_.n_roots(), 0);
    if (model_.n_roots() > 0) {
      check(CVodeGetRootInfo(mem_, dirs.data()), "CVodeGetRootInfo", 0.0);
    }
  }

  void collect_stats(SolverStats& s) override {
    if (mem_ == nullptr) return;
    long v;
    CVodeGetNumSteps(mem_, &v);
    s.steps += v;
    CVodeGetNumRhsEvals(mem_, &v);
    s.rhs_evals += v;
    CVodeGetNumJacEvals(mem_, &v);
    s.jac_evals += v;
    CVodeGetNumLinSolvSetups(mem_, &v);
    s.lin_setups += v;
    CVodeGetNumErrTestFails(mem_, &v);
    s.err_test_fails += v;
    CVodeGetNumNonlinSolvIters(mem_, &v);
    s.nonlin_iters += v;
    CVodeGetNumNonlinSolvConvFails(mem_, &v);
    s.nonlin_conv_fails += v;
    if (model_.n_roots() > 0) {
      CVodeGetNumGEvals(mem_, &v);
      s.root_evals += v;
    }
  }

  SolverStats pending_;

 private:
  SUNContext ctx_;
  const CompiledModel& model_;
  CallbackData& data_;
  bool bdf_;
  sunindextype n_ = 1;
  double rtol_, atol_;
  void* mem_ = nullptr;
  VectorPtr y_, tmp_;
  MatrixPtr A_;
  LinSolPtr LS_;

  void check(int flag, const char* what, double t) {
    if (flag < 0) solver_failure(data_, what, flag, t);
  }
};

class IdaStepper : public Stepper {
 public:
  IdaStepper(SUNContext ctx, const CompiledModel& m, CallbackData& data,
             Evaluator& ev, double rtol, double atol)
      : ctx_(ctx), model_(m), data_(data), ev_(ev), rtol_(rtol), atol_(atol),
        n_(m.n_y() + m.n_z()) {
    yy_.reset(N_VNew_Serial(n_, ctx));
    yp_.reset(N_VNew_Serial(n_, ctx));
    tmp_.reset(N_VNew_Serial(n_, ctx));
    id_.reset(N_VNew_Serial(n_, ctx));
    if (!yy_ || !yp_ || !tmp_ || !id_) {
      throw Error(ErrorKind::kSolver, "N_VNew_Serial failed.");
    }
    for (int i = 0; i < n_; ++i) {
      NV_Ith_S(id_.get(), i) = i < m.n_y() ? 1.0 : 0.0;
    }
  }
  ~IdaStepper() override {
    if (mem_ != nullptr) IDAFree(&mem_);
  }

  void restart(double t, std::vector<double>& state) override {
    std::copy(state.begin(), state.end(), NV_DATA_S(yy_.get()));
    // Derivative guess: f for differential variables, 0 for algebraic.
    ev_.set_time(t);
    ev_.set_state(state.data());
    ev_.eval(ev_.rhs);
    for (int i = 0; i < n_; ++i) {
      NV_Ith_S(yp_.get(), i) = i < model_.n_y() ? ev_.rhs.output(i) : 0.0;
    }
    if (mem_ == nullptr) {
      mem_ = IDACreate(ctx_);
      if (mem_ == nullptr) throw Error(ErrorKind::kSolver, "IDACreate failed.");
      check(IDAInit(mem_, ida_res, t, yy_.get(), yp_.get()), "IDAInit", t);
      check(IDASStolerances(mem_, rtol_, atol_), "IDASStolerances", t);
      check(IDASetUserData(mem_, &data_), "IDASetUserData", t);
      check(IDASetMaxNumSteps(mem_, kMaxStepsPerOutput), "IDASetMaxNumSteps", t);
      check(IDASetId(mem_, id_.get()), "IDASetId", t);
      A_.reset(SUNDenseMatrix(n_, n_, ctx_));
      LS_.reset(SUNLinSol_Dense(yy_.get(), A_.get(), ctx_));
      if (!A_ || !LS_) throw Error(ErrorKind::kSolver, "Dense solver setup failed.");
      check(IDASetLinearSolver(mem_, LS_.get(), A_.get()), "IDASetLinearSolver",
            t);
      check(IDASetJacFn(mem_, ida_jac), "IDASetJacFn", t);
      if (model_.n_roots() > 0) {
        check(IDARootInit(mem_, model_.n_roots(), ida_roots), "IDARootInit", t);
        check(IDASetNoInactiveRootWarn(mem_), "IDASetNoInactiveRootWarn", t);
      }
    } else {
      collect_stats(pending_);
      check(IDAReInit(mem_, t, yy_.get(), yp_.get()), "IDAReInit", t);
    }
    if (model_.n_z() > 0) {
      const double tout1 = t + std::max(1.0, std::fabs(t)) * 1e-3;
      const int flag = IDACalcIC(mem_, IDA_YA_YDP_INIT, tout1);
      if (flag < 0) {
        throw Error(ErrorKind::kSolver,
                    "Could not find consistent values for the algebraic "
                    "rules at time " + format_number(t) +
                        (data_.sundials_message.empty()
                             ? std::string(".")
                             : ": " + data_.sundials_message),
                    "solver", "",
                    "Check that the algebraic rules have a solution near the "
                    "declared values of their targets.");
      }
      check(IDAGetConsistentIC(mem_, yy_.get(), yp_.get()),
            "IDAGetConsistentIC", t);
      std::copy(NV_DATA_S(yy_.get()), NV_DATA_S(yy_.get()) + n_, state.begin());
    }
  }

  StepResult step(double t_stop, double& t) override {
    check(IDASetStopTime(mem_, t_stop), "IDASetStopTime", t);
    const int flag =
        IDASolve(mem_, t_stop, &t, yy_.get(), yp_.get(), IDA_ONE_STEP);
    if (flag < 0) solver_failure(data_, "IDASolve", flag, t);
    if (flag == IDA_ROOT_RETURN) return StepResult::kRoot;
    if (flag == IDA_TSTOP_RETURN) return StepResult::kStop;
    return StepResult::kStep;
  }

  void current(std::vector<double>& state) override {
    std::copy(NV_DATA_S(yy_.get()), NV_DATA_S(yy_.get()) + n_, state.begin());
  }

  void interpolate(double t, std::vector<double>& state) override {
    check(IDAGetDky(mem_, t, 0, tmp_.get()), "IDAGetDky", t);
    std::copy(NV_DATA_S(tmp_.get()), NV_DATA_S(tmp_.get()) + n_, state.begin());
  }

  void root_directions(std::vector<int>& dirs) override {
    dirs.assign(model_.n_roots(), 0);
    if (model_.n_roots() > 0) {
      check(IDAGetRootInfo(mem_, dirs.data()), "IDAGetRootInfo", 0.0);
    }
  }

  void collect_stats(SolverStats& s) override {
    if (mem_ == nullptr) return;
    long v;
    IDAGetNumSteps(mem_, &v);
    s.steps += v;
    IDAGetNumResEvals(mem_, &v);
    s.rhs_evals += v;
    IDAGetNumJacEvals(mem_, &v);
    s.jac_evals += v;
    IDAGetNumLinSolvSetups(mem_, &v);
    s.lin_setups += v;
    IDAGetNumErrTestFails(mem_, &v);
    s.err_test_fails += v;
    IDAGetNumNonlinSolvIters(mem_, &v);
    s.nonlin_iters += v;
    IDAGetNumNonlinSolvConvFails(mem_, &v);
    s.nonlin_conv_fails += v;
    if (model_.n_roots() > 0) {
      IDAGetNumGEvals(mem_, &v);
      s.root_evals += v;
    }
  }

  SolverStats pending_;

 private:
  SUNContext ctx_;
  const CompiledModel& model_;
  CallbackData& data_;
  Evaluator& ev_;
  double rtol_, atol_;
  int n_;
  void* mem_ = nullptr;
  VectorPtr yy_, yp_, tmp_, id_;
  MatrixPtr A_;
  LinSolPtr LS_;

  void check(int flag, const char* what, double t) {
    if (flag < 0) solver_failure(data_, what, flag, t);
  }
};

// ---------------------------------------------------------------------------
// Simulation

class Simulation {
 public:
  Simulation(const CompiledModel& m, const RunInputs& run,
             const SimulationOptions& opt)
      : m_(m), run_(run), opt_(opt), ev_(m),
        state_(m.n_y() + m.n_z(), 0.0), work_(m.n_y() + m.n_z(), 0.0),
        events_(m, ev_, state_, result_, EventEngine::LeafMode::kCrossing) {
    data_.ev = &ev_;
    data_.n_y = m.n_y();
    data_.n_z = m.n_z();
    corrections_.resize(m.n_y() + m.n_z());
    for (int i = 0; i < m.n_y(); ++i) corrections_[i].id = m.y_vars()[i].id;
    for (int k = 0; k < m.n_z(); ++k) {
      corrections_[m.n_y() + k].id = m.z_vars()[k].id;
    }
  }

  SimulationResult run() {
    Context ctx;
    SUNContext_ClearErrHandlers(ctx.get());
    SUNContext_PushErrHandler(ctx.get(), error_handler, &data_);

    result_.solver = opt_.solver;
    result_.times = opt_.times;
    result_.output_names = m_.output_names();
    const int n_out = static_cast<int>(m_.output_names().size());
    result_.values.assign(opt_.times.size() * n_out, 0.0);

    compute_initial_values(m_, ev_, run_.initial_inputs, state_);

    std::unique_ptr<Stepper> stepper;
    if (opt_.solver == "ida") {
      stepper = std::make_unique<IdaStepper>(ctx.get(), m_, data_, ev_,
                                             opt_.rtol, opt_.atol);
    } else {
      stepper = std::make_unique<CvodeStepper>(
          ctx.get(), m_, data_, opt_.solver == "cvode_bdf", opt_.rtol,
          opt_.atol);
    }
    stepper_ = stepper.get();
    if (m_.is_dae()) {
      events_.after_group = [this](double t) { stepper_->restart(t, state_); };
    }

    double t = 0.0;
    // Time 0 (spec 03 §3.3): rules are part of the initial values; then
    // algebraic consistency, doses at 0, events.
    stepper_->restart(t, state_);
    apply_doses(m_, run_.doses, ev_, state_, t, result_);
    stepper_->restart(t, state_);
    events_.initialise(t);
    events_.process_scheduled(t);
    stepper_->restart(t, state_);
    state_changed_ = false;
    check_state(t, state_, true);
    if (state_changed_) stepper_->restart(t, state_);
    record_initial();

    std::size_t next_out = 0;
    while (next_out < opt_.times.size() && opt_.times[next_out] == 0.0) {
      emit_outputs(m_, ev_, result_, next_out++, t, state_);
    }

    const double t_end = opt_.times.empty() ? 0.0 : opt_.times.back();
    long steps_since_output = 0;
    while (next_out < opt_.times.size()) {
      const double t_disc =
          std::min(next_dose_time(run_.doses, t), events_.next_time(t));
      const double t_stop = std::min(t_disc, t_end);
      const StepResult res = stepper_->step(t_stop, t);
      if (++steps_since_output > kMaxStepsPerOutput) {
        throw Error(ErrorKind::kSolver,
                    "The solver needed more than " +
                        std::to_string(kMaxStepsPerOutput) +
                        " steps between output times (reached time " +
                        format_number(t) + ").",
                    "solver", "",
                    "Add intermediate output times or check for very fast "
                    "dynamics.");
      }
      stepper_->current(state_);
      state_changed_ = false;
      check_state(t, state_, true);

      const bool at_stop = (res == StepResult::kStop) || t >= t_stop;
      const bool discontinuity =
          res == StepResult::kRoot || (at_stop && t_stop == t_disc);

      // Outputs before the current time (interpolated).
      while (next_out < opt_.times.size() &&
             (opt_.times[next_out] < t ||
              (!discontinuity && opt_.times[next_out] == t))) {
        const double to = opt_.times[next_out];
        if (to == t) {
          emit_outputs(m_, ev_, result_, next_out++, t, state_);
        } else {
          stepper_->interpolate(to, work_);
          check_state(to, work_, false);
          emit_outputs(m_, ev_, result_, next_out++, to, work_);
        }
        steps_since_output = 0;
      }

      if (discontinuity) {
        if (res == StepResult::kRoot) {
          std::vector<int> dirs;
          stepper_->root_directions(dirs);
          events_.process_roots(t, dirs);
        }
        if (at_stop && t_stop == t_disc) {
          apply_doses(m_, run_.doses, ev_, state_, t, result_);
          events_.process_scheduled(t);
        }
        state_changed_ = true;
      }
      if (state_changed_) {
        stepper_->restart(t, state_);
        state_changed_ = false;
        check_state(t, state_, true);
        if (state_changed_) stepper_->restart(t, state_);
      }
      while (next_out < opt_.times.size() && opt_.times[next_out] == t) {
        emit_outputs(m_, ev_, result_, next_out++, t, state_);
        steps_since_output = 0;
      }
    }

    if (auto* cv = dynamic_cast<CvodeStepper*>(stepper_)) {
      cv->collect_stats(cv->pending_);
      result_.stats = cv->pending_;
    } else if (auto* ida = dynamic_cast<IdaStepper*>(stepper_)) {
      ida->collect_stats(ida->pending_);
      result_.stats = ida->pending_;
    }
    for (const auto& d : run_.doses) {
      if (d.time > t_end) result_.skipped_doses.push_back(d);
    }
    for (const auto& c : corrections_) {
      if (c.count > 0) result_.corrections.push_back(c);
    }
    return result_;
  }

 private:
  const CompiledModel& m_;
  const RunInputs& run_;
  const SimulationOptions& opt_;
  Evaluator ev_;
  CallbackData data_;
  Stepper* stepper_ = nullptr;
  std::vector<double> state_;
  std::vector<double> work_;
  std::vector<NonnegativeCorrection> corrections_;
  bool state_changed_ = false;
  SimulationResult result_;
  EventEngine events_;

  void record_initial() {
    result_.initial_values = state_;
    for (const auto& v : m_.y_vars()) result_.initial_names.push_back(v.id);
    for (const auto& v : m_.z_vars()) result_.initial_names.push_back(v.id);
    for (int j = 0; j < m_.n_p(); ++j) {
      result_.parameter_values.push_back(ev_.p(j));
      result_.parameter_names.push_back(m_.p_ids()[j]);
    }
  }

  std::string state_name(int i) const {
    return i < m_.n_y() ? m_.y_vars()[i].id : m_.z_vars()[i - m_.n_y()].id;
  }

  bool nonnegative(int i) const {
    return i < m_.n_y() ? m_.y_vars()[i].nonnegative
                        : m_.z_vars()[i - m_.n_y()].nonnegative;
  }

  // Negative-value handling (spec 03 §3.7) and volume positivity.
  void check_state(double t, std::vector<double>& s, bool solver_state) {
    const double limit = -kNegativeTolerance * opt_.atol;
    for (int i = 0; i < static_cast<int>(s.size()); ++i) {
      if (!nonnegative(i) || s[i] >= 0.0) continue;
      if (s[i] < limit) {
        throw Error(ErrorKind::kSolver,
                    "'" + state_name(i) + "' became negative (" +
                        format_number(s[i]) + ") at time " + format_number(t) +
                        " although it is declared nonnegative.",
                    "solver", state_name(i),
                    "Check the model equations, or use tighter tolerances.");
      }
      NonnegativeCorrection& c = corrections_[i];
      if (c.count == 0) {
        c.first_time = t;
        c.min_value = s[i];
      }
      c.min_value = std::min(c.min_value, s[i]);
      ++c.count;
      s[i] = 0.0;
      if (solver_state) state_changed_ = true;
    }
    for (int yi : m_.volume_y()) {
      if (!(s[yi] > 0.0)) {
        throw Error(ErrorKind::kSolver,
                    "The volume of compartment '" + m_.y_vars()[yi].id +
                        "' became " + format_number(s[yi]) + " at time " +
                        format_number(t) + "; volumes must stay positive.",
                    "compartment", m_.y_vars()[yi].id);
      }
    }
  }
};

}  // namespace

SimulationResult simulate_model(const CompiledModel& model,
                                const RunInputs& run,
                                const SimulationOptions& options) {
  if (model.is_dae() && options.solver != "ida") {
    throw Error(ErrorKind::kSolver,
                "Models with algebraic rules require solver = \"ida\".",
                "solver", options.solver);
  }
  Simulation sim(model, run, options);
  return sim.run();
}

}  // namespace qspforge

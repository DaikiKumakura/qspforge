#include "solver/simulator.h"

#include <cvodes/cvodes.h>
#include <idas/idas.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunnonlinsol/sunnonlinsol_fixedpoint.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>

#include "errors.h"

namespace qspforge {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

std::string format_number(double x) {
  std::ostringstream os;
  os.precision(15);
  os << x;
  return os.str();
}

// ---------------------------------------------------------------------------
// Program evaluation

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

class Evaluator {
 public:
  explicit Evaluator(const CompiledModel& m)
      : model(m), inputs(m.n_inputs(), 0.0) {
    rhs.bind(m.rhs());
    jac.bind(m.jacobian());
    out.bind(m.outputs());
    roots.bind(m.roots());
    events.bind(m.events_program());
  }

  void set_time(double t) { inputs[0] = t; }
  void set_state(const double* y) {
    const int n = model.n_y() + model.n_z();
    for (int i = 0; i < n; ++i) inputs[1 + i] = y[i];
  }
  void set_p(int j, double v) {
    inputs[model.p_slot(j)] = v;
    ++version_;
  }
  void set_u(int m, double v) {
    if (inputs[model.u_slot(m)] != v) {
      inputs[model.u_slot(m)] = v;
      ++version_;
    }
  }
  double p(int j) const { return inputs[model.p_slot(j)]; }

  void eval(Program& prog) {
    if (prog.version != version_) {
      prog.tape->evaluate_static(inputs.data(), prog.registers.data());
      prog.version = version_;
    }
    prog.tape->evaluate(inputs.data(), prog.registers.data());
  }

  const CompiledModel& model;
  std::vector<double> inputs;
  Program rhs, jac, out, roots, events;

 private:
  long version_ = 0;
};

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
struct NonlinSolDeleter {
  void operator()(_generic_SUNNonlinearSolver* nls) const {
    SUNNonlinSolFree(nls);
  }
};
using VectorPtr = std::unique_ptr<_generic_N_Vector, VectorDeleter>;
using MatrixPtr = std::unique_ptr<_generic_SUNMatrix, MatrixDeleter>;
using LinSolPtr = std::unique_ptr<_generic_SUNLinearSolver, LinSolDeleter>;
using NonlinSolPtr =
    std::unique_ptr<_generic_SUNNonlinearSolver, NonlinSolDeleter>;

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
    y_.reset(N_VNew_Serial(m.n_y(), ctx));
    tmp_.reset(N_VNew_Serial(m.n_y(), ctx));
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
      if (bdf_) {
        A_.reset(SUNDenseMatrix(model_.n_y(), model_.n_y(), ctx_));
        LS_.reset(SUNLinSol_Dense(y_.get(), A_.get(), ctx_));
        if (!A_ || !LS_) throw Error(ErrorKind::kSolver, "Dense solver setup failed.");
        check(CVodeSetLinearSolver(mem_, LS_.get(), A_.get()),
              "CVodeSetLinearSolver", t);
        check(CVodeSetJacFn(mem_, cv_jac), "CVodeSetJacFn", t);
      } else {
        NLS_.reset(SUNNonlinSol_FixedPoint(y_.get(), 0, ctx_));
        if (!NLS_) throw Error(ErrorKind::kSolver, "Fixed-point solver setup failed.");
        check(CVodeSetNonlinearSolver(mem_, NLS_.get()),
              "CVodeSetNonlinearSolver", t);
      }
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
    if (bdf_) {
      CVodeGetNumJacEvals(mem_, &v);
      s.jac_evals += v;
      CVodeGetNumLinSolvSetups(mem_, &v);
      s.lin_setups += v;
    }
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
  double rtol_, atol_;
  void* mem_ = nullptr;
  VectorPtr y_, tmp_;
  MatrixPtr A_;
  LinSolPtr LS_;
  NonlinSolPtr NLS_;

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

struct DelayedEvent {
  double time;
  int event;
  std::vector<double> values;  // captured at trigger time (may be empty)
  long order;                  // FIFO tie-break
};

class Simulation {
 public:
  Simulation(const CompiledModel& m, const ModelSpec& spec,
             const SimulationOptions& opt)
      : m_(m), spec_(spec), opt_(opt), ev_(m),
        state_(m.n_y() + m.n_z(), 0.0), work_(m.n_y() + m.n_z(), 0.0) {
    data_.ev = &ev_;
    data_.n_y = m.n_y();
    data_.n_z = m.n_z();
    corrections_.resize(m.n_y() + m.n_z());
    for (int i = 0; i < m.n_y(); ++i) corrections_[i].id = m.y_vars()[i].id;
    for (int k = 0; k < m.n_z(); ++k) {
      corrections_[m.n_y() + k].id = m.z_vars()[k].id;
    }
    leaf_state_.assign(m.leaves().size(), false);
    trigger_prev_.assign(m.events().size(), false);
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

    initialise();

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

    double t = 0.0;
    // Time 0 (spec 03 §3.3): rules are part of the initial values; then
    // algebraic consistency, doses at 0, events.
    stepper_->restart(t, state_);
    apply_doses(t);
    stepper_->restart(t, state_);
    initialise_triggers(t);
    process_events(t, true);
    stepper_->restart(t, state_);
    check_state(t, state_, true);
    if (state_changed_) stepper_->restart(t, state_);
    record_initial();

    std::size_t next_out = 0;
    while (next_out < opt_.times.size() && opt_.times[next_out] == 0.0) {
      emit(next_out++, t, state_);
    }

    const double t_end = opt_.times.empty() ? 0.0 : opt_.times.back();
    long steps_since_output = 0;
    while (next_out < opt_.times.size()) {
      const double t_disc = next_discontinuity(t);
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
          emit(next_out++, t, state_);
        } else {
          stepper_->interpolate(to, work_);
          check_state(to, work_, false);
          emit(next_out++, to, work_);
        }
        steps_since_output = 0;
      }

      if (discontinuity) {
        if (res == StepResult::kRoot) {
          std::vector<int> dirs;
          stepper_->root_directions(dirs);
          process_roots(t, dirs);
        }
        if (at_stop && t_stop == t_disc) {
          apply_doses(t);
          process_events(t, true);
        }
        state_changed_ = true;
      }
      if (state_changed_) {
        stepper_->restart(t, state_);
        check_state(t, state_, true);
        if (state_changed_) stepper_->restart(t, state_);
      }
      while (next_out < opt_.times.size() && opt_.times[next_out] == t) {
        emit(next_out++, t, state_);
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
    for (const auto& d : spec_.doses) {
      if (d.time > t_end) result_.skipped_doses.push_back(d);
    }
    for (const auto& c : corrections_) {
      if (c.count > 0) result_.corrections.push_back(c);
    }
    return result_;
  }

 private:
  const CompiledModel& m_;
  const ModelSpec& spec_;
  const SimulationOptions& opt_;
  Evaluator ev_;
  CallbackData data_;
  Stepper* stepper_ = nullptr;
  std::vector<double> state_;
  std::vector<double> work_;
  std::vector<NonnegativeCorrection> corrections_;
  std::vector<bool> leaf_state_;
  std::vector<bool> trigger_prev_;
  std::vector<DelayedEvent> delayed_;
  long delayed_order_ = 0;
  bool state_changed_ = false;
  SimulationResult result_;

  void initialise() {
    const Tape& init = m_.initial();
    std::vector<double> regs(static_cast<std::size_t>(init.n_registers()) + 1);
    init.evaluate_static(m_.initial_inputs().data(), regs.data());
    init.evaluate(m_.initial_inputs().data(), regs.data());
    const int n = m_.n_y() + m_.n_z();
    for (int i = 0; i < n; ++i) {
      state_[i] = init.output(regs.data(), i);
      if (!std::isfinite(state_[i])) {
        throw Error(ErrorKind::kSolver,
                    "The initial value of '" + state_name(i) +
                        "' is not finite.",
                    "solver", state_name(i));
      }
    }
    for (int j = 0; j < m_.n_p(); ++j) {
      const double v = init.output(regs.data(), n + j);
      if (!std::isfinite(v)) {
        throw Error(ErrorKind::kSolver,
                    "The initial value of '" + m_.p_ids()[j] +
                        "' is not finite.",
                    "solver", m_.p_ids()[j]);
      }
      ev_.set_p(j, v);
    }
    for (int u = 0; u < m_.n_u(); ++u) ev_.set_u(u, 0.0);
  }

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

  void emit(std::size_t row, double t, const std::vector<double>& s) {
    ev_.set_time(t);
    ev_.set_state(s.data());
    ev_.eval(ev_.out);
    const int n_out = static_cast<int>(m_.output_names().size());
    for (int j = 0; j < n_out; ++j) {
      const double v = ev_.out.output(j);
      if (!std::isfinite(v)) {
        throw Error(ErrorKind::kSolver,
                    "Output '" + m_.output_names()[j] +
                        "' is not finite at time " + format_number(t) + ".",
                    "solver", m_.output_names()[j]);
      }
      result_.values[row * n_out + j] = v;
    }
  }

  // --- doses ---------------------------------------------------------------

  void apply_doses(double t) {
    bool any = false;
    for (const auto& d : spec_.doses) {
      const int yi = m_.y_index_of(d.target);
      if (d.time == t && !d.infusion) {
        state_[yi] += d.amount;
        result_.dose_log.push_back({t, d.target, "bolus", d.amount});
        any = true;
      }
      if (d.infusion && d.time == t) {
        result_.dose_log.push_back({t, d.target, "infusion start", d.rate});
        any = true;
      }
      if (d.infusion && d.end_time == t) {
        result_.dose_log.push_back({t, d.target, "infusion end", d.rate});
        any = true;
      }
    }
    // Recompute infusion rates from the active infusions.
    std::vector<double> rates(m_.n_u(), 0.0);
    for (const auto& d : spec_.doses) {
      if (d.infusion && d.time <= t && t < d.end_time) {
        rates[m_.infusion_slot_of_species(m_.y_index_of(d.target))] += d.rate;
      }
    }
    for (int u = 0; u < m_.n_u(); ++u) ev_.set_u(u, rates[u]);
    if (any) {
      result_.discontinuities.push_back({t, "dose"});
      state_changed_ = true;
    }
  }

  double next_discontinuity(double t) {
    double next = kInf;
    for (const auto& d : spec_.doses) {
      if (d.time > t) next = std::min(next, d.time);
      if (d.infusion && d.end_time > t) next = std::min(next, d.end_time);
    }
    if (!m_.leaves().empty()) {
      eval_events_program(t, state_);
      for (const auto& leaf : m_.leaves()) {
        if (!leaf.scheduled) continue;
        const double thr = ev_.events.output(leaf.threshold_output);
        if (thr > t) next = std::min(next, thr);
      }
    }
    for (const auto& d : delayed_) {
      if (d.time > t) next = std::min(next, d.time);
    }
    return next;
  }

  // --- events --------------------------------------------------------------

  void eval_events_program(double t, const std::vector<double>& s) {
    ev_.set_time(t);
    ev_.set_state(s.data());
    ev_.eval(ev_.events);
  }

  static bool leaf_value_from_g(Op op, double g) {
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
  static bool leaf_value_after_crossing(Op op, int dir) {
    if (op == Op::kGt || op == Op::kGe) return dir > 0;
    return dir < 0;
  }

  bool trigger_value(const CompiledEvent& e, int node) const {
    const TriggerNode& n = e.nodes[node];
    switch (n.kind) {
      case TriggerNode::Kind::kLeaf:
        return leaf_state_[n.leaf];
      case TriggerNode::Kind::kAnd:
        return trigger_value(e, n.children[0]) &&
               trigger_value(e, n.children[1]);
      case TriggerNode::Kind::kOr:
        return trigger_value(e, n.children[0]) ||
               trigger_value(e, n.children[1]);
      case TriggerNode::Kind::kNot:
        return !trigger_value(e, n.children[0]);
    }
    return false;
  }

  // Initial leaf values (spec D-042): state leaves use the comparison as
  // written; time leaves count as switched at their threshold.
  void initialise_triggers(double t) {
    eval_events_program(t, state_);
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

  // Updates leaves from the current state: g != 0 decides; g == 0 keeps the
  // previous value (a crossing is only taken from root/scheduled info).
  void refresh_leaves(double t) {
    eval_events_program(t, state_);
    for (std::size_t i = 0; i < m_.leaves().size(); ++i) {
      const double g = ev_.events.output(m_.leaves()[i].g_output);
      if (g != 0.0) leaf_state_[i] = leaf_value_from_g(m_.leaves()[i].op, g);
    }
  }

  void process_roots(double t, const std::vector<int>& dirs) {
    refresh_leaves(t);
    for (std::size_t i = 0; i < m_.leaves().size(); ++i) {
      const TriggerLeaf& leaf = m_.leaves()[i];
      if (!leaf.scheduled && dirs[leaf.root_index] != 0) {
        leaf_state_[i] =
            leaf_value_after_crossing(leaf.op, dirs[leaf.root_index]);
      }
    }
    process_events(t, false);
    state_changed_ = true;
  }

  std::vector<double> assignment_values(const CompiledEvent& e) const {
    std::vector<double> values;
    for (const auto& a : e.assignments) {
      double v = ev_.events.output(a.value_output);
      if (a.concentration) v *= ev_.events.output(a.volume_output);
      values.push_back(v);
    }
    return values;
  }

  void apply_assignments(const CompiledEvent& e,
                         const std::vector<double>& values, double t) {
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

  // Event execution at time t (spec 03 §3.5). If `include_scheduled`, time
  // leaves crossing at t are switched and delayed events due at t join.
  void process_events(double t, bool include_scheduled) {
    const auto& events = m_.events();
    if (events.empty()) return;
    if (include_scheduled) {
      refresh_leaves(t);
      for (std::size_t i = 0; i < m_.leaves().size(); ++i) {
        const TriggerLeaf& leaf = m_.leaves()[i];
        if (leaf.scheduled && ev_.events.output(leaf.g_output) == 0.0) {
          leaf_state_[i] = leaf_value_after_crossing(leaf.op, +1);
        }
      }
    }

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
      eval_events_program(t, state_);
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
            pending.push_back({static_cast<int>(e), {}, order++});
          }
        }
        trigger_prev_[e] = now;
      }
      // Non-persistent delayed events are cancelled if the trigger is false.
      pending.erase(
          std::remove_if(pending.begin(), pending.end(),
                         [&](const Pending& p) {
                           const CompiledEvent& ce = events[p.event];
                           return ce.delay > 0.0 && !ce.persistent &&
                                  !trigger_value(ce, 0);
                         }),
          pending.end());
      if (pending.empty()) break;

      double best = -kInf;
      for (const auto& p : pending) {
        best = std::max(best, events[p.event].priority);
      }
      std::vector<Pending> group;
      std::vector<Pending> rest;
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
        result_.event_log.push_back(
            {t, events[group[g].event].id, best, round});
      }
      executed += static_cast<int>(group.size());
      if (executed > kEventCascadeLimit) {
        throw Error(ErrorKind::kEvent,
                    "More than " + std::to_string(kEventCascadeLimit) +
                        " events were executed at time " + format_number(t) +
                        "; the events trigger each other indefinitely.",
                    "event", events[group[0].event].id,
                    "Check that event assignments do not re-trigger the "
                    "same events.");
      }
      ++round;
      state_changed_ = true;
      if (m_.is_dae()) {
        stepper_->restart(t, state_);
      }
    }
    if (executed > 0) result_.discontinuities.push_back({t, "event"});
  }
};

}  // namespace

SimulationResult simulate_model(const CompiledModel& model,
                                const ModelSpec& spec,
                                const SimulationOptions& options) {
  if (model.is_dae() && options.solver != "ida") {
    throw Error(ErrorKind::kSolver,
                "Models with algebraic rules require solver = \"ida\".",
                "solver", options.solver);
  }
  Simulation sim(model, spec, options);
  return sim.run();
}

}  // namespace qspforge

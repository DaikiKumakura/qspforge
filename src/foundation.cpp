// Milestone 0 native entry points: SUNDIALS linkage checks and the error
// bridge test hook. All functions here are internal (not exported to users).

#include <cvodes/cvodes.h>
#include <idas/idas.h>
#include <kinsol/kinsol.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sundials/sundials_version.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>

#include <cmath>
#include <cstring>
#include <memory>
#include <string>

#include "native.h"

namespace {

using qspforge::Error;
using qspforge::ErrorKind;

// RAII wrappers for the SUNDIALS objects used by the smoke test.
class Context {
 public:
  Context() : ctx_(nullptr) {
    if (SUNContext_Create(SUN_COMM_NULL, &ctx_) != 0) {
      throw Error(ErrorKind::kSolver, "Failed to create SUNDIALS context.");
    }
  }
  ~Context() { SUNContext_Free(&ctx_); }
  Context(const Context&) = delete;
  Context& operator=(const Context&) = delete;
  SUNContext get() const { return ctx_; }

 private:
  SUNContext ctx_;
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
struct CvodeDeleter {
  void operator()(void* mem) const { CVodeFree(&mem); }
};

using VectorPtr = std::unique_ptr<_generic_N_Vector, VectorDeleter>;
using MatrixPtr = std::unique_ptr<_generic_SUNMatrix, MatrixDeleter>;
using LinSolPtr = std::unique_ptr<_generic_SUNLinearSolver, LinSolDeleter>;
using CvodePtr = std::unique_ptr<void, CvodeDeleter>;

void check_flag(int flag, const char* what) {
  if (flag < 0) {
    throw Error(ErrorKind::kSolver, std::string("SUNDIALS call failed: ") +
                                        what + " (flag " +
                                        std::to_string(flag) + ")");
  }
}

// dy/dt = -k * y
int decay_rhs(sunrealtype, N_Vector y, N_Vector ydot, void* user_data) {
  const double k = *static_cast<double*>(user_data);
  NV_Ith_S(ydot, 0) = -k * NV_Ith_S(y, 0);
  return 0;
}

ErrorKind kind_from_name(const std::string& name) {
  if (name == "generic") return ErrorKind::kGeneric;
  if (name == "validation") return ErrorKind::kValidation;
  if (name == "unit") return ErrorKind::kUnit;
  if (name == "expression") return ErrorKind::kExpression;
  if (name == "solver") return ErrorKind::kSolver;
  if (name == "event") return ErrorKind::kEvent;
  if (name == "backend") return ErrorKind::kBackend;
  if (name == "io") return ErrorKind::kIo;
  throw std::invalid_argument("unknown error kind: " + name);
}

}  // namespace

extern "C" {

// Version string reported by the linked SUNDIALS library.
SEXP qspforge_sundials_version_() {
  return qspforge::guard([&]() -> SEXP {
    char buf[32];
    std::memset(buf, 0, sizeof(buf));
    if (SUNDIALSGetVersion(buf, sizeof(buf)) != 0) {
      throw Error(ErrorKind::kSolver, "SUNDIALSGetVersion failed.");
    }
    return cpp11::as_sexp(static_cast<const char*>(buf));
  });
}

// Integrates dy/dt = -k y, y(0) = y0 to time t_end with CVODES (BDF, dense
// Newton) and returns y(t_end). Used to verify that the vendored solver is
// compiled and linked correctly.
SEXP qspforge_cvodes_decay_(SEXP y0_, SEXP k_, SEXP t_end_, SEXP rtol_,
                            SEXP atol_) {
  return qspforge::guard([&]() -> SEXP {
    const double y0 = cpp11::as_cpp<double>(y0_);
    double k = cpp11::as_cpp<double>(k_);
    const double t_end = cpp11::as_cpp<double>(t_end_);
    const double rtol = cpp11::as_cpp<double>(rtol_);
    const double atol = cpp11::as_cpp<double>(atol_);

    Context ctx;
    VectorPtr y(N_VNew_Serial(1, ctx.get()));
    if (!y) throw Error(ErrorKind::kSolver, "N_VNew_Serial failed.");
    NV_Ith_S(y.get(), 0) = y0;

    CvodePtr mem(CVodeCreate(CV_BDF, ctx.get()));
    if (!mem) throw Error(ErrorKind::kSolver, "CVodeCreate failed.");
    check_flag(CVodeInit(mem.get(), decay_rhs, 0.0, y.get()), "CVodeInit");
    check_flag(CVodeSStolerances(mem.get(), rtol, atol), "CVodeSStolerances");
    check_flag(CVodeSetUserData(mem.get(), &k), "CVodeSetUserData");

    MatrixPtr A(SUNDenseMatrix(1, 1, ctx.get()));
    LinSolPtr LS(SUNLinSol_Dense(y.get(), A.get(), ctx.get()));
    if (!A || !LS)
      throw Error(ErrorKind::kSolver, "Dense solver setup failed.");
    check_flag(CVodeSetLinearSolver(mem.get(), LS.get(), A.get()),
               "CVodeSetLinearSolver");

    sunrealtype t = 0.0;
    check_flag(CVode(mem.get(), t_end, y.get(), &t, CV_NORMAL), "CVode");
    return cpp11::as_sexp(static_cast<double>(NV_Ith_S(y.get(), 0)));
  });
}

// Confirms that IDAS and KINSOL objects can be created (link check).
SEXP qspforge_solver_link_check_() {
  return qspforge::guard([&]() -> SEXP {
    Context ctx;
    void* ida = IDACreate(ctx.get());
    void* kin = KINCreate(ctx.get());
    const bool ok = ida != nullptr && kin != nullptr;
    IDAFree(&ida);
    KINFree(&kin);
    return cpp11::as_sexp(ok);
  });
}

// Test hook: throws a qspforge::Error of the requested kind so the R-side
// condition translation can be tested for every class.
SEXP qspforge_test_throw_(SEXP kind_, SEXP message_) {
  return qspforge::guard([&]() -> SEXP {
    const std::string kind = cpp11::as_cpp<std::string>(kind_);
    const std::string message = cpp11::as_cpp<std::string>(message_);
    throw Error(kind_from_name(kind), message, "parameter", "CL",
                "Check the parameter definition.");
  });
}

}  // extern "C"

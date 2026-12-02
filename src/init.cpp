// Registration of native routines. Entry points are registered by hand so
// that no code generation step is required.

#include <R.h>
#include <R_ext/Rdynload.h>
#include <Rinternals.h>

// Casting through void (*)(void) is exempt from -Wcast-function-type.
#define QSP_CALL(name, n)                                                 \
  {                                                                       \
    #name,                                                                \
        reinterpret_cast<DL_FUNC>(reinterpret_cast<void (*)(void)>(&name)), \
        n                                                                 \
  }

extern "C" {
// foundation.cpp
SEXP qspforge_sundials_version_();
SEXP qspforge_cvodes_decay_(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP qspforge_solver_link_check_();
SEXP qspforge_test_throw_(SEXP, SEXP);
// util/util_entries.cpp
SEXP qspforge_sha256_(SEXP);
SEXP qspforge_jcs_number_(SEXP);
SEXP qspforge_philox_(SEXP, SEXP);
SEXP qspforge_stream_uniforms_(SEXP, SEXP, SEXP, SEXP);
SEXP qspforge_normal_quantile_(SEXP);
// units/units_entries.cpp
SEXP qspforge_unit_info_(SEXP);
SEXP qspforge_unit_factor_(SEXP, SEXP);
SEXP qspforge_unit_combine_(SEXP, SEXP, SEXP);
// expression/expr_entries.cpp
SEXP qspforge_expr_parse_(SEXP);
SEXP qspforge_expr_check_(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP qspforge_expr_eval_(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// model/check_entries.cpp
SEXP qspforge_check_expressions_(SEXP, SEXP, SEXP);
// solver/simulate_entries.cpp
SEXP qspforge_model_rhs_(SEXP, SEXP, SEXP, SEXP);
SEXP qspforge_simulate_(SEXP, SEXP);
SEXP qspforge_simulate_stochastic_(SEXP, SEXP);
SEXP qspforge_poisson_(SEXP, SEXP, SEXP, SEXP);
SEXP qspforge_compile_(SEXP, SEXP);
SEXP qspforge_run_(SEXP, SEXP, SEXP);
SEXP qspforge_run_many_(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP qspforge_sensitivity_(SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef call_entries[] = {
    QSP_CALL(qspforge_sundials_version_, 0),
    QSP_CALL(qspforge_cvodes_decay_, 5),
    QSP_CALL(qspforge_solver_link_check_, 0),
    QSP_CALL(qspforge_test_throw_, 2),
    QSP_CALL(qspforge_sha256_, 1),
    QSP_CALL(qspforge_jcs_number_, 1),
    QSP_CALL(qspforge_philox_, 2),
    QSP_CALL(qspforge_stream_uniforms_, 4),
    QSP_CALL(qspforge_normal_quantile_, 1),
    QSP_CALL(qspforge_unit_info_, 1),
    QSP_CALL(qspforge_unit_factor_, 2),
    QSP_CALL(qspforge_unit_combine_, 3),
    QSP_CALL(qspforge_expr_parse_, 1),
    QSP_CALL(qspforge_expr_check_, 5),
    QSP_CALL(qspforge_expr_eval_, 7),
    QSP_CALL(qspforge_check_expressions_, 3),
    QSP_CALL(qspforge_model_rhs_, 4),
    QSP_CALL(qspforge_simulate_, 2),
    QSP_CALL(qspforge_simulate_stochastic_, 2),
    QSP_CALL(qspforge_poisson_, 4),
    QSP_CALL(qspforge_compile_, 2),
    QSP_CALL(qspforge_run_, 3),
    QSP_CALL(qspforge_run_many_, 5),
    QSP_CALL(qspforge_sensitivity_, 4),
    {NULL, NULL, 0}};

void R_init_qspforge(DllInfo* dll) {
  R_registerRoutines(dll, NULL, call_entries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
}

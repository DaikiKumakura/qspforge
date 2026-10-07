// Guard for native entry points: converts qspforge::Error into a tagged list
// that the R side raises as a classed condition (see errors.h).

#ifndef QSPFORGE_NATIVE_H
#define QSPFORGE_NATIVE_H

// cpp11 headers trigger -Wunused-parameter under -Wextra; silence warnings
// from third-party headers only.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-parameter"
#endif
#include <cpp11.hpp>
#include <cpp11/declarations.hpp>
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

#include "errors.h"

namespace qspforge {

inline SEXP error_to_sexp(const Error& e) {
  using namespace cpp11::literals;
  cpp11::writable::list out(
      {"class"_nm = cpp11::as_sexp(error_kind_class(e.kind())),
       "message"_nm = cpp11::as_sexp(e.what()),
       "component"_nm = cpp11::as_sexp(e.component().c_str()),
       "component_id"_nm = cpp11::as_sexp(e.component_id().c_str()),
       "suggestion"_nm = cpp11::as_sexp(e.suggestion().c_str())});
  out.attr("class") = "qspforge_native_error";
  return out;
}

// Runs `f` and returns its SEXP result. qspforge::Error becomes a tagged
// list; any other C++ exception becomes a plain R error via cpp11.
template <typename F>
SEXP guard(F&& f) {
  BEGIN_CPP11
  try {
    return f();
  } catch (const Error& e) {
    return error_to_sexp(e);
  }
  END_CPP11
}

}  // namespace qspforge

#endif  // QSPFORGE_NATIVE_H

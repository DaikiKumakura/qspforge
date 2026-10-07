// Internal native entry points for the unit system.

#include <string>

#include "native.h"
#include "units/units.h"

namespace {

SEXP unit_info(const qspforge::Unit& u) {
  using namespace cpp11::literals;
  cpp11::writable::integers dims(qspforge::kNumDimensions);
  cpp11::writable::strings dim_names(
      {"mass", "substance", "item", "length", "time"});
  for (int i = 0; i < qspforge::kNumDimensions; ++i) {
    dims[i] = u.dimensions()[i];
  }
  dims.names() = dim_names;
  return cpp11::writable::list(
      {"display"_nm = cpp11::as_sexp(u.to_string().c_str()),
       "dimensions"_nm = dims,
       "dimension"_nm = cpp11::as_sexp(u.dimension_string().c_str()),
       "category"_nm =
           cpp11::as_sexp(qspforge::unit_category_name(u.category())),
       "scale"_nm = cpp11::as_sexp(u.scale_value())});
}

}  // namespace

extern "C" {

SEXP qspforge_unit_info_(SEXP text_) {
  return qspforge::guard([&]() -> SEXP {
    const std::string text = cpp11::as_cpp<std::string>(text_);
    return unit_info(qspforge::Unit::parse(text));
  });
}

SEXP qspforge_unit_factor_(SEXP from_, SEXP to_) {
  return qspforge::guard([&]() -> SEXP {
    const qspforge::Unit from =
        qspforge::Unit::parse(cpp11::as_cpp<std::string>(from_));
    const qspforge::Unit to =
        qspforge::Unit::parse(cpp11::as_cpp<std::string>(to_));
    return cpp11::as_sexp(qspforge::conversion_factor(from, to));
  });
}

// op: "*" or "/". Returns the unit information of a op b.
SEXP qspforge_unit_combine_(SEXP a_, SEXP op_, SEXP b_) {
  return qspforge::guard([&]() -> SEXP {
    const qspforge::Unit a =
        qspforge::Unit::parse(cpp11::as_cpp<std::string>(a_));
    const qspforge::Unit b =
        qspforge::Unit::parse(cpp11::as_cpp<std::string>(b_));
    const std::string op = cpp11::as_cpp<std::string>(op_);
    if (op == "*") return unit_info(a * b);
    if (op == "/") return unit_info(a / b);
    throw qspforge::Error(qspforge::ErrorKind::kGeneric,
                          "op must be '*' or '/'.");
  });
}

}  // extern "C"

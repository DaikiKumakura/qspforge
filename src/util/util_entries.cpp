// Internal native entry points for utility routines (hash, JSON numbers,
// random streams). Not part of the public API.

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include "native.h"
#include "util/jcs.h"
#include "util/random.h"
#include "util/sha256.h"

namespace {

using qspforge::Error;
using qspforge::ErrorKind;

std::uint32_t as_uint32(double x, const char* what) {
  if (!std::isfinite(x) || x < 0 || x > 4294967295.0 || std::floor(x) != x) {
    throw Error(ErrorKind::kGeneric,
                std::string(what) +
                    " must be an integer between 0 and 4294967295.");
  }
  return static_cast<std::uint32_t>(x);
}

}  // namespace

extern "C" {

SEXP qspforge_sha256_(SEXP bytes) {
  return qspforge::guard([&]() -> SEXP {
    if (TYPEOF(bytes) != RAWSXP) {
      throw Error(ErrorKind::kGeneric, "bytes must be a raw vector.");
    }
    const std::string hex = qspforge::sha256_hex(
        RAW(bytes), static_cast<std::size_t>(Rf_xlength(bytes)));
    return cpp11::as_sexp(hex.c_str());
  });
}

SEXP qspforge_jcs_number_(SEXP x_) {
  return qspforge::guard([&]() -> SEXP {
    cpp11::doubles x(x_);
    cpp11::writable::strings out(x.size());
    for (R_xlen_t i = 0; i < x.size(); ++i) {
      out[i] = qspforge::jcs_number(x[i]);
    }
    return out;
  });
}

SEXP qspforge_philox_(SEXP counter_, SEXP key_) {
  return qspforge::guard([&]() -> SEXP {
    cpp11::doubles counter(counter_);
    cpp11::doubles key(key_);
    if (counter.size() != 4 || key.size() != 2) {
      throw Error(ErrorKind::kGeneric,
                  "counter must have length 4 and key length 2.");
    }
    qspforge::PhiloxBlock c;
    for (int i = 0; i < 4; ++i) c[i] = as_uint32(counter[i], "counter");
    const qspforge::PhiloxKey k = {as_uint32(key[0], "key"),
                                   as_uint32(key[1], "key")};
    const qspforge::PhiloxBlock out = qspforge::philox4x32_10(c, k);
    cpp11::writable::doubles result(4);
    for (int i = 0; i < 4; ++i) result[i] = static_cast<double>(out[i]);
    return result;
  });
}

SEXP qspforge_stream_uniforms_(SEXP seed_, SEXP subject_, SEXP purpose_,
                               SEXP n_) {
  return qspforge::guard([&]() -> SEXP {
    const std::uint32_t seed = as_uint32(cpp11::as_cpp<double>(seed_), "seed");
    const std::uint32_t subject =
        as_uint32(cpp11::as_cpp<double>(subject_), "subject");
    const std::uint32_t purpose =
        as_uint32(cpp11::as_cpp<double>(purpose_), "purpose");
    if (purpose < 1 || purpose > 5) {
      throw Error(ErrorKind::kGeneric, "purpose must be between 1 and 5.");
    }
    const double n = cpp11::as_cpp<double>(n_);
    if (!std::isfinite(n) || n < 0 || std::floor(n) != n) {
      throw Error(ErrorKind::kGeneric, "n must be a non-negative integer.");
    }
    const R_xlen_t count = static_cast<R_xlen_t>(n);
    cpp11::writable::doubles out(count);
    for (R_xlen_t i = 0; i < count; ++i) {
      out[i] = qspforge::stream_uniform(
          seed, subject, static_cast<qspforge::RandomPurpose>(purpose),
          static_cast<std::uint64_t>(i));
    }
    return out;
  });
}

SEXP qspforge_normal_quantile_(SEXP p_) {
  return qspforge::guard([&]() -> SEXP {
    cpp11::doubles p(p_);
    cpp11::writable::doubles out(p.size());
    for (R_xlen_t i = 0; i < p.size(); ++i) {
      if (!(p[i] > 0.0 && p[i] < 1.0)) {
        throw Error(ErrorKind::kGeneric, "p must be in the open interval (0, 1).");
      }
      out[i] = qspforge::normal_quantile(p[i]);
    }
    return out;
  });
}

}  // extern "C"

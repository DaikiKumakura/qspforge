#include "util/jcs.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "errors.h"

namespace qspforge {

namespace {

// Finds the shortest digit string s (no leading/trailing zeros) and decimal
// exponent n such that 0.s x 10^n == x, for finite x > 0. The digits are the
// correctly rounded `%.*e` output at the smallest precision that round-trips
// through strtod, i.e. the closest shortest representation.
void shortest_digits(double x, std::string& digits, int& n) {
  char buf[64];
  for (int precision = 1; precision <= 17; ++precision) {
    std::snprintf(buf, sizeof(buf), "%.*e", precision - 1, x);
    if (std::strtod(buf, nullptr) == x || precision == 17) {
      break;
    }
  }
  // buf has the form d[.ddd]e[+-]XX
  std::string text(buf);
  const std::size_t e_pos = text.find('e');
  std::string mantissa = text.substr(0, e_pos);
  const int exponent = std::atoi(text.c_str() + e_pos + 1);
  digits.clear();
  for (char c : mantissa) {
    if (c != '.') digits.push_back(c);
  }
  while (digits.size() > 1 && digits.back() == '0') {
    digits.pop_back();
  }
  // mantissa d.ddd x 10^exponent == 0.dddd x 10^(exponent + 1)
  n = exponent + 1;
}

}  // namespace

std::string jcs_number(double x) {
  if (!std::isfinite(x)) {
    throw Error(ErrorKind::kIo,
                "Non-finite numbers cannot be written to JSON.");
  }
  if (x == 0.0) {
    return "0";  // also for -0
  }
  if (x < 0.0) {
    return "-" + jcs_number(-x);
  }

  std::string s;
  int n = 0;
  shortest_digits(x, s, n);
  const int k = static_cast<int>(s.size());

  if (k <= n && n <= 21) {
    return s + std::string(static_cast<std::size_t>(n - k), '0');
  }
  if (0 < n && n <= 21) {
    return s.substr(0, static_cast<std::size_t>(n)) + "." +
           s.substr(static_cast<std::size_t>(n));
  }
  if (-6 < n && n <= 0) {
    return "0." + std::string(static_cast<std::size_t>(-n), '0') + s;
  }
  const int e = n - 1;
  const std::string exp_part =
      std::string("e") + (e >= 0 ? "+" : "-") + std::to_string(std::abs(e));
  if (k == 1) {
    return s + exp_part;
  }
  return s.substr(0, 1) + "." + s.substr(1) + exp_part;
}

}  // namespace qspforge

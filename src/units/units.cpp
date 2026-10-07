#include "units/units.h"

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <string>

#include "errors.h"

namespace qspforge {

namespace {

struct UnitDefinition {
  const char* symbol;
  DimensionVector dims;
  ScaleVector scale;  // 2, 3, 5, 7
};

// Base units: g, mol, item, m, s. Decimal prefix 10^k = 2^k 5^k.
const UnitDefinition kUnitTable[] = {
    // mass
    {"kg", {1, 0, 0, 0, 0}, {3, 0, 3, 0}},
    {"g", {1, 0, 0, 0, 0}, {0, 0, 0, 0}},
    {"mg", {1, 0, 0, 0, 0}, {-3, 0, -3, 0}},
    {"ug", {1, 0, 0, 0, 0}, {-6, 0, -6, 0}},
    {"ng", {1, 0, 0, 0, 0}, {-9, 0, -9, 0}},
    {"pg", {1, 0, 0, 0, 0}, {-12, 0, -12, 0}},
    // substance
    {"mol", {0, 1, 0, 0, 0}, {0, 0, 0, 0}},
    {"mmol", {0, 1, 0, 0, 0}, {-3, 0, -3, 0}},
    {"umol", {0, 1, 0, 0, 0}, {-6, 0, -6, 0}},
    {"nmol", {0, 1, 0, 0, 0}, {-9, 0, -9, 0}},
    {"pmol", {0, 1, 0, 0, 0}, {-12, 0, -12, 0}},
    {"fmol", {0, 1, 0, 0, 0}, {-15, 0, -15, 0}},
    // volume (litre = 10^-3 m^3)
    {"L", {0, 0, 0, 3, 0}, {-3, 0, -3, 0}},
    {"dL", {0, 0, 0, 3, 0}, {-4, 0, -4, 0}},
    {"mL", {0, 0, 0, 3, 0}, {-6, 0, -6, 0}},
    {"uL", {0, 0, 0, 3, 0}, {-9, 0, -9, 0}},
    // length
    {"m", {0, 0, 0, 1, 0}, {0, 0, 0, 0}},
    {"cm", {0, 0, 0, 1, 0}, {-2, 0, -2, 0}},
    {"mm", {0, 0, 0, 1, 0}, {-3, 0, -3, 0}},
    // time
    {"s", {0, 0, 0, 0, 1}, {0, 0, 0, 0}},
    {"min", {0, 0, 0, 0, 1}, {2, 1, 1, 0}},    // 60
    {"h", {0, 0, 0, 0, 1}, {4, 2, 2, 0}},      // 3600
    {"day", {0, 0, 0, 0, 1}, {7, 3, 2, 0}},    // 86400
    {"week", {0, 0, 0, 0, 1}, {7, 3, 2, 1}},   // 604800
    // count
    {"item", {0, 0, 1, 0, 0}, {0, 0, 0, 0}},
};

const UnitDefinition* find_unit(const std::string& symbol) {
  for (const auto& def : kUnitTable) {
    if (symbol == def.symbol) return &def;
  }
  return nullptr;
}

const char* kDimensionNames[kNumDimensions] = {"mass", "substance", "item",
                                               "length", "time"};

[[noreturn]] void unit_error(const std::string& text,
                             const std::string& detail,
                             const std::string& suggestion = "") {
  throw Error(ErrorKind::kUnit,
              "Invalid unit '" + text + "': " + detail + ".", "unit", "",
              suggestion);
}

// Recursive-descent parser for
//   unit := term (('*' | '/') term)*
//   term := '1' | '(' unit ')' | symbol [('^' ['-'] digits) | digits]
class UnitParser {
 public:
  explicit UnitParser(const std::string& text) : text_(text), pos_(0) {}

  Unit parse() {
    if (text_.empty()) unit_error(text_, "the unit is empty");
    Unit result = parse_unit();
    if (pos_ != text_.size()) {
      unit_error(text_, "unexpected character '" +
                            std::string(1, text_[pos_]) + "' at position " +
                            std::to_string(pos_ + 1));
    }
    return result;
  }

 private:
  const std::string& text_;
  std::size_t pos_;

  bool at_end() const { return pos_ >= text_.size(); }
  char peek() const { return at_end() ? '\0' : text_[pos_]; }

  Unit parse_unit() {
    Unit result = parse_term();
    while (!at_end() && (peek() == '*' || peek() == '/')) {
      const char op = text_[pos_++];
      Unit rhs = parse_term();
      result = (op == '*') ? result * rhs : result / rhs;
    }
    return result;
  }

  int parse_digits() {
    const std::size_t start = pos_;
    while (!at_end() && std::isdigit(static_cast<unsigned char>(peek()))) {
      ++pos_;
    }
    if (pos_ == start) {
      unit_error(text_, "expected an integer exponent at position " +
                            std::to_string(start + 1));
    }
    const std::string digits = text_.substr(start, pos_ - start);
    if (digits.size() > 3) unit_error(text_, "exponent is too large");
    return std::atoi(digits.c_str());
  }

  Unit parse_term() {
    if (at_end()) {
      unit_error(text_, "expected a unit symbol at the end");
    }
    const char c = peek();
    if (c == '(') {
      ++pos_;
      Unit inner = parse_unit();
      if (peek() != ')') unit_error(text_, "missing ')'");
      ++pos_;
      return inner;
    }
    if (c == '1') {
      ++pos_;
      if (!at_end() && std::isdigit(static_cast<unsigned char>(peek()))) {
        unit_error(text_, "numbers other than 1 are not units");
      }
      return Unit();
    }
    if (!std::isalpha(static_cast<unsigned char>(c))) {
      if (std::isspace(static_cast<unsigned char>(c))) {
        unit_error(text_, "spaces are not allowed in units");
      }
      unit_error(text_, "unexpected character '" + std::string(1, c) +
                            "' at position " + std::to_string(pos_ + 1));
    }
    const std::size_t start = pos_;
    while (!at_end() && std::isalpha(static_cast<unsigned char>(peek()))) {
      ++pos_;
    }
    const std::string symbol = text_.substr(start, pos_ - start);
    const UnitDefinition* def = find_unit(symbol);
    if (def == nullptr) {
      unit_error(text_, "unknown unit symbol '" + symbol + "'",
                 "Recognised units: " + known_unit_symbols() +
                     ". Units are case-sensitive.");
    }
    int exponent = 1;
    if (peek() == '^') {
      ++pos_;
      int sign = 1;
      if (peek() == '-') {
        sign = -1;
        ++pos_;
      }
      exponent = sign * parse_digits();
    } else if (std::isdigit(static_cast<unsigned char>(peek()))) {
      exponent = parse_digits();
    }
    if (exponent == 0) unit_error(text_, "exponent 0 is not allowed");

    return Unit::symbol_unit(def->symbol, def->dims, def->scale)
        .pow(exponent);
  }
};

}  // namespace

Unit::Unit() : dims_{}, scale_{}, symbols_{} {}

Unit Unit::parse(const std::string& text) { return UnitParser(text).parse(); }

Unit Unit::symbol_unit(const std::string& symbol, const DimensionVector& dims,
                       const ScaleVector& scale) {
  Unit u;
  u.dims_ = dims;
  u.scale_ = scale;
  u.symbols_.emplace_back(symbol, 1);
  return u;
}

void Unit::add_symbol(const std::string& symbol, int exponent) {
  for (auto it = symbols_.begin(); it != symbols_.end(); ++it) {
    if (it->first == symbol) {
      it->second += exponent;
      if (it->second == 0) symbols_.erase(it);
      return;
    }
  }
  symbols_.emplace_back(symbol, exponent);
}

Unit Unit::operator*(const Unit& other) const {
  Unit out = *this;
  for (int i = 0; i < kNumDimensions; ++i) out.dims_[i] += other.dims_[i];
  for (int i = 0; i < 4; ++i) out.scale_[i] += other.scale_[i];
  for (const auto& sym : other.symbols_) out.add_symbol(sym.first, sym.second);
  return out;
}

Unit Unit::operator/(const Unit& other) const {
  return *this * other.pow(-1);
}

Unit Unit::pow(int exponent) const {
  Unit out;
  for (int i = 0; i < kNumDimensions; ++i) out.dims_[i] = dims_[i] * exponent;
  for (int i = 0; i < 4; ++i) out.scale_[i] = scale_[i] * exponent;
  if (exponent != 0) {
    for (const auto& sym : symbols_) {
      out.symbols_.emplace_back(sym.first, sym.second * exponent);
    }
  }
  return out;
}

Unit Unit::sqrt_of(const Unit& u) {
  Unit out;
  for (int i = 0; i < kNumDimensions; ++i) out.dims_[i] = u.dims_[i] / 2;
  for (int i = 0; i < 4; ++i) out.scale_[i] = u.scale_[i] / 2;
  bool all_even = true;
  for (const auto& sym : u.symbols_) {
    if (sym.second % 2 != 0) all_even = false;
  }
  if (all_even) {
    for (const auto& sym : u.symbols_) {
      out.symbols_.emplace_back(sym.first, sym.second / 2);
    }
  } else {
    out.symbols_.emplace_back("sqrt(" + u.to_string() + ")", 1);
  }
  return out;
}

bool Unit::is_dimensionless() const {
  for (int d : dims_) {
    if (d != 0) return false;
  }
  return true;
}

double Unit::scale_value() const { return scale_to_double(scale_); }

UnitCategory Unit::category() const {
  if (is_dimensionless()) return UnitCategory::kDimensionless;
  const DimensionVector& d = dims_;
  const bool no_length_time = d[kLength] == 0 && d[kTime] == 0;
  const int amount_kinds =
      (d[kMass] != 0) + (d[kSubstance] != 0) + (d[kItem] != 0);
  const bool single_amount =
      amount_kinds == 1 && (d[kMass] == 1 || d[kSubstance] == 1 ||
                            d[kItem] == 1);
  if (single_amount && no_length_time) return UnitCategory::kAmount;
  if (single_amount && d[kLength] == -3 && d[kTime] == 0) {
    return UnitCategory::kConcentration;
  }
  if (amount_kinds == 0 && d[kLength] == 3 && d[kTime] == 0) {
    return UnitCategory::kVolume;
  }
  if (amount_kinds == 0 && d[kLength] == 0 && d[kTime] == 1) {
    return UnitCategory::kTime;
  }
  return UnitCategory::kOther;
}

std::string Unit::to_string() const {
  std::string numerator;
  std::string denominator;
  for (const auto& sym : symbols_) {
    const int e = sym.second;
    std::string term = sym.first;
    if (std::abs(e) != 1) term += "^" + std::to_string(std::abs(e));
    if (e > 0) {
      if (!numerator.empty()) numerator += "*";
      numerator += term;
    } else {
      denominator += "/" + term;
    }
  }
  if (numerator.empty()) numerator = "1";
  return numerator + denominator;
}

std::string Unit::dimension_string() const {
  std::string numerator;
  std::string denominator;
  for (int i = 0; i < kNumDimensions; ++i) {
    const int e = dims_[i];
    if (e == 0) continue;
    std::string term = kDimensionNames[i];
    if (std::abs(e) != 1) term += "^" + std::to_string(std::abs(e));
    if (e > 0) {
      if (!numerator.empty()) numerator += "*";
      numerator += term;
    } else {
      denominator += "/" + term;
    }
  }
  if (numerator.empty()) numerator = denominator.empty() ? "dimensionless" : "1";
  return numerator + denominator;
}

double scale_to_double(const ScaleVector& scale) {
  static const double kPrimes[4] = {2.0, 3.0, 5.0, 7.0};
  double numerator = 1.0;
  double denominator = 1.0;
  for (int i = 0; i < 4; ++i) {
    const int e = scale[i];
    for (int k = 0; k < std::abs(e); ++k) {
      if (e > 0) {
        numerator *= kPrimes[i];
      } else {
        denominator *= kPrimes[i];
      }
    }
  }
  return numerator / denominator;
}

double conversion_factor(const Unit& from, const Unit& to) {
  if (!from.same_dimension(to)) {
    throw Error(ErrorKind::kUnit,
                "Cannot convert '" + from.to_string() + "' (" +
                    from.dimension_string() + ") to '" + to.to_string() +
                    "' (" + to.dimension_string() + ").",
                "unit");
  }
  ScaleVector diff;
  for (int i = 0; i < 4; ++i) diff[i] = from.scale()[i] - to.scale()[i];
  return scale_to_double(diff);
}

const char* unit_category_name(UnitCategory category) {
  switch (category) {
    case UnitCategory::kDimensionless:
      return "dimensionless";
    case UnitCategory::kAmount:
      return "amount";
    case UnitCategory::kVolume:
      return "volume";
    case UnitCategory::kTime:
      return "time";
    case UnitCategory::kConcentration:
      return "concentration";
    case UnitCategory::kOther:
      return "other";
  }
  return "other";
}

std::string known_unit_symbols() {
  std::string out;
  for (const auto& def : kUnitTable) {
    if (!out.empty()) out += ", ";
    out += def.symbol;
  }
  return out + ", 1";
}

}  // namespace qspforge

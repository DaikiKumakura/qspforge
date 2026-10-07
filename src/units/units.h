// Unit system (spec 02 §2.10, D-020, D-021).
//
// A Unit carries
//   - dimension exponents over the base dimensions
//     mass, substance, item, length, time;
//   - an exact scale relative to the base units (g, mol, item, m, s),
//     stored as integer exponents of the primes 2, 3, 5, 7 (every recognised
//     unit has such a scale, e.g. h = 3600 = 2^4 3^2 5^2, mg = 2^-3 5^-3);
//   - the symbol exponents as written, used only for display.
// Conversion factors are therefore exact up to a single final rounding.

#ifndef QSPFORGE_UNITS_UNITS_H
#define QSPFORGE_UNITS_UNITS_H

#include <array>
#include <string>
#include <utility>
#include <vector>

namespace qspforge {

enum Dimension { kMass = 0, kSubstance, kItem, kLength, kTime, kNumDimensions };

using DimensionVector = std::array<int, kNumDimensions>;
using ScaleVector = std::array<int, 4>;  // exponents of 2, 3, 5, 7

enum class UnitCategory {
  kDimensionless,
  kAmount,         // mass, substance or item
  kVolume,         // length^3
  kTime,           // time
  kConcentration,  // amount / volume
  kOther
};

class Unit {
 public:
  Unit();  // dimensionless "1"

  static Unit parse(const std::string& text);  // throws Error (unit)

  // A single recognised symbol with its table entry (used by the parser).
  static Unit symbol_unit(const std::string& symbol,
                          const DimensionVector& dims,
                          const ScaleVector& scale);

  const DimensionVector& dimensions() const { return dims_; }
  const ScaleVector& scale() const { return scale_; }

  // Scale relative to base units as a double (single rounding).
  double scale_value() const;

  bool same_dimension(const Unit& other) const { return dims_ == other.dims_; }
  bool is_dimensionless() const;
  UnitCategory category() const;

  Unit operator*(const Unit& other) const;
  Unit operator/(const Unit& other) const;
  Unit pow(int exponent) const;

  // Square root; requires even dimension and scale exponents (checked by the
  // caller). Display uses halved symbol exponents when possible.
  static Unit sqrt_of(const Unit& u);

  // Display string built from the written symbols, e.g. "mg*mL/L".
  std::string to_string() const;

  // Human-readable dimension, e.g. "mass/length^3".
  std::string dimension_string() const;

 private:
  DimensionVector dims_;
  ScaleVector scale_;
  std::vector<std::pair<std::string, int>> symbols_;  // insertion order

  void add_symbol(const std::string& symbol, int exponent);
};

// Factor f such that value_in_to = f * value_in_from. Throws Error (unit)
// when the dimensions differ.
double conversion_factor(const Unit& from, const Unit& to);

// Exact factor between two scales: 2^a 3^b 5^c 7^d.
double scale_to_double(const ScaleVector& scale);

const char* unit_category_name(UnitCategory category);

// Comma-separated list of recognised unit symbols (for error suggestions).
std::string known_unit_symbols();

}  // namespace qspforge

#endif  // QSPFORGE_UNITS_UNITS_H

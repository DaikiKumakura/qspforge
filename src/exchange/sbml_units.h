// Conversion between SBML unit definitions and qspforge unit strings
// (spec 05 §5.3.2-5.3.3).

#ifndef QSPFORGE_EXCHANGE_SBML_UNITS_H
#define QSPFORGE_EXCHANGE_SBML_UNITS_H

#include <sbml/SBMLTypes.h>

#include <string>

namespace qspforge {

// qspforge unit string for an SBML unit reference: a built-in unit kind
// name, "dimensionless", or the id of a unitDefinition in `model`.
// Throws Error (unit) if the definition cannot be expressed with the
// recognised units (spec 02 §2.10).
std::string sbml_unit_to_string(const Model& model, const std::string& name);

// SBML unit definition for a qspforge unit string, as a list of
// (kind, exponent, scale, multiplier) components.
struct SbmlUnitComponent {
  UnitKind_t kind;
  int exponent;
  int scale;
  double multiplier;
};
std::vector<SbmlUnitComponent> string_to_sbml_units(const std::string& unit);

}  // namespace qspforge

#endif  // QSPFORGE_EXCHANGE_SBML_UNITS_H

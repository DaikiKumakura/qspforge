#include "exchange/sbml_units.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <vector>

#include "errors.h"
#include "units/units.h"

namespace qspforge {

namespace {

// A recognised qspforge unit symbol and its SBML form. `base_kind` and
// `factor` give the unit relative to the canonical base kind (gram, mole,
// litre, metre, second, item); `out_*` is how it is written to SBML.
struct SymbolForm {
  const char* symbol;
  UnitKind_t base_kind;
  double factor;
  UnitKind_t out_kind;
  int out_scale;
  double out_multiplier;
};

const SymbolForm kForms[] = {
    {"kg", UNIT_KIND_GRAM, 1e3, UNIT_KIND_KILOGRAM, 0, 1.0},
    {"g", UNIT_KIND_GRAM, 1.0, UNIT_KIND_GRAM, 0, 1.0},
    {"mg", UNIT_KIND_GRAM, 1e-3, UNIT_KIND_GRAM, -3, 1.0},
    {"ug", UNIT_KIND_GRAM, 1e-6, UNIT_KIND_GRAM, -6, 1.0},
    {"ng", UNIT_KIND_GRAM, 1e-9, UNIT_KIND_GRAM, -9, 1.0},
    {"pg", UNIT_KIND_GRAM, 1e-12, UNIT_KIND_GRAM, -12, 1.0},
    {"mol", UNIT_KIND_MOLE, 1.0, UNIT_KIND_MOLE, 0, 1.0},
    {"mmol", UNIT_KIND_MOLE, 1e-3, UNIT_KIND_MOLE, -3, 1.0},
    {"umol", UNIT_KIND_MOLE, 1e-6, UNIT_KIND_MOLE, -6, 1.0},
    {"nmol", UNIT_KIND_MOLE, 1e-9, UNIT_KIND_MOLE, -9, 1.0},
    {"pmol", UNIT_KIND_MOLE, 1e-12, UNIT_KIND_MOLE, -12, 1.0},
    {"fmol", UNIT_KIND_MOLE, 1e-15, UNIT_KIND_MOLE, -15, 1.0},
    {"L", UNIT_KIND_LITRE, 1.0, UNIT_KIND_LITRE, 0, 1.0},
    {"dL", UNIT_KIND_LITRE, 1e-1, UNIT_KIND_LITRE, -1, 1.0},
    {"mL", UNIT_KIND_LITRE, 1e-3, UNIT_KIND_LITRE, -3, 1.0},
    {"uL", UNIT_KIND_LITRE, 1e-6, UNIT_KIND_LITRE, -6, 1.0},
    {"m", UNIT_KIND_METRE, 1.0, UNIT_KIND_METRE, 0, 1.0},
    {"cm", UNIT_KIND_METRE, 1e-2, UNIT_KIND_METRE, -2, 1.0},
    {"mm", UNIT_KIND_METRE, 1e-3, UNIT_KIND_METRE, -3, 1.0},
    {"s", UNIT_KIND_SECOND, 1.0, UNIT_KIND_SECOND, 0, 1.0},
    {"min", UNIT_KIND_SECOND, 60.0, UNIT_KIND_SECOND, 0, 60.0},
    {"h", UNIT_KIND_SECOND, 3600.0, UNIT_KIND_SECOND, 0, 3600.0},
    {"day", UNIT_KIND_SECOND, 86400.0, UNIT_KIND_SECOND, 0, 86400.0},
    {"week", UNIT_KIND_SECOND, 604800.0, UNIT_KIND_SECOND, 0, 604800.0},
    {"item", UNIT_KIND_ITEM, 1.0, UNIT_KIND_ITEM, 0, 1.0},
};

bool close(double a, double b) {
  return std::fabs(a - b) <= 1e-9 * std::max(std::fabs(a), std::fabs(b));
}

[[noreturn]] void cannot(const std::string& name, const std::string& why) {
  throw Error(ErrorKind::kUnit,
              "The SBML unit '" + name +
                  "' cannot be expressed with the units recognised by "
                  "qspforge: " + why + ".",
              "unit", name, "Recognised units: " + known_unit_symbols() + ".");
}

// Canonical base kind and the factor of that kind relative to the base.
UnitKind_t canonical(UnitKind_t kind, double& kind_factor) {
  kind_factor = 1.0;
  switch (kind) {
    case UNIT_KIND_KILOGRAM:
      kind_factor = 1e3;
      return UNIT_KIND_GRAM;
    case UNIT_KIND_LITER:
      return UNIT_KIND_LITRE;
    case UNIT_KIND_METER:
      return UNIT_KIND_METRE;
    default:
      return kind;
  }
}

// One SBML <unit> as (qspforge symbol, exponent); symbol "" for
// dimensionless components.
std::pair<std::string, int> component_symbol(const ::Unit* u,
                                             const std::string& name) {
  double kind_factor;
  const UnitKind_t kind = canonical(u->getKind(), kind_factor);
  const double exponent = u->getExponentAsDouble();
  if (exponent != std::floor(exponent) || std::fabs(exponent) > 12) {
    cannot(name, "non-integer or too large exponent");
  }
  if (kind == UNIT_KIND_DIMENSIONLESS) return {"", 0};
  const double factor =
      kind_factor * u->getMultiplier() * std::pow(10.0, u->getScale());
  for (const auto& form : kForms) {
    if (form.base_kind == kind && close(form.factor, factor)) {
      return {form.symbol, static_cast<int>(exponent)};
    }
  }
  cannot(name, std::string("no recognised unit for kind '") +
                   UnitKind_toString(u->getKind()) + "' with multiplier " +
                   std::to_string(u->getMultiplier()) + " and scale " +
                   std::to_string(u->getScale()));
}

std::string join_terms(const std::vector<std::pair<std::string, int>>& terms) {
  std::map<std::string, int> merged;
  std::vector<std::string> order;
  for (const auto& t : terms) {
    if (t.first.empty() || t.second == 0) continue;
    if (!merged.count(t.first)) order.push_back(t.first);
    merged[t.first] += t.second;
  }
  std::string numerator, denominator;
  for (const auto& sym : order) {
    const int e = merged[sym];
    if (e == 0) continue;
    std::string term = sym;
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

}  // namespace

std::string sbml_unit_to_string(const Model& model, const std::string& name) {
  if (name.empty()) {
    throw Error(ErrorKind::kUnit, "An SBML element has no units.", "unit", "");
  }
  if (name == "dimensionless") return "1";
  const UnitKind_t kind = UnitKind_forName(name.c_str());
  if (kind != UNIT_KIND_INVALID) {
    if (kind == UNIT_KIND_DIMENSIONLESS) return "1";
    ::Unit u(model.getLevel(), model.getVersion());
    u.setKind(kind);
    u.setExponent(1.0);
    u.setScale(0);
    u.setMultiplier(1.0);
    return join_terms({component_symbol(&u, name)});
  }
  const UnitDefinition* def = model.getUnitDefinition(name);
  if (def == nullptr) {
    throw Error(ErrorKind::kUnit,
                "The unit '" + name +
                    "' is neither a built-in SBML unit nor a unitDefinition "
                    "of the model.",
                "unit", name);
  }
  std::vector<std::pair<std::string, int>> terms;
  for (unsigned int i = 0; i < def->getNumUnits(); ++i) {
    terms.push_back(component_symbol(def->getUnit(i), name));
  }
  return join_terms(terms);
}

std::vector<SbmlUnitComponent> string_to_sbml_units(const std::string& unit) {
  const qspforge::Unit parsed = qspforge::Unit::parse(unit);
  const std::string text = parsed.to_string();  // e.g. "mg*mL/L/h^2"
  std::vector<SbmlUnitComponent> out;
  std::size_t pos = 0;
  int sign = 1;
  while (pos <= text.size()) {
    const std::size_t end = text.find_first_of("*/", pos);
    const std::string term =
        text.substr(pos, end == std::string::npos ? end : end - pos);
    if (!term.empty() && term != "1") {
      std::string symbol = term;
      int exponent = 1;
      const std::size_t caret = term.find('^');
      if (caret != std::string::npos) {
        symbol = term.substr(0, caret);
        exponent = std::atoi(term.c_str() + caret + 1);
      }
      const SymbolForm* found = nullptr;
      for (const auto& form : kForms) {
        if (symbol == form.symbol) found = &form;
      }
      if (found == nullptr) {
        throw Error(ErrorKind::kUnit,
                    "The unit '" + unit + "' cannot be written to SBML.",
                    "unit", unit);
      }
      out.push_back({found->out_kind, sign * exponent, found->out_scale,
                     found->out_multiplier});
    }
    if (end == std::string::npos) break;
    sign = text[end] == '/' ? -1 : 1;
    pos = end + 1;
  }
  return out;
}

}  // namespace qspforge

// Symbol resolution, type checking and unit checking (spec 02 §2.10-2.11).
//
// The checker returns a copy of the AST in which every unit conversion is an
// explicit kConvert node, so later stages never deal with units.

#ifndef QSPFORGE_EXPRESSION_CHECK_H
#define QSPFORGE_EXPRESSION_CHECK_H

#include <map>
#include <string>
#include <vector>

#include "expression/ast.h"
#include "units/units.h"

namespace qspforge {

enum class SymbolKind {
  kCompartment,
  kSpecies,
  kState,
  kParameter,
  kObservable
};

const char* symbol_kind_name(SymbolKind kind);

struct SymbolEntry {
  SymbolKind kind;
  Unit unit;         // value unit (species: concentration unit)
  Unit amount_unit;  // species only
};

using SymbolTable = std::map<std::string, SymbolEntry>;

struct CheckContext {
  const SymbolTable* symbols = nullptr;
  Unit time_unit;
  bool allow_observables = false;
  // Lenient (unit_check = "report"): unit mismatches are recorded in
  // CheckedExpression::unit_notes instead of thrown, and no conversion
  // factor is inserted between quantities of different dimension.
  bool lenient = false;
};

struct UnitConversion {
  std::string from;
  std::string to;
  double factor;
};

struct SymbolUse {
  std::string name;
  bool amount;  // used as amount(name)
};

struct CheckedExpression {
  AstPtr ast;
  bool boolean = false;
  Unit unit;
  bool constant = false;  // the whole expression is built only from numbers
  std::vector<SymbolUse> symbols;
  std::vector<UnitConversion> conversions;
  std::vector<std::string> unit_notes;  // lenient mode only
};

// Checks a parsed expression. Throws Error (expression or unit).
CheckedExpression check_expression(const std::string& source,
                                   const AstNode& ast,
                                   const CheckContext& context);

// Requires a numeric expression whose unit can be converted to `expected`
// and inserts the final conversion. An expression built only from numbers
// is read in `expected` (spec D-022). `what` describes the expression for
// messages.
void coerce_to_unit(CheckedExpression& expr, const Unit& expected,
                    const std::string& source, const std::string& what,
                    bool lenient = false);

// Requires a boolean expression.
void require_boolean(const CheckedExpression& expr, const std::string& source,
                     const std::string& what);

}  // namespace qspforge

#endif  // QSPFORGE_EXPRESSION_CHECK_H

// Conversion of SBML MathML (libSBML ASTNode) to qspforge expression text
// and back (spec 05 §5.3.2-5.3.3).

#ifndef QSPFORGE_EXCHANGE_SBML_MATH_H
#define QSPFORGE_EXCHANGE_SBML_MATH_H

#include <sbml/SBMLTypes.h>

#include <functional>
#include <set>
#include <string>

#include "expression/ast.h"

namespace qspforge {

// How SBML symbols map to expression symbols (reader).
struct ReadContext {
  // Species with hasOnlySubstanceUnits = true: their symbol means amount.
  std::set<std::string> amount_species;
};

// SBML math -> qspforge expression. Throws Error (expression) for
// unsupported constructs (trigonometric functions, delay, rateOf, ...).
std::string sbml_math_to_expression(const ASTNode* node,
                                    const ReadContext& context,
                                    const std::string& where);

// How expression symbols map to SBML symbols (writer).
struct WriteContext {
  // species id -> compartment id
  std::function<bool(const std::string&)> is_species;
  std::function<std::string(const std::string&)> compartment_of;
  // true for species written with hasOnlySubstanceUnits = true
  std::function<bool(const std::string&)> has_only_substance_units;
};

// qspforge expression -> SBML math (owned by the caller). `amount(X)` and
// `X` are translated according to the species' hasOnlySubstanceUnits.
ASTNode* expression_to_sbml_math(const AstNode& ast,
                                 const WriteContext& context);

}  // namespace qspforge

#endif  // QSPFORGE_EXCHANGE_SBML_MATH_H

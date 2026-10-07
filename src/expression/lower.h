// Lowering of checked ASTs to the expression graph, and a direct AST
// evaluator used as a reference in tests (spec 06 §6.4).

#ifndef QSPFORGE_EXPRESSION_LOWER_H
#define QSPFORGE_EXPRESSION_LOWER_H

#include <functional>
#include <string>

#include "expression/ast.h"
#include "expression/graph.h"

namespace qspforge {

// Returns the graph node for a symbol: name is "time", a component id, or a
// species id with amount = true for amount(id).
using SymbolResolver = std::function<int(const std::string& name, bool amount)>;

// Lowers a checked AST (output of check_expression / coerce_to_unit).
int lower_to_graph(const AstNode& node, ExprGraph& graph,
                   const SymbolResolver& resolve);

using SymbolValue = std::function<double(const std::string& name, bool amount)>;

// Evaluates a checked AST directly (no graph, no optimisation).
double evaluate_ast(const AstNode& node, const SymbolValue& value);

}  // namespace qspforge

#endif  // QSPFORGE_EXPRESSION_LOWER_H

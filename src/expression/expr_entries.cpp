// Internal native entry points exposing the expression engine for testing.
// Not part of the public API.

#include <map>
#include <string>
#include <vector>

#include "expression/check.h"
#include "expression/graph.h"
#include "expression/lower.h"
#include "expression/parser.h"
#include "model/symbols.h"
#include "native.h"

namespace {

using qspforge::Error;
using qspforge::ErrorKind;
using qspforge::SymbolKind;

using qspforge::symbol_table_from_r;

struct Checked {
  qspforge::SymbolTable table;
  qspforge::CheckedExpression expr;
};

Checked check(SEXP text_, SEXP table_, SEXP time_unit_, SEXP allow_obs_,
              SEXP expected_, SEXP bare_literal_) {
  Checked out;
  const std::string text = cpp11::as_cpp<std::string>(text_);
  out.table = symbol_table_from_r(table_);
  qspforge::CheckContext context;
  context.symbols = &out.table;
  context.time_unit =
      qspforge::Unit::parse(cpp11::as_cpp<std::string>(time_unit_));
  context.allow_observables = cpp11::as_cpp<bool>(allow_obs_);
  qspforge::AstPtr ast = qspforge::parse_expression(text);
  out.expr = qspforge::check_expression(text, *ast, context);
  if (expected_ != R_NilValue) {
    const qspforge::Unit expected =
        qspforge::Unit::parse(cpp11::as_cpp<std::string>(expected_));
    qspforge::coerce_to_unit(out.expr, expected,
                             cpp11::as_cpp<bool>(bare_literal_), text,
                             "the expression");
  }
  return out;
}

}  // namespace

extern "C" {

SEXP qspforge_expr_parse_(SEXP text_) {
  return qspforge::guard([&]() -> SEXP {
    const std::string text = cpp11::as_cpp<std::string>(text_);
    qspforge::AstPtr ast = qspforge::parse_expression(text);
    return cpp11::as_sexp(qspforge::ast_to_string(*ast).c_str());
  });
}

SEXP qspforge_expr_check_(SEXP text_, SEXP table_, SEXP time_unit_,
                          SEXP allow_obs_, SEXP expected_,
                          SEXP bare_literal_) {
  return qspforge::guard([&]() -> SEXP {
    using namespace cpp11::literals;
    Checked c = check(text_, table_, time_unit_, allow_obs_, expected_,
                      bare_literal_);
    cpp11::writable::strings symbols;
    for (const auto& use : c.expr.symbols) {
      symbols.push_back(use.amount ? "amount(" + use.name + ")" : use.name);
    }
    cpp11::writable::strings conv_from, conv_to;
    cpp11::writable::doubles conv_factor;
    for (const auto& conv : c.expr.conversions) {
      conv_from.push_back(conv.from);
      conv_to.push_back(conv.to);
      conv_factor.push_back(conv.factor);
    }
    return cpp11::writable::list(
        {"boolean"_nm = cpp11::as_sexp(c.expr.boolean),
         "unit"_nm = cpp11::as_sexp(c.expr.unit.to_string().c_str()),
         "checked"_nm =
             cpp11::as_sexp(qspforge::ast_to_string(*c.expr.ast).c_str()),
         "symbols"_nm = symbols,
         "conversions"_nm = cpp11::writable::list(
             {"from"_nm = conv_from, "to"_nm = conv_to,
              "factor"_nm = conv_factor})});
  });
}

// Evaluates an expression by the direct AST evaluator and by the tape.
// values: named double vector; names are "time", component ids, or
// "amount(<species>)". Compartment and parameter slots are static.
SEXP qspforge_expr_eval_(SEXP text_, SEXP table_, SEXP time_unit_,
                         SEXP allow_obs_, SEXP values_, SEXP optimize_,
                         SEXP wrt_) {
  return qspforge::guard([&]() -> SEXP {
    using namespace cpp11::literals;
    Checked c = check(text_, table_, time_unit_, allow_obs_, R_NilValue,
                      cpp11::as_sexp(false));
    cpp11::doubles values(values_);
    cpp11::strings value_names(values.names());
    std::map<std::string, int> slot_of;
    std::vector<double> inputs;
    std::vector<bool> static_slots;
    for (R_xlen_t i = 0; i < values.size(); ++i) {
      const std::string name(value_names[i]);
      slot_of[name] = static_cast<int>(i);
      inputs.push_back(values[i]);
      auto it = c.table.find(name);
      const bool is_static =
          it != c.table.end() &&
          (it->second.kind == SymbolKind::kParameter ||
           it->second.kind == SymbolKind::kCompartment);
      static_slots.push_back(is_static);
    }
    auto key = [](const std::string& name, bool amount) {
      return amount ? "amount(" + name + ")" : name;
    };
    auto slot = [&](const std::string& name, bool amount) {
      auto it = slot_of.find(key(name, amount));
      if (it == slot_of.end()) {
        throw Error(ErrorKind::kGeneric, "no value for " + key(name, amount));
      }
      return it->second;
    };

    const double ast_value = qspforge::evaluate_ast(
        *c.expr.ast,
        [&](const std::string& name, bool amount) {
          return inputs[slot(name, amount)];
        });

    qspforge::ExprGraph graph(cpp11::as_cpp<bool>(optimize_));
    const int root = qspforge::lower_to_graph(
        *c.expr.ast, graph, [&](const std::string& name, bool amount) {
          return graph.variable(slot(name, amount));
        });
    std::vector<int> outputs = {root};
    double derivative = NA_REAL;
    if (wrt_ != R_NilValue) {
      const int wrt_slot = slot(cpp11::as_cpp<std::string>(wrt_), false);
      outputs.push_back(graph.derivative(root, wrt_slot));
    }
    qspforge::Tape tape(graph, outputs, static_slots);
    std::vector<double> registers(tape.n_registers());
    tape.evaluate_static(inputs.data(), registers.data());
    tape.evaluate(inputs.data(), registers.data());
    const double tape_value = tape.output(registers.data(), 0);
    if (wrt_ != R_NilValue) derivative = tape.output(registers.data(), 1);

    return cpp11::writable::list(
        {"ast"_nm = cpp11::as_sexp(ast_value),
         "tape"_nm = cpp11::as_sexp(tape_value),
         "derivative"_nm = cpp11::as_sexp(derivative),
         "n_nodes"_nm = cpp11::as_sexp(graph.size()),
         "n_static"_nm =
             cpp11::as_sexp(static_cast<int>(tape.n_static_instructions())),
         "n_dynamic"_nm =
             cpp11::as_sexp(static_cast<int>(tape.n_dynamic_instructions()))});
  });
}

}  // extern "C"

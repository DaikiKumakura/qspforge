// Batch expression checking used by validate() (spec 02 §2.16).
//
// R assembles one item per model expression (with the unit it must have) and
// receives, per item, either the checked result or the error, so that all
// issues can be reported at once.

#include <string>

#include "expression/check.h"
#include "expression/parser.h"
#include "model/symbols.h"
#include "native.h"

namespace {

using qspforge::Error;
using qspforge::ErrorKind;
using qspforge::SymbolKind;

SymbolKind kind_from_string(const std::string& kind) {
  if (kind == "compartment") return SymbolKind::kCompartment;
  if (kind == "species") return SymbolKind::kSpecies;
  if (kind == "state") return SymbolKind::kState;
  if (kind == "parameter") return SymbolKind::kParameter;
  if (kind == "observable") return SymbolKind::kObservable;
  throw Error(ErrorKind::kGeneric, "unknown symbol kind: " + kind);
}

}  // namespace

namespace qspforge {

// Builds a symbol table from list(names, kinds, units, amount_units). Unit
// strings were validated when components were added.
SymbolTable symbol_table_from_r(SEXP table_) {
  cpp11::list table(table_);
  cpp11::strings names(table["names"]);
  cpp11::strings kinds(table["kinds"]);
  cpp11::strings units(table["units"]);
  cpp11::strings amount_units(table["amount_units"]);
  SymbolTable out;
  for (R_xlen_t i = 0; i < names.size(); ++i) {
    SymbolEntry entry;
    entry.kind = kind_from_string(std::string(kinds[i]));
    entry.unit = Unit::parse(std::string(units[i]));
    if (entry.kind == SymbolKind::kSpecies) {
      entry.amount_unit = Unit::parse(std::string(amount_units[i]));
    }
    out.emplace(std::string(names[i]), entry);
  }
  return out;
}

}  // namespace qspforge

extern "C" {

// items: list(text = chr, expected = chr (NA: none), bare_literal = lgl,
//             allow_observables = lgl, boolean = lgl (TRUE: must be a
//             condition, FALSE: must be numeric), what = chr)
SEXP qspforge_check_expressions_(SEXP table_, SEXP time_unit_, SEXP items_) {
  return qspforge::guard([&]() -> SEXP {
    using namespace cpp11::literals;
    const qspforge::SymbolTable table = qspforge::symbol_table_from_r(table_);
    const qspforge::Unit time_unit =
        qspforge::Unit::parse(cpp11::as_cpp<std::string>(time_unit_));

    cpp11::list items(items_);
    cpp11::strings texts(items["text"]);
    cpp11::strings expected(items["expected"]);
    cpp11::logicals bare(items["bare_literal"]);
    cpp11::logicals allow_obs(items["allow_observables"]);
    cpp11::logicals boolean(items["boolean"]);
    cpp11::strings what(items["what"]);
    const R_xlen_t n = texts.size();

    cpp11::writable::logicals ok(n);
    cpp11::writable::strings error_class(n), message(n), suggestion(n),
        unit(n);
    cpp11::writable::list symbols(n), conversions(n);

    for (R_xlen_t i = 0; i < n; ++i) {
      const std::string text(texts[i]);
      const std::string description(what[i]);
      try {
        qspforge::CheckContext context;
        context.symbols = &table;
        context.time_unit = time_unit;
        context.allow_observables = allow_obs[i] == TRUE;
        qspforge::AstPtr ast = qspforge::parse_expression(text);
        qspforge::CheckedExpression expr =
            qspforge::check_expression(text, *ast, context);
        if (boolean[i] == TRUE) {
          qspforge::require_boolean(expr, text, description);
        } else if (expected[i] != NA_STRING) {
          qspforge::coerce_to_unit(
              expr, qspforge::Unit::parse(std::string(expected[i])),
              bare[i] == TRUE, text, description);
        } else if (expr.boolean) {
          throw Error(ErrorKind::kExpression,
                      "Invalid expression '" + text + "': " + description +
                          " must be numeric, not a condition.");
        }
        cpp11::writable::strings used;
        for (const auto& use : expr.symbols) {
          used.push_back(use.amount ? "amount(" + use.name + ")" : use.name);
        }
        cpp11::writable::strings from, to;
        cpp11::writable::doubles factor;
        for (const auto& conv : expr.conversions) {
          from.push_back(conv.from);
          to.push_back(conv.to);
          factor.push_back(conv.factor);
        }
        ok[i] = TRUE;
        error_class[i] = NA_STRING;
        message[i] = NA_STRING;
        suggestion[i] = NA_STRING;
        unit[i] = expr.boolean ? "" : expr.unit.to_string();
        symbols[i] = used;
        conversions[i] = cpp11::writable::list(
            {"from"_nm = from, "to"_nm = to, "factor"_nm = factor});
      } catch (const qspforge::Error& e) {
        ok[i] = FALSE;
        error_class[i] = qspforge::error_kind_class(e.kind());
        message[i] = e.what();
        suggestion[i] =
            e.suggestion().empty() ? cpp11::r_string(NA_STRING)
                                   : cpp11::r_string(e.suggestion());
        unit[i] = NA_STRING;
        symbols[i] = cpp11::writable::strings();
        conversions[i] = R_NilValue;
      }
    }
    return cpp11::writable::list({"ok"_nm = ok,
                                  "class"_nm = error_class,
                                  "message"_nm = message,
                                  "suggestion"_nm = suggestion,
                                  "unit"_nm = unit,
                                  "symbols"_nm = symbols,
                                  "conversions"_nm = conversions});
  });
}

}  // extern "C"

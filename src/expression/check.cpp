#include "expression/check.h"

#include <cmath>
#include <string>

#include "errors.h"
#include "expression/parser.h"

namespace qspforge {

namespace {

constexpr double kPi = 3.14159265358979323846;

struct NodeInfo {
  bool boolean = false;
  Unit unit;
  bool literal = false;       // numeric literal (possibly negated)
  bool zero_literal = false;  // literal 0
  bool constant = false;      // built only from literals
  double constant_value = 0.0;
};

std::string unit_text(const Unit& u) {
  return "'" + u.to_string() + "' (" + u.dimension_string() + ")";
}

class Checker {
 public:
  Checker(const std::string& source, const CheckContext& context,
          CheckedExpression& out)
      : source_(source), context_(context), out_(out) {}

  AstPtr check(const AstNode& node, NodeInfo& info) {
    switch (node.kind) {
      case AstNode::Kind::kNumber:
        info.literal = true;
        info.zero_literal = node.value == 0.0;
        info.constant = true;
        info.constant_value = node.value;
        return AstNode::number(node.value, node.position);
      case AstNode::Kind::kSymbol:
        return check_symbol(node, info);
      case AstNode::Kind::kAmount:
        return check_amount(node, info);
      case AstNode::Kind::kUnary:
        return check_unary(node, info);
      case AstNode::Kind::kBinary:
        return check_binary(node, info);
      case AstNode::Kind::kCall:
        return check_call(node, info);
      case AstNode::Kind::kConvert:
        break;
    }
    throw Error(ErrorKind::kGeneric, "internal error: unexpected AST node");
  }

 private:
  const std::string& source_;
  const CheckContext& context_;
  CheckedExpression& out_;

  [[noreturn]] void expression_error(const std::string& detail,
                                     int position) const {
    throw Error(ErrorKind::kExpression,
                "Invalid expression '" + source_ + "': " + detail +
                    " at position " + std::to_string(position) + ".");
  }

  [[noreturn]] void unit_error(const std::string& detail, int position,
                               const std::string& suggestion = "") const {
    throw Error(ErrorKind::kUnit,
                "Unit mismatch in '" + source_ + "': " + detail +
                    " at position " + std::to_string(position) + ".",
                "", "", suggestion);
  }

  void require_numeric(const NodeInfo& info, const std::string& what,
                       int position) const {
    if (info.boolean) {
      expression_error(what + " must be numeric, not a condition", position);
    }
  }

  void require_bool(const NodeInfo& info, const std::string& what,
                    int position) const {
    if (!info.boolean) {
      expression_error(what + " must be a condition (comparison or logical "
                              "expression)",
                       position);
    }
  }

  AstPtr wrap_convert(AstPtr child, double factor, const Unit& from,
                      const Unit& to) {
    if (factor == 1.0) return child;
    out_.conversions.push_back({from.to_string(), to.to_string(), factor});
    AstPtr n =
        std::make_unique<AstNode>(AstNode::Kind::kConvert, "", child->position);
    n->value = factor;
    n->args.push_back(std::move(child));
    return n;
  }

  AstPtr check_symbol(const AstNode& node, NodeInfo& info) {
    const std::string& name = node.text;
    if (name == "time") {
      info.unit = context_.time_unit;
      return std::make_unique<AstNode>(AstNode::Kind::kSymbol, name,
                                       node.position);
    }
    if (name == "pi") {
      info.constant = true;
      info.constant_value = kPi;
      return std::make_unique<AstNode>(AstNode::Kind::kSymbol, name,
                                       node.position);
    }
    auto it = context_.symbols->find(name);
    if (it == context_.symbols->end()) {
      expression_error("unknown symbol '" + name + "'", node.position);
    }
    const SymbolEntry& entry = it->second;
    if (entry.kind == SymbolKind::kObservable && !context_.allow_observables) {
      expression_error("observable '" + name +
                           "' can only be used in observable expressions",
                       node.position);
    }
    info.unit = entry.unit;
    out_.symbols.push_back({name, false});
    return std::make_unique<AstNode>(AstNode::Kind::kSymbol, name,
                                     node.position);
  }

  AstPtr check_amount(const AstNode& node, NodeInfo& info) {
    auto it = context_.symbols->find(node.text);
    if (it == context_.symbols->end()) {
      expression_error("unknown symbol '" + node.text + "'", node.position);
    }
    if (it->second.kind != SymbolKind::kSpecies) {
      expression_error("amount() takes a species, but '" + node.text +
                           "' is a " + symbol_kind_name(it->second.kind),
                       node.position);
    }
    info.unit = it->second.amount_unit;
    out_.symbols.push_back({node.text, true});
    return std::make_unique<AstNode>(AstNode::Kind::kAmount, node.text,
                                     node.position);
  }

  AstPtr check_unary(const AstNode& node, NodeInfo& info) {
    NodeInfo a;
    AstPtr arg = check(*node.args[0], a);
    if (node.text == "!") {
      require_bool(a, "the operand of '!'", node.position);
      info.boolean = true;
    } else {
      require_numeric(a, "the operand of unary '" + node.text + "'",
                      node.position);
      info.unit = a.unit;
      info.literal = a.literal;
      info.zero_literal = a.zero_literal;
      info.constant = a.constant;
      info.constant_value =
          node.text == "-" ? -a.constant_value : a.constant_value;
    }
    AstPtr n =
        std::make_unique<AstNode>(AstNode::Kind::kUnary, node.text, node.position);
    n->args.push_back(std::move(arg));
    return n;
  }

  // Brings `rhs` to the unit of `lhs` for operators requiring equal
  // dimensions. Zero literals adopt the other operand's unit.
  void unify(AstPtr& lhs, NodeInfo& li, AstPtr& rhs, NodeInfo& ri,
             const std::string& op, int position, Unit& result) {
    if (li.zero_literal && !ri.zero_literal) {
      result = ri.unit;
      return;
    }
    if (ri.zero_literal) {
      result = li.unit;
      return;
    }
    if (!li.unit.same_dimension(ri.unit)) {
      std::string suggestion;
      if (li.literal || ri.literal) {
        suggestion =
            "Numbers other than 0 are dimensionless; define a parameter with "
            "the intended unit instead of writing the number directly.";
      }
      unit_error("cannot apply '" + op + "' to " + unit_text(li.unit) +
                     " and " + unit_text(ri.unit),
                 position, suggestion);
    }
    const double factor = conversion_factor(ri.unit, li.unit);
    rhs = wrap_convert(std::move(rhs), factor, ri.unit, li.unit);
    result = li.unit;
  }

  AstPtr check_binary(const AstNode& node, NodeInfo& info) {
    const std::string& op = node.text;
    NodeInfo li, ri;
    AstPtr lhs = check(*node.args[0], li);
    AstPtr rhs = check(*node.args[1], ri);

    if (op == "&&" || op == "||") {
      require_bool(li, "the left operand of '" + op + "'", node.position);
      require_bool(ri, "the right operand of '" + op + "'", node.position);
      info.boolean = true;
    } else if (op == "<" || op == "<=" || op == ">" || op == ">=" ||
               op == "==" || op == "!=") {
      require_numeric(li, "the left operand of '" + op + "'", node.position);
      require_numeric(ri, "the right operand of '" + op + "'", node.position);
      Unit ignored;
      unify(lhs, li, rhs, ri, op, node.position, ignored);
      info.boolean = true;
    } else if (op == "+" || op == "-") {
      require_numeric(li, "the left operand of '" + op + "'", node.position);
      require_numeric(ri, "the right operand of '" + op + "'", node.position);
      unify(lhs, li, rhs, ri, op, node.position, info.unit);
      info.constant = li.constant && ri.constant;
      if (info.constant) {
        info.constant_value = op == "+" ? li.constant_value + ri.constant_value
                                        : li.constant_value - ri.constant_value;
      }
    } else if (op == "*" || op == "/") {
      require_numeric(li, "the left operand of '" + op + "'", node.position);
      require_numeric(ri, "the right operand of '" + op + "'", node.position);
      info.unit = op == "*" ? li.unit * ri.unit : li.unit / ri.unit;
      info.constant = li.constant && ri.constant;
      if (info.constant) {
        info.constant_value = op == "*" ? li.constant_value * ri.constant_value
                                        : li.constant_value / ri.constant_value;
      }
    } else if (op == "^") {
      info.unit = power_unit(lhs, li, rhs, ri, node.position, "'^'");
      info.constant = li.constant && ri.constant;
      if (info.constant) {
        info.constant_value = std::pow(li.constant_value, ri.constant_value);
      }
    } else {
      throw Error(ErrorKind::kGeneric, "internal error: unknown operator");
    }

    AstPtr n = std::make_unique<AstNode>(AstNode::Kind::kBinary, op,
                                         node.position);
    n->args.push_back(std::move(lhs));
    n->args.push_back(std::move(rhs));
    return n;
  }

  // Unit of base^exponent: exponent must be dimensionless. A dimensionless
  // base (and the exponent) are converted to plain numbers and any exponent
  // is allowed; a base with a dimension needs a literal-only integer
  // exponent.
  Unit power_unit(AstPtr& base_ast, const NodeInfo& base, AstPtr& exponent_ast,
                  const NodeInfo& exponent, int position,
                  const std::string& what) {
    require_numeric(base, "the base of " + what, position);
    require_numeric(exponent, "the exponent of " + what, position);
    if (!exponent.unit.is_dimensionless()) {
      unit_error("the exponent of " + what + " must be dimensionless, not " +
                     unit_text(exponent.unit),
                 position);
    }
    exponent_ast = to_plain_number(std::move(exponent_ast), exponent.unit);
    if (base.unit.is_dimensionless()) {
      base_ast = to_plain_number(std::move(base_ast), base.unit);
      return Unit();
    }
    if (!exponent.constant) {
      unit_error("a quantity with unit " + unit_text(base.unit) +
                     " can only be raised to a constant number",
                 position);
    }
    const double e = exponent.constant_value;
    if (std::floor(e) != e || std::fabs(e) > 64) {
      unit_error("raising " + unit_text(base.unit) + " to the power " +
                     std::to_string(e) + " does not give a valid unit",
                 position);
    }
    return base.unit.pow(static_cast<int>(e));
  }

  AstPtr check_call(const AstNode& node, NodeInfo& info) {
    const std::string& fn = node.text;
    std::vector<NodeInfo> infos(node.args.size());
    std::vector<AstPtr> args;
    for (std::size_t i = 0; i < node.args.size(); ++i) {
      args.push_back(check(*node.args[i], infos[i]));
    }
    const int pos = node.position;

    if (fn == "exp" || fn == "log" || fn == "log10") {
      require_numeric(infos[0], "the argument of " + fn + "()", pos);
      if (!infos[0].unit.is_dimensionless()) {
        unit_error(fn + "() needs a dimensionless argument, not " +
                       unit_text(infos[0].unit),
                   pos);
      }
      args[0] = to_plain_number(std::move(args[0]), infos[0].unit);
    } else if (fn == "floor" || fn == "ceiling") {
      require_numeric(infos[0], "the argument of " + fn + "()", pos);
      if (!infos[0].unit.is_dimensionless()) {
        unit_error(fn + "() needs a dimensionless argument, not " +
                       unit_text(infos[0].unit),
                   pos);
      }
      args[0] = to_plain_number(std::move(args[0]), infos[0].unit);
    } else if (fn == "abs") {
      require_numeric(infos[0], "the argument of abs()", pos);
      info.unit = infos[0].unit;
    } else if (fn == "sqrt") {
      require_numeric(infos[0], "the argument of sqrt()", pos);
      info.unit = sqrt_unit(infos[0].unit, pos);
    } else if (fn == "pow") {
      info.unit = power_unit(args[0], infos[0], args[1], infos[1], pos, "pow()");
    } else if (fn == "min" || fn == "max") {
      for (std::size_t i = 0; i < infos.size(); ++i) {
        require_numeric(infos[i], "argument " + std::to_string(i + 1) +
                                      " of " + fn + "()",
                        pos);
      }
      info.unit = unify_all(args, infos, fn + "()", pos, {});
    } else if (fn == "piecewise") {
      std::vector<std::size_t> values;
      for (std::size_t i = 0; i < infos.size(); ++i) {
        const bool is_value = (i % 2 == 0);
        if (is_value) {
          require_numeric(infos[i],
                          "value " + std::to_string(i / 2 + 1) +
                              " of piecewise()",
                          pos);
          values.push_back(i);
        } else {
          require_bool(infos[i],
                       "condition " + std::to_string(i / 2 + 1) +
                           " of piecewise()",
                       pos);
        }
      }
      info.unit = unify_all(args, infos, "piecewise()", pos, values);
    } else {
      throw Error(ErrorKind::kGeneric, "internal error: unknown function");
    }

    AstPtr n = std::make_unique<AstNode>(AstNode::Kind::kCall, fn, pos);
    n->args = std::move(args);
    return n;
  }

  // Dimensionless quantities with a non-trivial scale (e.g. mg/kg) are
  // converted to plain numbers before entering transcendental functions.
  AstPtr to_plain_number(AstPtr child, const Unit& unit) {
    const double factor = scale_to_double(unit.scale());
    return wrap_convert(std::move(child), factor, unit, Unit());
  }

  Unit sqrt_unit(const Unit& u, int pos) {
    for (int d : u.dimensions()) {
      if (d % 2 != 0) {
        unit_error("sqrt() of " + unit_text(u) + " does not give a valid unit",
                   pos);
      }
    }
    for (int s : u.scale()) {
      if (s % 2 != 0) {
        unit_error("sqrt() of " + unit_text(u) +
                       " cannot be expressed exactly; convert the argument "
                       "first",
                   pos);
      }
    }
    return Unit::sqrt_of(u);
  }

  // Unifies the numeric arguments at `indices` (all if empty) to the unit of
  // the first argument that is not a zero literal.
  Unit unify_all(std::vector<AstPtr>& args, std::vector<NodeInfo>& infos,
                 const std::string& what, int pos,
                 std::vector<std::size_t> indices) {
    if (indices.empty()) {
      for (std::size_t i = 0; i < args.size(); ++i) indices.push_back(i);
    }
    std::size_t ref = indices[0];
    for (std::size_t i : indices) {
      if (!infos[i].zero_literal) {
        ref = i;
        break;
      }
    }
    const Unit target = infos[ref].unit;
    for (std::size_t i : indices) {
      if (i == ref || infos[i].zero_literal) continue;
      if (!infos[i].unit.same_dimension(target)) {
        unit_error("arguments of " + what + " have different units " +
                       unit_text(target) + " and " + unit_text(infos[i].unit),
                   pos,
                   infos[i].literal || infos[ref].literal
                       ? "Numbers other than 0 are dimensionless; define a "
                         "parameter with the intended unit instead."
                       : "");
      }
      args[i] = wrap_convert(std::move(args[i]),
                             conversion_factor(infos[i].unit, target),
                             infos[i].unit, target);
    }
    return target;
  }
};

}  // namespace

const char* symbol_kind_name(SymbolKind kind) {
  switch (kind) {
    case SymbolKind::kCompartment:
      return "compartment";
    case SymbolKind::kSpecies:
      return "species";
    case SymbolKind::kState:
      return "state";
    case SymbolKind::kParameter:
      return "parameter";
    case SymbolKind::kObservable:
      return "observable";
  }
  return "symbol";
}

CheckedExpression check_expression(const std::string& source,
                                   const AstNode& ast,
                                   const CheckContext& context) {
  CheckedExpression out;
  NodeInfo info;
  Checker checker(source, context, out);
  out.ast = checker.check(ast, info);
  out.boolean = info.boolean;
  out.unit = info.unit;
  out.literal = info.literal;
  out.zero_literal = info.zero_literal;
  return out;
}

void coerce_to_unit(CheckedExpression& expr, const Unit& expected,
                    bool bare_literal_takes_target, const std::string& source,
                    const std::string& what) {
  if (expr.boolean) {
    throw Error(ErrorKind::kExpression,
                "Invalid expression '" + source + "': " + what +
                    " must be numeric, not a condition.");
  }
  if (expr.zero_literal || (bare_literal_takes_target && expr.literal)) {
    expr.unit = expected;
    return;
  }
  if (!expr.unit.same_dimension(expected)) {
    std::string suggestion;
    if (expr.literal) {
      suggestion =
          "Numbers other than 0 are dimensionless; define a parameter with "
          "the intended unit instead of writing the number directly.";
    }
    throw Error(ErrorKind::kUnit,
                "Unit mismatch in '" + source + "': " + what + " must have "
                    "unit " + unit_text(expected) + " but has " +
                    unit_text(expr.unit) + ".",
                "", "", suggestion);
  }
  const double factor = conversion_factor(expr.unit, expected);
  if (factor != 1.0) {
    expr.conversions.push_back(
        {expr.unit.to_string(), expected.to_string(), factor});
    AstPtr n = std::make_unique<AstNode>(AstNode::Kind::kConvert, "",
                                         expr.ast->position);
    n->value = factor;
    n->args.push_back(std::move(expr.ast));
    expr.ast = std::move(n);
  }
  expr.unit = expected;
}

void require_boolean(const CheckedExpression& expr, const std::string& source,
                     const std::string& what) {
  if (!expr.boolean) {
    throw Error(ErrorKind::kExpression,
                "Invalid expression '" + source + "': " + what +
                    " must be a condition (comparison or logical "
                    "expression).");
  }
}

}  // namespace qspforge

#include "expression/lower.h"

#include <vector>

#include "errors.h"

namespace qspforge {

namespace {

constexpr double kPi = 3.14159265358979323846;

Op binary_op(const std::string& op) {
  if (op == "+") return Op::kAdd;
  if (op == "-") return Op::kSub;
  if (op == "*") return Op::kMul;
  if (op == "/") return Op::kDiv;
  if (op == "^") return Op::kPow;
  if (op == "<") return Op::kLt;
  if (op == "<=") return Op::kLe;
  if (op == ">") return Op::kGt;
  if (op == ">=") return Op::kGe;
  if (op == "==") return Op::kEq;
  if (op == "!=") return Op::kNe;
  if (op == "&&") return Op::kAnd;
  if (op == "||") return Op::kOr;
  throw Error(ErrorKind::kGeneric, "internal error: unknown operator " + op);
}

Op unary_function_op(const std::string& fn) {
  if (fn == "exp") return Op::kExp;
  if (fn == "log") return Op::kLog;
  if (fn == "log10") return Op::kLog10;
  if (fn == "sqrt") return Op::kSqrt;
  if (fn == "abs") return Op::kAbs;
  if (fn == "floor") return Op::kFloor;
  if (fn == "ceiling") return Op::kCeil;
  throw Error(ErrorKind::kGeneric, "internal error: unknown function " + fn);
}

}  // namespace

int lower_to_graph(const AstNode& node, ExprGraph& g,
                   const SymbolResolver& resolve) {
  switch (node.kind) {
    case AstNode::Kind::kNumber:
      return g.constant(node.value);
    case AstNode::Kind::kSymbol:
      if (node.text == "pi") return g.constant(kPi);
      return resolve(node.text, false);
    case AstNode::Kind::kAmount:
      return resolve(node.text, true);
    case AstNode::Kind::kUnary: {
      const int a = lower_to_graph(*node.args[0], g, resolve);
      if (node.text == "+") return a;
      return g.unary(node.text == "-" ? Op::kNeg : Op::kNot, a);
    }
    case AstNode::Kind::kBinary: {
      const int a = lower_to_graph(*node.args[0], g, resolve);
      const int b = lower_to_graph(*node.args[1], g, resolve);
      return g.binary(binary_op(node.text), a, b);
    }
    case AstNode::Kind::kConvert: {
      const int a = lower_to_graph(*node.args[0], g, resolve);
      return g.binary(Op::kMul, a, g.constant(node.value));
    }
    case AstNode::Kind::kCall: {
      const std::string& fn = node.text;
      std::vector<int> args;
      for (const auto& arg : node.args) {
        args.push_back(lower_to_graph(*arg, g, resolve));
      }
      if (fn == "pow") return g.binary(Op::kPow, args[0], args[1]);
      if (fn == "min" || fn == "max") {
        const Op op = fn == "min" ? Op::kMin : Op::kMax;
        int acc = args[0];
        for (std::size_t i = 1; i < args.size(); ++i) {
          acc = g.binary(op, acc, args[i]);
        }
        return acc;
      }
      if (fn == "piecewise") {
        int acc = args.back();
        for (std::size_t i = args.size() - 1; i >= 2; i -= 2) {
          acc = g.select(args[i - 1], args[i - 2], acc);
        }
        return acc;
      }
      return g.unary(unary_function_op(fn), args[0]);
    }
  }
  throw Error(ErrorKind::kGeneric, "internal error: unexpected AST node");
}

double evaluate_ast(const AstNode& node, const SymbolValue& value) {
  switch (node.kind) {
    case AstNode::Kind::kNumber:
      return node.value;
    case AstNode::Kind::kSymbol:
      if (node.text == "pi") return kPi;
      return value(node.text, false);
    case AstNode::Kind::kAmount:
      return value(node.text, true);
    case AstNode::Kind::kUnary: {
      const double a = evaluate_ast(*node.args[0], value);
      if (node.text == "+") return a;
      return apply_op(node.text == "-" ? Op::kNeg : Op::kNot, a, 0.0, 0.0);
    }
    case AstNode::Kind::kBinary:
      return apply_op(binary_op(node.text), evaluate_ast(*node.args[0], value),
                      evaluate_ast(*node.args[1], value), 0.0);
    case AstNode::Kind::kConvert:
      return apply_op(Op::kMul, evaluate_ast(*node.args[0], value), node.value,
                      0.0);
    case AstNode::Kind::kCall: {
      const std::string& fn = node.text;
      if (fn == "piecewise") {
        const std::size_t n = node.args.size();
        for (std::size_t i = 0; i + 1 < n; i += 2) {
          if (evaluate_ast(*node.args[i + 1], value) != 0.0) {
            return evaluate_ast(*node.args[i], value);
          }
        }
        return evaluate_ast(*node.args[n - 1], value);
      }
      std::vector<double> args;
      for (const auto& arg : node.args) args.push_back(evaluate_ast(*arg, value));
      if (fn == "pow") return apply_op(Op::kPow, args[0], args[1], 0.0);
      if (fn == "min" || fn == "max") {
        const Op op = fn == "min" ? Op::kMin : Op::kMax;
        double acc = args[0];
        for (std::size_t i = 1; i < args.size(); ++i) {
          acc = apply_op(op, acc, args[i], 0.0);
        }
        return acc;
      }
      return apply_op(unary_function_op(fn), args[0], 0.0, 0.0);
    }
  }
  throw Error(ErrorKind::kGeneric, "internal error: unexpected AST node");
}

}  // namespace qspforge

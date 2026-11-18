#include "exchange/sbml_math.h"

#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "errors.h"

namespace qspforge {

namespace {

[[noreturn]] void unsupported(const std::string& what,
                              const std::string& where) {
  throw Error(ErrorKind::kExpression,
              "Unsupported SBML math in " + where + ": " + what + ".",
              "sbml", "",
              "qspforge supports arithmetic, exp, log, abs, floor, ceiling, "
              "sqrt, pow, min, max, piecewise, comparisons and logical "
              "operators.");
}

std::string number_text(double v, const std::string& where) {
  if (!std::isfinite(v)) unsupported("a non-finite number", where);
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  std::string text(buf);
  return v < 0 ? "(" + text + ")" : text;
}

std::string join(const std::vector<std::string>& parts,
                 const std::string& sep) {
  std::string out;
  for (std::size_t i = 0; i < parts.size(); ++i) {
    if (i > 0) out += sep;
    out += parts[i];
  }
  return out;
}

class ToExpression {
 public:
  ToExpression(const ReadContext& c, const std::string& where)
      : context_(c), where_(where) {}

  std::string convert(const ASTNode* n) {
    const ASTNodeType_t type = n->getType();
    const unsigned int count = n->getNumChildren();
    auto child = [&](unsigned int i) { return convert(n->getChild(i)); };
    auto children = [&]() {
      std::vector<std::string> out;
      for (unsigned int i = 0; i < count; ++i) out.push_back(child(i));
      return out;
    };
    switch (type) {
      case AST_INTEGER:
        return number_text(static_cast<double>(n->getInteger()), where_);
      case AST_REAL:
      case AST_REAL_E:
        return number_text(n->getReal(), where_);
      case AST_RATIONAL:
        return "(" + number_text(static_cast<double>(n->getNumerator()),
                                 where_) +
               " / " +
               number_text(static_cast<double>(n->getDenominator()), where_) +
               ")";
      case AST_NAME: {
        const std::string name = n->getName();
        if (context_.amount_species.count(name)) return "amount(" + name + ")";
        return name;
      }
      case AST_NAME_TIME:
        return "time";
      case AST_NAME_AVOGADRO:
        unsupported("the avogadro symbol", where_);
      case AST_CONSTANT_E:
        return "exp(1)";
      case AST_CONSTANT_PI:
        return "pi";
      case AST_CONSTANT_TRUE:
      case AST_CONSTANT_FALSE:
        unsupported("the boolean constants true/false", where_);
      case AST_PLUS:
        if (count == 0) return "0";
        if (count == 1) return child(0);
        return "(" + join(children(), " + ") + ")";
      case AST_TIMES:
        if (count == 0) return "1";
        if (count == 1) return child(0);
        return "(" + join(children(), " * ") + ")";
      case AST_MINUS:
        if (count == 1) return "(-" + child(0) + ")";
        if (count == 2) return "(" + child(0) + " - " + child(1) + ")";
        unsupported("minus with " + std::to_string(count) + " arguments",
                    where_);
      case AST_DIVIDE:
        if (count != 2) unsupported("divide with other than 2 arguments", where_);
        return "(" + child(0) + " / " + child(1) + ")";
      case AST_POWER:
      case AST_FUNCTION_POWER:
        if (count != 2) unsupported("power with other than 2 arguments", where_);
        return "pow(" + child(0) + ", " + child(1) + ")";
      case AST_FUNCTION_ABS:
        return "abs(" + child(0) + ")";
      case AST_FUNCTION_CEILING:
        return "ceiling(" + child(0) + ")";
      case AST_FUNCTION_FLOOR:
        return "floor(" + child(0) + ")";
      case AST_FUNCTION_EXP:
        return "exp(" + child(0) + ")";
      case AST_FUNCTION_LN:
        return "log(" + child(0) + ")";
      case AST_FUNCTION_LOG:
        if (count == 1) return "log10(" + child(0) + ")";
        if (count == 2) {
          const ASTNode* base = n->getChild(0);
          if ((base->getType() == AST_INTEGER && base->getInteger() == 10) ||
              (base->getType() == AST_REAL && base->getReal() == 10.0)) {
            return "log10(" + child(1) + ")";
          }
          return "(log(" + child(1) + ") / log(" + child(0) + "))";
        }
        unsupported("log with " + std::to_string(count) + " arguments", where_);
      case AST_FUNCTION_ROOT:
        if (count == 1) return "sqrt(" + child(0) + ")";
        if (count == 2) {
          const ASTNode* degree = n->getChild(0);
          if ((degree->getType() == AST_INTEGER && degree->getInteger() == 2) ||
              (degree->getType() == AST_REAL && degree->getReal() == 2.0)) {
            return "sqrt(" + child(1) + ")";
          }
          return "pow(" + child(1) + ", (1 / " + child(0) + "))";
        }
        unsupported("root with " + std::to_string(count) + " arguments", where_);
      case AST_FUNCTION_MIN:
        if (count < 2) unsupported("min with fewer than 2 arguments", where_);
        return "min(" + join(children(), ", ") + ")";
      case AST_FUNCTION_MAX:
        if (count < 2) unsupported("max with fewer than 2 arguments", where_);
        return "max(" + join(children(), ", ") + ")";
      case AST_FUNCTION_PIECEWISE: {
        if (count % 2 == 0) {
          unsupported("a piecewise without an otherwise value (the result "
                      "would be undefined when no condition holds)",
                      where_);
        }
        return "piecewise(" + join(children(), ", ") + ")";
      }
      case AST_RELATIONAL_EQ:
        return relational("==", n);
      case AST_RELATIONAL_NEQ:
        return relational("!=", n);
      case AST_RELATIONAL_GT:
        return relational(">", n);
      case AST_RELATIONAL_GEQ:
        return relational(">=", n);
      case AST_RELATIONAL_LT:
        return relational("<", n);
      case AST_RELATIONAL_LEQ:
        return relational("<=", n);
      case AST_LOGICAL_AND:
        if (count == 0) unsupported("an empty and()", where_);
        return count == 1 ? child(0) : "(" + join(children(), " && ") + ")";
      case AST_LOGICAL_OR:
        if (count == 0) unsupported("an empty or()", where_);
        return count == 1 ? child(0) : "(" + join(children(), " || ") + ")";
      case AST_LOGICAL_NOT:
        return "(!" + child(0) + ")";
      case AST_LOGICAL_XOR: {
        if (count != 2) unsupported("xor with other than 2 arguments", where_);
        const std::string a = child(0), b = child(1);
        return "((" + a + " || " + b + ") && !(" + a + " && " + b + "))";
      }
      case AST_FUNCTION_DELAY:
        unsupported("the delay function", where_);
      case AST_FUNCTION_RATE_OF:
        unsupported("the rateOf function", where_);
      case AST_FUNCTION_QUOTIENT:
      case AST_FUNCTION_REM:
        unsupported("quotient and rem", where_);
      case AST_LAMBDA:
        unsupported("a lambda outside a function definition", where_);
      case AST_FUNCTION:
        unsupported("the user-defined function '" +
                        std::string(n->getName() ? n->getName() : "?") + "'",
                    where_);
      default:
        break;
    }
    unsupported(std::string("the function '") +
                    (n->getName() ? n->getName() : "?") + "'",
                where_);
  }

 private:
  const ReadContext& context_;
  std::string where_;

  std::string relational(const char* op, const ASTNode* n) {
    const unsigned int count = n->getNumChildren();
    if (count < 2) unsupported("a comparison with fewer than 2 arguments", where_);
    if (count == 2) {
      return "(" + convert(n->getChild(0)) + " " + op + " " +
             convert(n->getChild(1)) + ")";
    }
    std::vector<std::string> parts;
    for (unsigned int i = 0; i + 1 < count; ++i) {
      parts.push_back("(" + convert(n->getChild(i)) + " " + op + " " +
                      convert(n->getChild(i + 1)) + ")");
    }
    return "(" + join(parts, " && ") + ")";
  }
};

// --- expression -> SBML math -----------------------------------------------

class ToSbml {
 public:
  explicit ToSbml(const WriteContext& c) : context_(c) {}

  ASTNode* convert(const AstNode& n) {
    switch (n.kind) {
      case AstNode::Kind::kNumber: {
        auto* node = new ASTNode(AST_REAL);
        node->setValue(n.value);
        return node;
      }
      case AstNode::Kind::kSymbol:
        return symbol(n.text);
      case AstNode::Kind::kAmount:
        return amount(n.text);
      case AstNode::Kind::kUnary: {
        if (n.text == "+") return convert(*n.args[0]);
        if (n.text == "-") {
          auto* node = new ASTNode(AST_MINUS);
          node->addChild(convert(*n.args[0]));
          return node;
        }
        auto* node = new ASTNode(AST_LOGICAL_NOT);
        node->addChild(convert(*n.args[0]));
        return node;
      }
      case AstNode::Kind::kBinary: {
        ASTNodeType_t type;
        const std::string& op = n.text;
        if (op == "+") type = AST_PLUS;
        else if (op == "-") type = AST_MINUS;
        else if (op == "*") type = AST_TIMES;
        else if (op == "/") type = AST_DIVIDE;
        else if (op == "^") type = AST_POWER;
        else if (op == "<") type = AST_RELATIONAL_LT;
        else if (op == "<=") type = AST_RELATIONAL_LEQ;
        else if (op == ">") type = AST_RELATIONAL_GT;
        else if (op == ">=") type = AST_RELATIONAL_GEQ;
        else if (op == "==") type = AST_RELATIONAL_EQ;
        else if (op == "!=") type = AST_RELATIONAL_NEQ;
        else if (op == "&&") type = AST_LOGICAL_AND;
        else type = AST_LOGICAL_OR;
        auto* node = new ASTNode(type);
        node->addChild(convert(*n.args[0]));
        node->addChild(convert(*n.args[1]));
        return node;
      }
      case AstNode::Kind::kCall:
        return call(n);
      case AstNode::Kind::kConvert:
        break;
    }
    throw Error(ErrorKind::kGeneric, "internal error: unexpected AST node");
  }

 private:
  const WriteContext& context_;

  ASTNode* name(const std::string& id) {
    auto* node = new ASTNode(AST_NAME);
    node->setName(id.c_str());
    return node;
  }

  // X (concentration): for species written with hasOnlySubstanceUnits the
  // SBML symbol is the amount, so divide by the compartment size.
  ASTNode* symbol(const std::string& id) {
    if (id == "time") return new ASTNode(AST_NAME_TIME);
    if (id == "pi") return new ASTNode(AST_CONSTANT_PI);
    if (context_.is_species(id) && context_.has_only_substance_units(id)) {
      auto* node = new ASTNode(AST_DIVIDE);
      node->addChild(name(id));
      node->addChild(name(context_.compartment_of(id)));
      return node;
    }
    return name(id);
  }

  // amount(X): for ordinary species multiply the concentration by the size.
  ASTNode* amount(const std::string& id) {
    if (context_.has_only_substance_units(id)) return name(id);
    auto* node = new ASTNode(AST_TIMES);
    node->addChild(name(id));
    node->addChild(name(context_.compartment_of(id)));
    return node;
  }

  ASTNode* call(const AstNode& n) {
    const std::string& fn = n.text;
    auto make = [&](ASTNodeType_t type) {
      auto* node = new ASTNode(type);
      for (const auto& a : n.args) node->addChild(convert(*a));
      return node;
    };
    if (fn == "exp") return make(AST_FUNCTION_EXP);
    if (fn == "log") return make(AST_FUNCTION_LN);
    if (fn == "abs") return make(AST_FUNCTION_ABS);
    if (fn == "floor") return make(AST_FUNCTION_FLOOR);
    if (fn == "ceiling") return make(AST_FUNCTION_CEILING);
    if (fn == "pow") return make(AST_FUNCTION_POWER);
    if (fn == "min") return make(AST_FUNCTION_MIN);
    if (fn == "max") return make(AST_FUNCTION_MAX);
    if (fn == "piecewise") return make(AST_FUNCTION_PIECEWISE);
    if (fn == "sqrt") {
      auto* node = new ASTNode(AST_FUNCTION_ROOT);
      auto* degree = new ASTNode(AST_INTEGER);
      degree->setValue(static_cast<long>(2));
      node->addChild(degree);
      node->addChild(convert(*n.args[0]));
      return node;
    }
    if (fn == "log10") {
      auto* node = new ASTNode(AST_FUNCTION_LOG);
      auto* base = new ASTNode(AST_INTEGER);
      base->setValue(static_cast<long>(10));
      node->addChild(base);
      node->addChild(convert(*n.args[0]));
      return node;
    }
    throw Error(ErrorKind::kGeneric, "internal error: function " + fn);
  }
};

}  // namespace

std::string sbml_math_to_expression(const ASTNode* node,
                                    const ReadContext& context,
                                    const std::string& where) {
  if (node == nullptr) {
    throw Error(ErrorKind::kExpression, "Missing math in " + where + ".",
                "sbml");
  }
  return ToExpression(context, where).convert(node);
}

ASTNode* expression_to_sbml_math(const AstNode& ast,
                                 const WriteContext& context) {
  return ToSbml(context).convert(ast);
}

}  // namespace qspforge

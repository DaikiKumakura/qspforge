#include "expression/parser.h"

#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include "errors.h"

namespace qspforge {

namespace {

const FunctionInfo kFunctions[] = {
    {"exp", 1, 1},   {"log", 1, 1},     {"log10", 1, 1},     {"sqrt", 1, 1},
    {"abs", 1, 1},   {"floor", 1, 1},   {"ceiling", 1, 1},   {"pow", 2, 2},
    {"min", 2, -1},  {"max", 2, -1},    {"piecewise", 3, -1}, {"amount", 1, 1},
};

enum class TokenType { kNumber, kIdent, kOperator, kLParen, kRParen, kComma, kEnd };

struct Token {
  TokenType type;
  std::string text;
  double value = 0.0;
  int position = 0;  // 1-based
};

[[noreturn]] void syntax_error(const std::string& source,
                               const std::string& detail, int position) {
  std::string message = "Invalid expression '" + source + "': " + detail;
  if (position > 0) message += " at position " + std::to_string(position);
  throw Error(ErrorKind::kExpression, message + ".");
}

std::vector<Token> tokenize(const std::string& s) {
  std::vector<Token> tokens;
  std::size_t i = 0;
  const std::size_t n = s.size();
  while (i < n) {
    const char c = s[i];
    const int pos = static_cast<int>(i) + 1;
    if (c == ' ' || c == '\t') {
      ++i;
      continue;
    }
    if (std::isdigit(static_cast<unsigned char>(c))) {
      const std::size_t start = i;
      while (i < n && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
      if (i < n && s[i] == '.') {
        ++i;
        while (i < n && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
      }
      if (i < n && (s[i] == 'e' || s[i] == 'E')) {
        std::size_t j = i + 1;
        if (j < n && (s[j] == '+' || s[j] == '-')) ++j;
        if (j < n && std::isdigit(static_cast<unsigned char>(s[j]))) {
          i = j;
          while (i < n && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
        } else {
          syntax_error(s, "malformed exponent in number",
                       static_cast<int>(i) + 1);
        }
      }
      if (i < n && (std::isalpha(static_cast<unsigned char>(s[i])) ||
                    s[i] == '_' || s[i] == '.')) {
        syntax_error(s, "malformed number", pos);
      }
      const std::string text = s.substr(start, i - start);
      errno = 0;
      const double v = std::strtod(text.c_str(), nullptr);
      if (errno == ERANGE && std::isinf(v)) {
        syntax_error(s, "number '" + text + "' is too large", pos);
      }
      tokens.push_back({TokenType::kNumber, text, v, pos});
      continue;
    }
    if (std::isalpha(static_cast<unsigned char>(c)) || c == '_') {
      const std::size_t start = i;
      while (i < n && (std::isalnum(static_cast<unsigned char>(s[i])) ||
                       s[i] == '_')) {
        ++i;
      }
      tokens.push_back({TokenType::kIdent, s.substr(start, i - start), 0.0,
                        pos});
      continue;
    }
    if (c == '(') {
      tokens.push_back({TokenType::kLParen, "(", 0.0, pos});
      ++i;
      continue;
    }
    if (c == ')') {
      tokens.push_back({TokenType::kRParen, ")", 0.0, pos});
      ++i;
      continue;
    }
    if (c == ',') {
      tokens.push_back({TokenType::kComma, ",", 0.0, pos});
      ++i;
      continue;
    }
    const std::string two = s.substr(i, 2);
    if (two == "<=" || two == ">=" || two == "==" || two == "!=" ||
        two == "&&" || two == "||") {
      tokens.push_back({TokenType::kOperator, two, 0.0, pos});
      i += 2;
      continue;
    }
    if (c == '+' || c == '-' || c == '*' || c == '/' || c == '^' || c == '<' ||
        c == '>' || c == '!') {
      tokens.push_back({TokenType::kOperator, std::string(1, c), 0.0, pos});
      ++i;
      continue;
    }
    if (c == '=') {
      syntax_error(s, "'=' is not an operator (use '==' to compare)", pos);
    }
    if (c == '&' || c == '|') {
      syntax_error(s, std::string("'") + c + "' is not an operator (use '" + c +
                          c + "')",
                   pos);
    }
    syntax_error(s, std::string("unexpected character '") + c + "'", pos);
  }
  tokens.push_back({TokenType::kEnd, "", 0.0, static_cast<int>(n) + 1});
  return tokens;
}

bool is_comparison(const std::string& op) {
  return op == "<" || op == "<=" || op == ">" || op == ">=" || op == "==" ||
         op == "!=";
}

class Parser {
 public:
  Parser(const std::string& source, std::vector<Token> tokens)
      : source_(source), tokens_(std::move(tokens)), pos_(0) {}

  AstPtr parse() {
    if (tokens_.size() == 1) syntax_error(source_, "the expression is empty", 0);
    AstPtr e = parse_or();
    if (current().type != TokenType::kEnd) {
      unexpected();
    }
    return e;
  }

 private:
  const std::string& source_;
  std::vector<Token> tokens_;
  std::size_t pos_;

  const Token& current() const { return tokens_[pos_]; }

  bool is_op(const char* op) const {
    return current().type == TokenType::kOperator && current().text == op;
  }

  [[noreturn]] void unexpected() const {
    const Token& t = current();
    if (t.type == TokenType::kEnd) {
      syntax_error(source_, "unexpected end of expression", t.position);
    }
    syntax_error(source_, "unexpected '" + t.text + "'", t.position);
  }

  AstPtr make_binary(const std::string& op, AstPtr lhs, AstPtr rhs, int pos) {
    AstPtr n = std::make_unique<AstNode>(AstNode::Kind::kBinary, op, pos);
    n->args.push_back(std::move(lhs));
    n->args.push_back(std::move(rhs));
    return n;
  }

  AstPtr parse_or() {
    AstPtr lhs = parse_and();
    while (is_op("||")) {
      const int pos = current().position;
      ++pos_;
      lhs = make_binary("||", std::move(lhs), parse_and(), pos);
    }
    return lhs;
  }

  AstPtr parse_and() {
    AstPtr lhs = parse_comparison();
    while (is_op("&&")) {
      const int pos = current().position;
      ++pos_;
      lhs = make_binary("&&", std::move(lhs), parse_comparison(), pos);
    }
    return lhs;
  }

  AstPtr parse_comparison() {
    AstPtr lhs = parse_additive();
    if (current().type == TokenType::kOperator && is_comparison(current().text)) {
      const std::string op = current().text;
      const int pos = current().position;
      ++pos_;
      AstPtr rhs = parse_additive();
      if (current().type == TokenType::kOperator &&
          is_comparison(current().text)) {
        syntax_error(source_,
                     "comparisons cannot be chained (use '&&' to combine them)",
                     current().position);
      }
      return make_binary(op, std::move(lhs), std::move(rhs), pos);
    }
    return lhs;
  }

  AstPtr parse_additive() {
    AstPtr lhs = parse_term();
    while (is_op("+") || is_op("-")) {
      const std::string op = current().text;
      const int pos = current().position;
      ++pos_;
      lhs = make_binary(op, std::move(lhs), parse_term(), pos);
    }
    return lhs;
  }

  AstPtr parse_term() {
    AstPtr lhs = parse_unary();
    while (is_op("*") || is_op("/")) {
      const std::string op = current().text;
      const int pos = current().position;
      ++pos_;
      lhs = make_binary(op, std::move(lhs), parse_unary(), pos);
    }
    return lhs;
  }

  AstPtr parse_unary() {
    if (is_op("-") || is_op("+") || is_op("!")) {
      const std::string op = current().text;
      const int pos = current().position;
      ++pos_;
      AstPtr n = std::make_unique<AstNode>(AstNode::Kind::kUnary, op, pos);
      n->args.push_back(parse_unary());
      return n;
    }
    return parse_power();
  }

  AstPtr parse_power() {
    AstPtr base = parse_primary();
    if (is_op("^")) {
      const int pos = current().position;
      ++pos_;
      return make_binary("^", std::move(base), parse_unary(), pos);
    }
    return base;
  }

  AstPtr parse_primary() {
    const Token t = current();
    switch (t.type) {
      case TokenType::kNumber:
        ++pos_;
        return AstNode::number(t.value, t.position);
      case TokenType::kLParen: {
        ++pos_;
        AstPtr e = parse_or();
        if (current().type != TokenType::kRParen) {
          if (current().type == TokenType::kEnd) {
            syntax_error(source_, "missing ')'", t.position);
          }
          unexpected();
        }
        ++pos_;
        return e;
      }
      case TokenType::kIdent:
        ++pos_;
        if (current().type == TokenType::kLParen) {
          return parse_call(t);
        }
        if (find_function(t.text) != nullptr) {
          syntax_error(source_,
                       "function '" + t.text + "' must be called with '()'",
                       t.position);
        }
        if (t.text == "TRUE" || t.text == "FALSE") {
          syntax_error(source_,
                       "'" + t.text + "' is not available in expressions",
                       t.position);
        }
        return std::make_unique<AstNode>(AstNode::Kind::kSymbol, t.text,
                                         t.position);
      default:
        unexpected();
    }
  }

  AstPtr parse_call(const Token& name) {
    const FunctionInfo* fn = find_function(name.text);
    if (fn == nullptr) {
      syntax_error(source_, "unknown function '" + name.text + "'",
                   name.position);
    }
    ++pos_;  // '('
    std::vector<AstPtr> args;
    if (current().type != TokenType::kRParen) {
      while (true) {
        args.push_back(parse_or());
        if (current().type == TokenType::kComma) {
          ++pos_;
          continue;
        }
        break;
      }
    }
    if (current().type != TokenType::kRParen) {
      if (current().type == TokenType::kEnd) {
        syntax_error(source_, "missing ')' for call to '" + name.text + "'",
                     name.position);
      }
      unexpected();
    }
    ++pos_;

    const int n = static_cast<int>(args.size());
    if (n < fn->min_args || (fn->max_args >= 0 && n > fn->max_args)) {
      std::string expected;
      if (fn->max_args == fn->min_args) {
        expected = std::to_string(fn->min_args);
      } else if (fn->max_args < 0) {
        expected = "at least " + std::to_string(fn->min_args);
      } else {
        expected = std::to_string(fn->min_args) + " to " +
                   std::to_string(fn->max_args);
      }
      syntax_error(source_,
                   "function '" + name.text + "' takes " + expected +
                       " argument(s) but " + std::to_string(n) + " given",
                   name.position);
    }
    if (name.text == "piecewise" && n % 2 == 0) {
      syntax_error(source_,
                   "piecewise() needs value, condition pairs followed by an "
                   "otherwise value (an odd number of arguments)",
                   name.position);
    }
    if (name.text == "amount") {
      if (args[0]->kind != AstNode::Kind::kSymbol) {
        syntax_error(source_, "amount() takes a species identifier",
                     name.position);
      }
      return std::make_unique<AstNode>(AstNode::Kind::kAmount, args[0]->text,
                                       name.position);
    }
    AstPtr call =
        std::make_unique<AstNode>(AstNode::Kind::kCall, name.text, name.position);
    call->args = std::move(args);
    return call;
  }
};

std::string number_to_string(double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

}  // namespace

const FunctionInfo* find_function(const std::string& name) {
  for (const auto& fn : kFunctions) {
    if (name == fn.name) return &fn;
  }
  return nullptr;
}

bool is_reserved_word(const std::string& name) {
  return name == "time" || name == "pi" || name == "TRUE" || name == "FALSE" ||
         find_function(name) != nullptr;
}

AstPtr parse_expression(const std::string& text) {
  return Parser(text, tokenize(text)).parse();
}

std::string ast_to_string(const AstNode& node) {
  switch (node.kind) {
    case AstNode::Kind::kNumber:
      return number_to_string(node.value);
    case AstNode::Kind::kSymbol:
      return node.text;
    case AstNode::Kind::kAmount:
      return "amount(" + node.text + ")";
    case AstNode::Kind::kUnary:
      return "(" + node.text + ast_to_string(*node.args[0]) + ")";
    case AstNode::Kind::kBinary:
      return "(" + ast_to_string(*node.args[0]) + " " + node.text + " " +
             ast_to_string(*node.args[1]) + ")";
    case AstNode::Kind::kCall: {
      std::string out = node.text + "(";
      for (std::size_t i = 0; i < node.args.size(); ++i) {
        if (i > 0) out += ", ";
        out += ast_to_string(*node.args[i]);
      }
      return out + ")";
    }
    case AstNode::Kind::kConvert:
      return "(" + number_to_string(node.value) + " * " +
             ast_to_string(*node.args[0]) + ")";
  }
  return "";
}

}  // namespace qspforge

// Abstract syntax tree of the qspforge expression language (spec 02 §2.11).

#ifndef QSPFORGE_EXPRESSION_AST_H
#define QSPFORGE_EXPRESSION_AST_H

#include <memory>
#include <string>
#include <vector>

namespace qspforge {

struct AstNode;
using AstPtr = std::unique_ptr<AstNode>;

struct AstNode {
  enum class Kind {
    kNumber,   // value
    kSymbol,   // text = identifier
    kAmount,   // amount(text)
    kUnary,    // text = "-", "+", "!"; args[0]
    kBinary,   // text = operator; args[0], args[1]
    kCall,     // text = function name; args
    kConvert   // unit conversion inserted by the checker: value * args[0]
  };

  Kind kind;
  std::string text;
  double value = 0.0;
  int position = 0;  // 1-based column in the source text
  std::vector<AstPtr> args;

  AstNode(Kind k, std::string t, int pos)
      : kind(k), text(std::move(t)), position(pos) {}

  static AstPtr number(double v, int pos) {
    AstPtr n = std::make_unique<AstNode>(Kind::kNumber, "", pos);
    n->value = v;
    return n;
  }
};

// Re-prints an AST in a canonical fully parenthesised form (for tests and
// messages).
std::string ast_to_string(const AstNode& node);

}  // namespace qspforge

#endif  // QSPFORGE_EXPRESSION_AST_H

// Lexer and recursive-descent parser (spec 02 §2.11, D-023).
//
// Grammar (lowest to highest precedence):
//   expr       := or
//   or         := and ('||' and)*
//   and        := comparison ('&&' comparison)*
//   comparison := additive [('<'|'<='|'>'|'>='|'=='|'!=') additive]
//                 (non-associative)
//   additive   := term (('+'|'-') term)*
//   term       := unary (('*'|'/') unary)*
//   unary      := ('-'|'+'|'!') unary | power
//   power      := primary ['^' unary]          (right-associative)
//   primary    := number | identifier | call | '(' expr ')'
//   call       := identifier '(' [expr (',' expr)*] ')'
//   number     := [0-9]+ ('.' [0-9]*)? ([eE] [+-]? [0-9]+)?
// Thus -x^2 = -(x^2) and 2^-1 = 2^(-1).

#ifndef QSPFORGE_EXPRESSION_PARSER_H
#define QSPFORGE_EXPRESSION_PARSER_H

#include <string>

#include "expression/ast.h"

namespace qspforge {

// Parses `text`; throws Error (expression) with the column of the problem.
// Checks syntax, function names and arities, and reserved words, but not
// symbol resolution or types.
AstPtr parse_expression(const std::string& text);

// Function table.
struct FunctionInfo {
  const char* name;
  int min_args;
  int max_args;  // -1 = unbounded
};
const FunctionInfo* find_function(const std::string& name);

bool is_reserved_word(const std::string& name);

}  // namespace qspforge

#endif  // QSPFORGE_EXPRESSION_PARSER_H

// Conversion of the R-side symbol table to the native SymbolTable.

#ifndef QSPFORGE_MODEL_SYMBOLS_H
#define QSPFORGE_MODEL_SYMBOLS_H

#include "expression/check.h"
#include "native.h"  // cpp11 must precede R headers

namespace qspforge {

// table: list(names = chr, kinds = chr, units = chr, amount_units = chr)
SymbolTable symbol_table_from_r(SEXP table);

// TRUE when the R symbol table list has `lenient = TRUE` (unit_check =
// "report"; spec 02 section 2.16, revised 2026-12-06).
bool symbol_table_lenient(SEXP table);

}  // namespace qspforge

#endif  // QSPFORGE_MODEL_SYMBOLS_H

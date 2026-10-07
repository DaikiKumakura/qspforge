// Conversion of the R-side symbol table to the native SymbolTable.

#ifndef QSPFORGE_MODEL_SYMBOLS_H
#define QSPFORGE_MODEL_SYMBOLS_H

#include "native.h"  // cpp11 must precede R headers

#include "expression/check.h"

namespace qspforge {

// table: list(names = chr, kinds = chr, units = chr, amount_units = chr)
SymbolTable symbol_table_from_r(SEXP table);

}  // namespace qspforge

#endif  // QSPFORGE_MODEL_SYMBOLS_H

// Number serialisation for RFC 8785 JSON Canonicalization Scheme (spec D-151):
// the ECMAScript Number.prototype.toString algorithm for finite doubles.

#ifndef QSPFORGE_UTIL_JCS_H
#define QSPFORGE_UTIL_JCS_H

#include <string>

namespace qspforge {

// Shortest round-trip decimal representation of a finite double formatted per
// ECMAScript Number::toString. Throws qspforge::Error (io) for NaN/Inf.
std::string jcs_number(double x);

}  // namespace qspforge

#endif  // QSPFORGE_UTIL_JCS_H

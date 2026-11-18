/*
 * Hand-written libSBML configuration for qspforge (spec D-196): replaces the
 * CMake-generated header of libSBML 5.21.2.
 *
 * Features: expat XML parser (USE_EXPAT is defined on the command line),
 * no zlib/bzip2, no package extensions, standard C headers present.
 */

#ifndef LIBSBML_CONFIG_COMMON_H
#define LIBSBML_CONFIG_COMMON_H 1

#define HAVE_EXPAT_H 1
#define HAVE_ERRNO_H 1
#define STDC_HEADERS 1
#define HAVE_MATH_H 1
#define HAVE_SYS_TYPES_H 1
#define HAVE_LIBM 1

#include <sbml/common/libsbml-config-packages.h>

#endif /* LIBSBML_CONFIG_COMMON_H */

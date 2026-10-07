/*
 * Hand-written replacement for the CMake GenerateExportHeader output of
 * SUNDIALS 7.9.0 (spec D-195). SUNDIALS is compiled directly into the
 * qspforge shared library, so no symbol export decoration is needed.
 */

#ifndef SUNDIALS_EXPORT_H
#define SUNDIALS_EXPORT_H

#define SUNDIALS_STATIC_DEFINE
#define SUNDIALS_EXPORT
#define SUNDIALS_NO_EXPORT

#define SUNDIALS_DEPRECATED
#define SUNDIALS_DEPRECATED_ATTRIBUTE
#define SUNDIALS_DEPRECATED_EXPORT SUNDIALS_EXPORT SUNDIALS_DEPRECATED
#define SUNDIALS_DEPRECATED_NO_EXPORT SUNDIALS_NO_EXPORT SUNDIALS_DEPRECATED

#endif /* SUNDIALS_EXPORT_H */

/*
 * Hand-written SUNDIALS configuration header for qspforge (spec D-195).
 *
 * Replaces the CMake-generated include/sundials/sundials_config.h of
 * SUNDIALS 7.9.0 (template: include/sundials/sundials_config.in).
 *
 * Fixed build options:
 *   - double precision, 64-bit sunindextype, counters of type long int
 *   - no MPI, GPU, LAPACK, KLU, Fortran, Python or third-party libraries
 *   - no profiling, monitoring or logging output (logging level 0)
 *   - argument error checks enabled
 *   - modules: CVODES, IDAS, KINSOL, NVECTOR_SERIAL, SUNMATRIX_DENSE,
 *     SUNMATRIX_BAND, SUNMATRIX_SPARSE, SUNLINSOL_DENSE, SUNLINSOL_BAND,
 *     SUNNONLINSOL_NEWTON, SUNNONLINSOL_FIXEDPOINT
 *
 * Do not change these values without revising docs/design and re-running all
 * reference tests.
 */

#ifndef _SUNDIALS_CONFIG_H
#define _SUNDIALS_CONFIG_H

#include "sundials/sundials_export.h"

#if defined(__cplusplus)
#define SUNDIALS_NOEXCEPT noexcept
#else
#define SUNDIALS_NOEXCEPT
#endif

/* Deprecation warnings are disabled. */
#ifndef SUNDIALS_DEPRECATED_MSG
#define SUNDIALS_DEPRECATED_MSG(msg)
#endif

#ifndef SUNDIALS_DEPRECATED_EXPORT_MSG
#define SUNDIALS_DEPRECATED_EXPORT_MSG(msg) \
  SUNDIALS_EXPORT SUNDIALS_DEPRECATED_MSG(msg)
#endif

#ifndef SUNDIALS_DEPRECATED_NO_EXPORT_MSG
#define SUNDIALS_DEPRECATED_NO_EXPORT_MSG(msg) \
  SUNDIALS_NO_EXPORT SUNDIALS_DEPRECATED_MSG(msg)
#endif

#define SUNDIALS_VERSION "7.9.0"
#define SUNDIALS_VERSION_MAJOR 7
#define SUNDIALS_VERSION_MINOR 9
#define SUNDIALS_VERSION_PATCH 0
#define SUNDIALS_VERSION_LABEL ""
#define SUNDIALS_GIT_VERSION ""

/* Compiler feature probes are left undefined (portable fallbacks). */

#define SUNDIALS_DOUBLE_PRECISION 1

#define SUNDIALS_INT64_T 1

#define SUNDIALS_INDEX_TYPE int64_t

#define SUNDIALS_COUNTER_TYPE long int

#define SUNDIALS_ENABLE_ERROR_CHECKS

#define SUNDIALS_LOGGING_LEVEL 0

#define SUN_C_COMPILER "unknown"
#define SUN_C_COMPILER_VERSION "unknown"
#define SUN_C_COMPILER_FLAGS ""

#define SUN_CXX_COMPILER "unknown"
#define SUN_CXX_COMPILER_VERSION "unknown"
#define SUN_CXX_COMPILER_FLAGS ""

#define SUN_FORTRAN_COMPILER ""
#define SUN_FORTRAN_COMPILER_VERSION ""
#define SUN_FORTRAN_COMPILER_FLAGS ""

#define SUN_BUILD_TYPE "Release"

#define SUN_JOB_ID ""
#define SUN_JOB_START_TIME ""

#define SUN_TPL_LIST ""
#define SUN_TPL_LIST_SIZE "0"

#define SUNDIALS_SPACK_VERSION ""

#define SUN_MPI_C_COMPILER ""
#define SUN_MPI_C_VERSION ""
#define SUN_MPI_CXX_COMPILER ""
#define SUN_MPI_CXX_VERSION ""
#define SUN_MPI_FORTRAN_COMPILER ""
#define SUN_MPI_FORTRAN_VERSION ""

#define SUNDIALS_MPI_ENABLED 0

#define SUNDIALS_SUPERLUMT_THREAD_TYPE ""

#define SUNDIALS_CVODES 1
#define SUNDIALS_IDAS 1
#define SUNDIALS_KINSOL 1
#define SUNDIALS_NVECTOR_SERIAL 1
#define SUNDIALS_SUNMATRIX_DENSE 1
#define SUNDIALS_SUNMATRIX_BAND 1
#define SUNDIALS_SUNMATRIX_SPARSE 1
#define SUNDIALS_SUNLINSOL_DENSE 1
#define SUNDIALS_SUNLINSOL_BAND 1
#define SUNDIALS_SUNNONLINSOL_NEWTON 1
#define SUNDIALS_SUNNONLINSOL_FIXEDPOINT 1

#endif /* _SUNDIALS_CONFIG_H */

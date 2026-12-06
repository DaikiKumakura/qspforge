/*
 * Forced-include shim for the vendored SUNDIALS C sources (spec D-195).
 *
 * Compiled code in an R package must not terminate the R process or write to
 * the C standard streams. SUNDIALS contains such calls in paths qspforge does
 * not use (abort error handler, debug printing, default log/error output).
 * Rather than editing vendored files, every C translation unit is compiled
 * with `-include sundials-config/qspforge_sundials_shim.h`, which redirects
 * those symbols to the implementations in src/sundials_shim.cpp:
 *
 *   abort          -> raises an R error
 *   printf / puts  -> R console (Rprintf)
 *   stdout/stderr  -> a stream that discards output
 *
 * qspforge installs its own SUNDIALS error handler, so these paths are only a
 * safety net. The system headers are included first so their declarations
 * are not affected by the macros below.
 */

#ifndef QSPFORGE_SUNDIALS_SHIM_H
#define QSPFORGE_SUNDIALS_SHIM_H

/* MinGW's default printf does not know %zu (sundials_utils.h); the ANSI
 * stdio implementation does. Must precede the first stdio.h include. */
#if defined(_WIN32) && !defined(__USE_MINGW_ANSI_STDIO)
#define __USE_MINGW_ANSI_STDIO 1
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h> /* strcpy in the patched vendored files */

#ifdef __cplusplus
extern "C" {
#endif

void qspforge_sundials_abort(void);
int qspforge_sundials_printf(const char* format, ...);
int qspforge_sundials_puts(const char* text);
FILE* qspforge_sundials_null_stream(void);

#ifdef __cplusplus
}
#endif

#undef abort
#define abort qspforge_sundials_abort
#undef printf
#define printf qspforge_sundials_printf
#undef puts
#define puts qspforge_sundials_puts
#undef stdout
#define stdout (qspforge_sundials_null_stream())
#undef stderr
#define stderr (qspforge_sundials_null_stream())

#endif /* QSPFORGE_SUNDIALS_SHIM_H */

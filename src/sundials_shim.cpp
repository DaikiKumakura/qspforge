// Implementations for src/sundials-config/qspforge_sundials_shim.h.
// See that header for why these exist (spec D-195).

#include <R.h>
#include <R_ext/Print.h>

#include <cstdarg>
#include <cstdio>

extern "C" {

void qspforge_sundials_abort(void) {
  Rf_error("SUNDIALS requested an abort (internal error in qspforge).");
}

int qspforge_sundials_printf(const char* format, ...) {
  va_list args;
  va_start(args, format);
  Rvprintf(format, args);
  va_end(args);
  return 0;
}

int qspforge_sundials_puts(const char* text) {
  Rprintf("%s\n", text);
  return 0;
}

// A process-wide stream that discards everything written to it. Opened once;
// static local initialisation is thread-safe in C++11 and later.
FILE* qspforge_sundials_null_stream(void) {
  static FILE* stream = [] {
#ifdef _WIN32
    FILE* f = std::fopen("NUL", "w");
#else
    FILE* f = std::fopen("/dev/null", "w");
#endif
    if (f == nullptr) {
      f = std::tmpfile();
    }
    return f;
  }();
  return stream;
}

}  // extern "C"

// Native SBML entry points (spec 05 §5.3). Internal; not part of the API.

#include <sbml/SBMLTypes.h>

#include <string>

#include "native.h"

extern "C" {

// Version of the vendored libSBML and the XML parser it was built with.
SEXP qspforge_libsbml_version_() {
  return qspforge::guard([&]() -> SEXP {
    return cpp11::as_sexp(
        (std::string(getLibSBMLDottedVersion()) + "/" +
         (isLibSBMLCompiledWith("expat") ? "expat" : "none"))
            .c_str());
  });
}

}  // extern "C"

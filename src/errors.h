// Error hierarchy for native code and its mapping to R condition classes.
//
// This header is the single place where C++ error kinds are mapped to the
// qspforge R condition classes (spec 02 §2.17, 06 §6.3). Native entry points
// never longjmp out of C++ frames: a qspforge::Error is converted into a
// plain list tagged "qspforge_native_error", which the R wrapper
// (R/native.R) turns into the corresponding condition.

#ifndef QSPFORGE_ERRORS_H
#define QSPFORGE_ERRORS_H

#include <stdexcept>
#include <string>
#include <utility>

namespace qspforge {

enum class ErrorKind {
  kGeneric,
  kValidation,
  kUnit,
  kExpression,
  kSolver,
  kEvent,
  kBackend,
  kIo
};

// R condition class for each error kind.
inline const char* error_kind_class(ErrorKind kind) {
  switch (kind) {
    case ErrorKind::kGeneric:
      return "qspforge_error";
    case ErrorKind::kValidation:
      return "qspforge_validation_error";
    case ErrorKind::kUnit:
      return "qspforge_unit_error";
    case ErrorKind::kExpression:
      return "qspforge_expression_error";
    case ErrorKind::kSolver:
      return "qspforge_solver_error";
    case ErrorKind::kEvent:
      return "qspforge_event_error";
    case ErrorKind::kBackend:
      return "qspforge_backend_error";
    case ErrorKind::kIo:
      return "qspforge_io_error";
  }
  return "qspforge_error";
}

class Error : public std::runtime_error {
 public:
  Error(ErrorKind kind, std::string message, std::string component = "",
        std::string component_id = "", std::string suggestion = "")
      : std::runtime_error(message),
        kind_(kind),
        component_(std::move(component)),
        component_id_(std::move(component_id)),
        suggestion_(std::move(suggestion)) {}

  ErrorKind kind() const { return kind_; }
  const std::string& component() const { return component_; }
  const std::string& component_id() const { return component_id_; }
  const std::string& suggestion() const { return suggestion_; }

 private:
  ErrorKind kind_;
  std::string component_;
  std::string component_id_;
  std::string suggestion_;
};

}  // namespace qspforge

#endif  // QSPFORGE_ERRORS_H

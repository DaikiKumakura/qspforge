specific_classes <- c(
  "qspforge_validation_error",
  "qspforge_unit_error",
  "qspforge_expression_error",
  "qspforge_solver_error",
  "qspforge_event_error",
  "qspforge_backend_error",
  "qspforge_io_error"
)

test_that("all eight error classes exist", {
  expect_setequal(
    qspforge:::qsp_error_classes,
    c("qspforge_error", specific_classes)
  )
})

test_that("specific errors inherit qspforge_error, error, condition", {
  for (cls in specific_classes) {
    cnd <- qspforge:::qsp_error(class = cls, message = "boom")
    expect_identical(
      class(cnd),
      c(cls, "qspforge_error", "error", "condition")
    )
  }
})

test_that("the generic class is not duplicated", {
  cnd <- qspforge:::qsp_error(message = "boom")
  expect_identical(class(cnd), c("qspforge_error", "error", "condition"))
})

test_that("qsp_abort signals a condition with all fields", {
  cnd <- tryCatch(
    qspforge:::qsp_abort(
      "Unit mismatch in rate.",
      class = "qspforge_unit_error",
      component = "reaction",
      component_id = "bind",
      suggestion = "Use concentration/time."
    ),
    qspforge_unit_error = function(e) e
  )
  expect_s3_class(cnd, "qspforge_unit_error")
  expect_identical(cnd$component, "reaction")
  expect_identical(cnd$component_id, "bind")
  expect_identical(cnd$suggestion, "Use concentration/time.")
  expect_null(cnd$issues)
  expect_identical(
    conditionMessage(cnd),
    paste(
      "Unit mismatch in rate.",
      "Component: reaction 'bind'",
      "Suggestion: Use concentration/time.",
      sep = "\n"
    )
  )
})

test_that("empty optional fields are stored as NULL", {
  cnd <- qspforge:::qsp_error(
    message = "x",
    component = "",
    component_id = "",
    suggestion = ""
  )
  expect_null(cnd$component)
  expect_null(cnd$component_id)
  expect_null(cnd$suggestion)
  expect_identical(conditionMessage(cnd), "x")
})

test_that("issues are only allowed on validation errors", {
  issues <- data.frame(
    class = "qspforge_validation_error",
    component = "parameter",
    component_id = "CL",
    message = "duplicate ID",
    suggestion = NA_character_
  )
  cnd <- qspforge:::qsp_error(
    class = "qspforge_validation_error",
    message = "Model is invalid.",
    issues = issues
  )
  expect_identical(cnd$issues, issues)
  expect_error(
    qspforge:::qsp_error(
      class = "qspforge_unit_error",
      message = "x",
      issues = issues
    ),
    "issues are only allowed"
  )
})

test_that("unknown classes and malformed fields are internal errors", {
  expect_error(
    qspforge:::qsp_error(class = "qspforge_typo_error", message = "x"),
    "unknown qspforge condition class"
  )
  expect_error(
    qspforge:::qsp_error(message = c("a", "b")),
    "message must be a single string"
  )
  expect_error(
    qspforge:::qsp_error(message = "x", component = 1),
    "single strings"
  )
})

test_that("qsp_warn signals a qspforge_warning", {
  expect_warning(
    qspforge:::qsp_warn("did not converge"),
    class = "qspforge_warning"
  )
})

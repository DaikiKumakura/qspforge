test_that("the linked SUNDIALS library is version 7.9.0", {
  expect_identical(qspforge:::qsp_sundials_version(), "7.9.0")
})

test_that("CVODES integrates exponential decay to the analytic solution", {
  y0 <- 100
  k <- 0.3
  t_end <- 10
  y <- qspforge:::qsp_native(
    qspforge:::qspforge_cvodes_decay_,
    y0,
    k,
    t_end,
    1e-10,
    1e-12
  )
  expected <- y0 * exp(-k * t_end)
  expect_lte(abs(y - expected) / expected, 1e-6)
})

test_that("IDAS and KINSOL are linked", {
  expect_true(qspforge:::qsp_native(qspforge:::qspforge_solver_link_check_))
})

test_that("native errors become classed R conditions", {
  kinds <- c(
    generic = "qspforge_error",
    validation = "qspforge_validation_error",
    unit = "qspforge_unit_error",
    expression = "qspforge_expression_error",
    solver = "qspforge_solver_error",
    event = "qspforge_event_error",
    backend = "qspforge_backend_error",
    io = "qspforge_io_error"
  )
  for (kind in names(kinds)) {
    cnd <- tryCatch(
      qspforge:::qsp_native(
        qspforge:::qspforge_test_throw_,
        kind,
        "native failure"
      ),
      qspforge_error = function(e) e
    )
    expect_s3_class(cnd, kinds[[kind]])
    expect_s3_class(cnd, "qspforge_error")
    expect_identical(cnd$component, "parameter")
    expect_identical(cnd$component_id, "CL")
    expect_identical(cnd$suggestion, "Check the parameter definition.")
    expect_match(conditionMessage(cnd), "^native failure\n")
  }
})

test_that("non-qspforge C++ exceptions become plain R errors", {
  expect_error(
    qspforge:::qsp_native(
      qspforge:::qspforge_test_throw_,
      "no_such_kind",
      "x"
    ),
    "unknown error kind"
  )
})

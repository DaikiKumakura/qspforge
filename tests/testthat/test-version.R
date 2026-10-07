test_that("model schema version is fixed and independent of package version", {
  expect_identical(qspforge:::qsp_schema_version, "1.0")
  expect_false(
    identical(
      qspforge:::qsp_schema_version,
      as.character(utils::packageVersion("qspforge"))
    )
  )
})

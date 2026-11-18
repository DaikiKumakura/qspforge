io_model <- function() {
  qsp_model("TMDD example", time_unit = "h", description = "for I/O tests") |>
    add_compartment("central", 2, "L", label = "Central") |>
    add_species("L", "central", 10, "nmol/L") |>
    add_species("R", "central", 5, "nmol/L", label = "receptor") |>
    add_species("P", "central", 0, "nmol", initial_type = "amount") |>
    add_state("Tumor", 100, "mm3", nonnegative = TRUE) |>
    add_parameter("kon", 0.3, "L/nmol/h") |>
    add_parameter("koff", 0.1, "1/h") |>
    add_parameter("kel", 0.2, "1/h") |>
    add_parameter("kg", 0.01, "1/h") |>
    add_parameter("t_stop", 24, "h") |>
    add_parameter("R0", 5, "nmol/L") |>
    add_reaction("bind", "L + R <-> P", forward_rate = "kon * L * R",
                 reverse_rate = "koff * P") |>
    add_reaction("elim", "L ->", rate = "kel * L") |>
    add_ode("Tumor", "kg * Tumor") |>
    add_rule("initial", "R", "R0") |>
    add_event("stop", "time >= t_stop", c(kel = "0"), delay = 1,
              priority = 2) |>
    add_observable("RO", "P / (R + P)", "1")
}

local_model_file <- function(env = parent.frame()) {
  withr::local_tempfile(fileext = ".qsp.json", .local_envir = env)
}

test_that("write -> read gives the same model", {
  m <- io_model()
  path <- local_model_file()
  expect_identical(write_model(m, path), path)
  back <- read_model(path)
  expect_s3_class(back, "qsp_model")
  expect_identical(qspforge:::qsp_canonical_json(qspforge:::qsp_model_document(back)),
                   qspforge:::qsp_canonical_json(qspforge:::qsp_model_document(m)))
  expect_identical(qspforge:::qsp_model_hash(back), qspforge:::qsp_model_hash(m))
  expect_identical(back$events$stop$delay, 1)
  expect_identical(back$species$P$initial_type, "amount")
  r1 <- simulate(m, times = c(0, 10, 30))
  r2 <- simulate(back, times = c(0, 10, 30))
  expect_identical(r1$values, r2$values)
})

test_that("write -> read -> write is byte-identical", {
  m <- io_model()
  m$metadata <- list(author = "test", tags = list("a", "b"), version = 2,
                     reviewed = TRUE, note = NULL)
  p1 <- local_model_file()
  p2 <- local_model_file()
  write_model(m, p1)
  write_model(read_model(p1), p2)
  expect_identical(readBin(p1, "raw", file.size(p1)),
                   readBin(p2, "raw", file.size(p2)))
})

test_that("files use sorted keys, two-space indentation and LF endings", {
  path <- local_model_file()
  write_model(io_model(), path)
  bytes <- readBin(path, "raw", file.size(path))
  expect_false(any(bytes == as.raw(0x0d)))
  expect_identical(utils::tail(bytes, 1), as.raw(0x0a))
  lines <- readLines(path, encoding = "UTF-8")
  expect_identical(lines[1], "{")
  top_keys <- sub('^  "([^"]+)".*$', "\\1", grep('^  "', lines, value = TRUE))
  expect_identical(top_keys, sort(top_keys, method = "radix"))
  expect_true(any(lines == '  "schema_version": "1.0",'))
})

test_that("the model hash of a fixed model is stable (golden value)", {
  m <- qsp_model("PK model", time_unit = "h") |>
    add_compartment("central", volume = 3, unit = "L") |>
    add_species("Drug", compartment = "central", initial = 0, unit = "mg/L") |>
    add_parameter("CL", value = 5, unit = "L/h") |>
    add_ode(target = "Drug", rhs = "-CL / central * Drug",
            basis = "concentration")
  expect_identical(
    qspforge:::qsp_canonical_json(qspforge:::qsp_model_document(m)),
    paste0(
      '{"compartments":{"central":{"label":null,"unit":"L","volume":3}},',
      '"description":null,"events":{},"metadata":{},"name":"PK model",',
      '"observables":{},"odes":{"Drug":{"basis":"concentration",',
      '"rhs":"-CL / central * Drug"}},"parameters":{"CL":{"label":null,',
      '"unit":"L/h","value":5}},"reactions":{},"rules":{},',
      '"schema_version":"1.0","species":{"Drug":{"boundary":false,',
      '"compartment":"central","initial":0,"initial_type":"concentration",',
      '"label":null,"nonnegative":true,"unit":"mg/L"}},"states":{},',
      '"time_unit":"h"}'
    )
  )
  expect_identical(
    qspforge:::qsp_model_hash(m),
    qspforge:::qsp_sha256(paste0(
      '{"compartments":{"central":{"label":null,"unit":"L","volume":3}},',
      '"description":null,"events":{},"name":"PK model",',
      '"observables":{},"odes":{"Drug":{"basis":"concentration",',
      '"rhs":"-CL / central * Drug"}},"parameters":{"CL":{"label":null,',
      '"unit":"L/h","value":5}},"reactions":{},"rules":{},',
      '"schema_version":"1.0","species":{"Drug":{"boundary":false,',
      '"compartment":"central","initial":0,"initial_type":"concentration",',
      '"label":null,"nonnegative":true,"unit":"mg/L"}},"states":{},',
      '"time_unit":"h"}'
    ))
  )
})

test_that("canonical JSON follows RFC 8785 for strings and key order", {
  cj <- qspforge:::qsp_canonical_json
  expect_identical(cj(list(b = 1, a = list(), c = NULL)),
                   '{"a":{},"b":1,"c":null}')
  expect_identical(cj("a\"b\\c\n\t\u0001é"),
                   '"a\\"b\\\\c\\n\\t\\u0001é"')
  # UTF-16 order: U+00E9 (0x00E9) sorts before U+1F600 (surrogate 0xD83D)
  expect_identical(cj(list("\U0001F600" = 1, "é" = 2, z = 3)),
                   paste0('{"z":3,"é":2,"\U0001F600":1}'))
  expect_identical(cj(list(1, "x", TRUE)), '[1,"x",true]')
  expect_error(cj(c(1, 2)), class = "qspforge_io_error")
  expect_error(cj(list(a = 1, a = 2)), class = "qspforge_io_error")
})

test_that("write_model validates arguments and the model", {
  m <- io_model()
  path <- local_model_file()
  expect_error(write_model(m, sub("\\.qsp\\.json$", ".json", path)),
               class = "qspforge_io_error")
  # SBML files are named .xml/.sbml, not .qsp.json
  expect_error(write_model(m, path, format = "sbml"),
               class = "qspforge_io_error")
  expect_error(write_model(m, path, format = "rds"), class = "qspforge_error")
  write_model(m, path)
  expect_error(write_model(m, path), class = "qspforge_io_error")
  expect_identical(write_model(m, path, overwrite = TRUE), path)
  bad <- m |> add_observable("O", "nope", "1")
  expect_error(write_model(bad, local_model_file()),
               class = "qspforge_validation_error")
  expect_error(write_model(m, file.path(tempdir(), "no_such_dir", "m.qsp.json")),
               class = "qspforge_io_error")
  leftovers <- list.files(dirname(path), pattern = "^\\.qspforge-")
  expect_length(leftovers, 0)
})

write_text <- function(text, env = parent.frame()) {
  path <- local_model_file(env)
  con <- file(path, "wb")
  writeBin(charToRaw(enc2utf8(text)), con)
  close(con)
  path
}

valid_text <- function() {
  path <- local_model_file()
  write_model(io_model(), path)
  paste(readLines(path, encoding = "UTF-8"), collapse = "\n")
}

test_that("read_model rejects malformed files with JSON pointers", {
  txt <- valid_text()
  bad <- list(
    sub('"name": "TMDD example"', '"name": "TMDD example", "extra": 1', txt),
    sub('"name": "TMDD example",\n', "", txt),
    sub('"volume": 2', '"volume": "2"', txt),
    sub('"schema_version": "1.0"', '"schema_version": "9.0"', txt),
    sub('"schema_version": "1.0"', '"schema_version": "0.1"', txt),
    sub('"nonnegative": true', '"nonnegative": "yes"', txt),
    sub('"name": "TMDD example"', '"name": "a", "name": "b"', txt),
    sub('"unit": "1/h"', '"unit": "per hour"', txt),
    "{ not json",
    "[]"
  )
  for (b in bad) {
    expect_false(identical(b, txt))
    path <- write_text(b)
    expect_error(read_model(path), class = "qspforge_io_error", info = b)
  }
  cnd <- tryCatch(read_model(write_text(sub('"volume": 2', '"volume": "2"', txt))),
                  qspforge_io_error = function(e) e)
  expect_identical(cnd$component, "/compartments/central/volume")
  cnd <- tryCatch(
    read_model(write_text(sub('"schema_version": "1.0"', '"schema_version": "9.0"', txt))),
    qspforge_io_error = function(e) e
  )
  expect_match(cnd$suggestion, "Upgrade qspforge")
})

test_that("read_model checks encoding and paths", {
  txt <- valid_text()
  bom <- local_model_file()
  con <- file(bom, "wb")
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw(enc2utf8(txt))), con)
  close(con)
  expect_error(read_model(bom), class = "qspforge_io_error")
  latin1 <- local_model_file()
  con <- file(latin1, "wb")
  writeBin(c(charToRaw('{"name": "'), as.raw(0xe9), charToRaw('"}')), con)
  close(con)
  expect_error(read_model(latin1), class = "qspforge_io_error")
  expect_error(read_model(file.path(tempdir(), "missing.qsp.json")),
               class = "qspforge_io_error")
  expect_error(read_model("model.json"), class = "qspforge_io_error")
  expect_error(read_model("m.qsp.json", format = "sbml"),
               class = "qspforge_io_error")
})

test_that("reading a model never evaluates embedded code (spec 6.9)", {
  marker <- file.path(tempdir(), "qspforge_pwned_marker")
  unlink(marker)
  code <- sprintf("file.create('%s')", gsub("\\\\", "/", marker))
  txt <- valid_text()
  evil <- sub('"label": "Central"',
              sprintf('"label": "%s"', gsub('"', '\\\\"', code)), txt)
  m <- read_model(write_text(evil))
  expect_identical(m$compartments$central$label, code)
  expect_false(file.exists(marker))
  evil_expr <- sub('"rhs": "kg \\* Tumor"',
                   sprintf('"rhs": "%s"', gsub('"', '\\\\"', code)), txt)
  expect_error(read_model(write_text(evil_expr)), class = "qspforge_io_error")
  expect_false(file.exists(marker))
})

test_that("the JSON schema accepts written files", {
  skip_if_not_installed("jsonvalidate")
  schema <- system.file("schema", "qsp-model-1.0.schema.json",
                        package = "qspforge")
  path <- local_model_file()
  write_model(io_model(), path)
  expect_true(jsonvalidate::json_validate(path, schema, engine = "ajv"))
})

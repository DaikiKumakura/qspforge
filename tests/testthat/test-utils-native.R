# --- SHA-256 (FIPS 180-4 / NIST test vectors) -------------------------------

test_that("SHA-256 matches NIST test vectors", {
  sha <- qspforge:::qsp_sha256
  expect_identical(
    sha(""),
    "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
  )
  expect_identical(
    sha("abc"),
    "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
  )
  expect_identical(
    sha("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
    "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
  )
  expect_identical(
    sha(paste0(
      "abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmn",
      "hijklmnoijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu"
    )),
    "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1"
  )
  expect_identical(
    sha(as.raw(rep(0x61, 1e6))),
    "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"
  )
})

test_that("SHA-256 agrees with tools::sha256sum across padding boundaries", {
  skip_if_not(exists("sha256sum", envir = asNamespace("tools")))
  for (n in c(0:3, 54:57, 62:66, 118:122, 127:129, 1000)) {
    bytes <- as.raw((seq_len(n) * 37L) %% 256L)
    path <- withr::local_tempfile()
    writeBin(bytes, path)
    expect_identical(
      qspforge:::qsp_sha256(bytes),
      unname(tools::sha256sum(path)),
      info = paste("n =", n)
    )
  }
})

test_that("SHA-256 of a string uses its UTF-8 bytes", {
  latin1 <- iconv("café", "UTF-8", "latin1")
  expect_identical(
    qspforge:::qsp_sha256(latin1),
    qspforge:::qsp_sha256(charToRaw(enc2utf8("café")))
  )
})

# --- RFC 8785 number serialisation ------------------------------------------

bits_to_double <- function(hex) {
  bytes <- as.raw(strtoi(substring(hex, seq(1, 15, 2), seq(2, 16, 2)), 16L))
  if (.Platform$endian == "little") {
    bytes <- rev(bytes)
  }
  readBin(bytes, "double", size = 8)
}

test_that("numbers follow the RFC 8785 Appendix B test vectors", {
  vectors <- c(
    "0000000000000000" = "0",
    "8000000000000000" = "0",
    "0000000000000001" = "5e-324",
    "8000000000000001" = "-5e-324",
    "7fefffffffffffff" = "1.7976931348623157e+308",
    "ffefffffffffffff" = "-1.7976931348623157e+308",
    "4340000000000000" = "9007199254740992",
    "c340000000000000" = "-9007199254740992",
    "4430000000000000" = "295147905179352830000",
    "44b52d02c7e14af5" = "9.999999999999997e+22",
    "44b52d02c7e14af6" = "1e+23",
    "44b52d02c7e14af7" = "1.0000000000000001e+23",
    "444b1ae4d6e2ef4e" = "999999999999999700000",
    "444b1ae4d6e2ef4f" = "999999999999999900000",
    "444b1ae4d6e2ef50" = "1e+21",
    "3eb0c6f7a0b5ed8c" = "9.999999999999997e-7",
    "3eb0c6f7a0b5ed8d" = "0.000001",
    "41b3de4355555553" = "333333333.3333332",
    "41b3de4355555554" = "333333333.33333325",
    "41b3de4355555555" = "333333333.3333333",
    "41b3de4355555556" = "333333333.3333334",
    "41b3de4355555557" = "333333333.33333343",
    "becbf647612f3696" = "-0.0000033333333333333333",
    "43143ff3c1cb0959" = "1424953923781206.2"
  )
  for (hex in names(vectors)) {
    expect_identical(
      qspforge:::qsp_jcs_number(bits_to_double(hex)),
      vectors[[hex]],
      info = hex
    )
  }
})

test_that("common model values serialise readably and round-trip", {
  x <- c(3, 0.1, 5, 1e-8, 1e-10, 168, 0.5, 2.5e-7, 123456.789, -42)
  out <- qspforge:::qsp_jcs_number(x)
  expect_identical(
    out,
    c(
      "3",
      "0.1",
      "5",
      "1e-8",
      "1e-10",
      "168",
      "0.5",
      "2.5e-7",
      "123456.789",
      "-42"
    )
  )
  # Round trip through jsonlite (the JSON reader used for model files).
  # base::as.numeric is not used: R's own strtod is not always correctly
  # rounded for 17-digit input (e.g. 2.396294150967151e-21).
  skip_if_not_installed("jsonlite")
  set.seed(1)
  y <- c(runif(500) * 10^sample(-30:30, 500, TRUE), rnorm(500))
  txt <- paste0("[", paste(qspforge:::qsp_jcs_number(y), collapse = ","), "]")
  expect_identical(unlist(jsonlite::parse_json(txt)), y)
})

test_that("non-finite numbers are rejected", {
  for (v in c(NaN, Inf, -Inf, NA_real_)) {
    expect_error(
      qspforge:::qsp_jcs_number(v),
      class = "qspforge_io_error"
    )
  }
})

# --- Philox4x32-10 and streams -----------------------------------------------

hex_words <- function(x) {
  # strtoi cannot parse values above 2^31 - 1; split into 16-bit halves.
  vapply(
    x,
    function(h) {
      strtoi(substr(h, 1, 4), 16L) * 65536 + strtoi(substr(h, 5, 8), 16L)
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

test_that("Philox4x32-10 matches the Random123 known-answer vectors", {
  run <- function(counter, key) {
    qspforge:::qsp_native(
      qspforge:::qspforge_philox_,
      hex_words(counter),
      hex_words(key)
    )
  }
  expect_identical(
    run(rep("00000000", 4), rep("00000000", 2)),
    hex_words(c("6627e8d5", "e169c58d", "bc57ac4c", "9b00dbd8"))
  )
  expect_identical(
    run(rep("ffffffff", 4), rep("ffffffff", 2)),
    hex_words(c("408f276d", "41c83b0e", "a20bc7c6", "6d5451fd"))
  )
  expect_identical(
    run(
      c("243f6a88", "85a308d3", "13198a2e", "03707344"),
      c("a4093822", "299f31d0")
    ),
    hex_words(c("d16cfe09", "94fdcceb", "5001e420", "24126ea1"))
  )
})

test_that("stream uniforms lie in (0, 1) and are reproducible", {
  u <- qspforge:::qsp_stream_uniforms(1, 7, "population", 1e5)
  expect_true(all(u > 0 & u < 1))
  expect_identical(u, qspforge:::qsp_stream_uniforms(1, 7, "population", 1e5))
  expect_identical(
    qspforge:::qsp_stream_uniforms(1, 7, "population", 10),
    u[1:10]
  )
  # Roughly uniform (exploratory sanity check, not a statistical test suite).
  expect_lt(abs(mean(u) - 0.5), 0.01)
  expect_lt(abs(var(u) - 1 / 12), 0.005)
})

test_that("streams differ by seed, subject and purpose", {
  base <- qspforge:::qsp_stream_uniforms(1, 1, "population", 4)
  expect_false(identical(
    base,
    qspforge:::qsp_stream_uniforms(2, 1, "population", 4)
  ))
  expect_false(identical(
    base,
    qspforge:::qsp_stream_uniforms(1, 2, "population", 4)
  ))
  expect_false(identical(
    base,
    qspforge:::qsp_stream_uniforms(1, 1, "stochastic", 4)
  ))
})

test_that("stream values follow the documented counter layout", {
  # Draw index j uses counter (j, 0, subject, purpose), key (seed, "QSPF").
  block <- qspforge:::qsp_native(
    qspforge:::qspforge_philox_,
    c(3, 0, 9, 1),
    c(42, hex_words("51535046"))
  )
  to_u <- function(a, b) ((a %/% 32) * 2^26 + (b %/% 64) + 0.5) / 2^53
  u <- qspforge:::qsp_stream_uniforms(42, 9, "population", 8)
  expect_identical(u[7], to_u(block[1], block[2]))
  expect_identical(u[8], to_u(block[3], block[4]))
})

test_that("invalid stream arguments are rejected", {
  expect_error(
    qspforge:::qsp_stream_uniforms(-1, 1, "population", 1),
    class = "qspforge_error"
  )
  expect_error(
    qspforge:::qsp_stream_uniforms(1.5, 1, "population", 1),
    class = "qspforge_error"
  )
  expect_error(
    qspforge:::qsp_stream_uniforms(1, 1, "population", -1),
    class = "qspforge_error"
  )
})

# --- Normal quantile ---------------------------------------------------------

test_that("AS 241 normal quantile agrees with stats::qnorm", {
  p <- c(
    2^-53,
    1e-15,
    1e-10,
    1e-6,
    0.001,
    0.025,
    0.075,
    0.0749,
    0.0751,
    seq(0.01, 0.99, by = 0.01),
    0.9249,
    0.9251,
    0.975,
    0.999,
    1 - 1e-10,
    1 - 2^-53
  )
  z <- qspforge:::qsp_normal_quantile(p)
  expect_equal(z, stats::qnorm(p), tolerance = 1e-14)
  u <- qspforge:::qsp_stream_uniforms(1, 1, "population", 2e4)
  expect_equal(
    qspforge:::qsp_normal_quantile(u),
    stats::qnorm(u),
    tolerance = 1e-14
  )
})

test_that("normal quantile rejects p outside (0, 1)", {
  for (p in c(0, 1, -0.1, 1.1, NA_real_)) {
    expect_error(qspforge:::qsp_normal_quantile(p), class = "qspforge_error")
  }
})

# Thin wrappers around native utility routines (spec D-090, D-151, D-191).

# Lowercase hex SHA-256 of a raw vector or of the UTF-8 bytes of a string.
qsp_sha256 <- function(x) {
  if (is.character(x)) {
    if (length(x) != 1L || is.na(x)) {
      stop("internal error: x must be a single string", call. = FALSE)
    }
    x <- charToRaw(enc2utf8(x))
  }
  qsp_native(qspforge_sha256_, x)
}

# ECMAScript / RFC 8785 number serialisation of a double vector.
qsp_jcs_number <- function(x) {
  qsp_native(qspforge_jcs_number_, as.double(x))
}

qsp_random_purpose <- c(
  population = 1,
  stochastic = 2,
  global_sensitivity = 3,
  bootstrap = 4,
  fit_multistart = 5
)

# First n uniforms in (0, 1) of the stream (seed, subject, purpose).
qsp_stream_uniforms <- function(seed, subject, purpose, n) {
  qsp_native(
    qspforge_stream_uniforms_,
    as.double(seed),
    as.double(subject),
    as.double(qsp_random_purpose[[purpose]]),
    as.double(n)
  )
}

# Standard normal quantile (AS 241) as used by native sampling code.
qsp_normal_quantile <- function(p) {
  qsp_native(qspforge_normal_quantile_, as.double(p))
}

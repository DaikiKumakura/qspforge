// SHA-256 (FIPS 180-4), used for the model content hash (spec D-151, D-191).

#ifndef QSPFORGE_UTIL_SHA256_H
#define QSPFORGE_UTIL_SHA256_H

#include <cstddef>
#include <cstdint>
#include <string>

namespace qspforge {

// Returns the lowercase hexadecimal SHA-256 digest (64 characters) of the
// given bytes.
std::string sha256_hex(const std::uint8_t* data, std::size_t size);

inline std::string sha256_hex(const std::string& bytes) {
  return sha256_hex(reinterpret_cast<const std::uint8_t*>(bytes.data()),
                    bytes.size());
}

}  // namespace qspforge

#endif  // QSPFORGE_UTIL_SHA256_H

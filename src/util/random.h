// Counter-based random numbers (spec 03 §3.13, D-090).
//
// Philox4x32-10 (Salmon et al. 2011). A stream is identified by
// (seed, subject_id, purpose); draw i of a stream uses counter
// (i low 32 bits, i high 32 bits, subject_id, purpose) and key
// (seed, 0x51535046 "QSPF"). Each Philox block yields two doubles in (0, 1).
// Results never depend on threads or evaluation order.

#ifndef QSPFORGE_UTIL_RANDOM_H
#define QSPFORGE_UTIL_RANDOM_H

#include <array>
#include <cstdint>

namespace qspforge {

using PhiloxBlock = std::array<std::uint32_t, 4>;
using PhiloxKey = std::array<std::uint32_t, 2>;

PhiloxBlock philox4x32_10(PhiloxBlock counter, PhiloxKey key);

// Stream purposes (spec 03 §3.13).
enum class RandomPurpose : std::uint32_t {
  kPopulation = 1,
  kStochastic = 2,
  kGlobalSensitivity = 3,
  kBootstrap = 4,
  kFitMultistart = 5
};

constexpr std::uint32_t kPhiloxKeyTag = 0x51535046u;  // "QSPF"

// Maps two 32-bit words to a double in the open interval (0, 1) with 53 bits
// of resolution: ((a >> 5) * 2^26 + (b >> 6) + 0.5) / 2^53.
double uniform_from_words(std::uint32_t a, std::uint32_t b);

// The `index`-th uniform of stream (seed, subject_id, purpose). Uniforms
// 2j and 2j+1 come from the same Philox block (draw index j).
double stream_uniform(std::uint32_t seed, std::uint32_t subject_id,
                      RandomPurpose purpose, std::uint64_t index);

// Standard normal quantile, Wichura (1988) algorithm AS 241 (PPND16).
// Requires 0 < p < 1.
double normal_quantile(double p);

}  // namespace qspforge

#endif  // QSPFORGE_UTIL_RANDOM_H

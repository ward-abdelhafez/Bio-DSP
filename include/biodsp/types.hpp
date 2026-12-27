#pragma once

#include <cstdint>
#include <cstring>
#include <type_traits>

namespace biodsp {

inline constexpr const char* kVersion = "1.0.0";

inline constexpr const char* version() noexcept { return kVersion; }

// Largest input magnitude the library processes: the range of a 32-bit ADC.
// Anything beyond it is corrupt data, and squaring it could overflow filter,
// window or detector state.
inline constexpr double kMaxInputMagnitude = 4294967296.0;  // 2^32

// Integer comparison of the magnitude bits: for IEEE-754 it orders like the values,
// with Inf and NaN above every finite number. Unlike std::isfinite or a
// floating-point comparison, -ffast-math cannot optimise it away.
inline bool is_usable(double x) noexcept {
  static_assert(sizeof(double) == sizeof(std::uint64_t), "Bio-DSP requires a 64-bit double");
  std::uint64_t bits = 0;
  std::uint64_t limit = 0;
  std::memcpy(&bits, &x, sizeof bits);
  std::memcpy(&limit, &kMaxInputMagnitude, sizeof limit);
  return (bits & 0x7fffffffffffffffULL) <= limit;
}

// Same test for float samples. A template, so that integer arguments still pick
// the double version instead of becoming ambiguous.
template <typename T>
  requires std::is_same_v<T, float>
inline bool is_usable(T x) noexcept {
  static_assert(sizeof(float) == sizeof(std::uint32_t), "Bio-DSP requires a 32-bit float");
  std::uint32_t bits = 0;
  std::memcpy(&bits, &x, sizeof bits);
  return (bits & 0x7fffffffu) <= 0x4f800000u;  // 2^32
}

inline double usable_or_zero(double x) noexcept { return is_usable(x) ? x : 0.0; }

template <typename T>
  requires std::is_same_v<T, float>
inline T usable_or_zero(T x) noexcept {
  return is_usable(x) ? x : 0.0f;
}

// Configuration values must be usable (finite and inside the ADC magnitude
// range) so that later comparisons and llround cannot see NaN or Inf.
inline bool is_usable_config(double x) noexcept { return is_usable(x); }

enum ArtifactFlag : std::uint32_t {
  kArtifactNone = 0,
  kArtifactSaturation = 1u << 0,
  kArtifactFlatline = 1u << 1,
  kArtifactNonFinite = 1u << 2,
};

// Sample types the streaming classes accept. Filters are always designed in double.
template <typename T>
inline constexpr bool kIsSampleType = std::is_same_v<T, double> || std::is_same_v<T, float>;

template <typename T>
struct BasicBiquadCoeffs {
  T b0 = T(1);
  T b1 = T(0);
  T b2 = T(0);
  T a1 = T(0);
  T a2 = T(0);
};
using BiquadCoeffs = BasicBiquadCoeffs<double>;

inline constexpr int kMaxSosSections = 8;

struct SosCascade {
  BiquadCoeffs sections[kMaxSosSections]{};
  int count = 0;
};

}  // namespace biodsp

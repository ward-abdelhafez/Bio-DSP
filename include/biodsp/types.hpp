#pragma once

#include <cmath>
#include <cstdint>

namespace biodsp {

inline constexpr const char* kVersion = "1.0.0";

inline constexpr const char* version() noexcept { return kVersion; }

inline bool is_finite(double x) noexcept { return std::isfinite(x); }

inline double finite_or_zero(double x) noexcept { return is_finite(x) ? x : 0.0; }

enum ArtifactFlag : std::uint32_t {
  kArtifactNone = 0,
  kArtifactSaturation = 1u << 0,
  kArtifactFlatline = 1u << 1,
  kArtifactNonFinite = 1u << 2,
};

struct BiquadCoeffs {
  double b0 = 1.0;
  double b1 = 0.0;
  double b2 = 0.0;
  double a1 = 0.0;
  double a2 = 0.0;
};

inline constexpr int kMaxSosSections = 8;

struct SosCascade {
  BiquadCoeffs sections[kMaxSosSections]{};
  int count = 0;
};

}  // namespace biodsp

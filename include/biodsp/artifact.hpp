#pragma once

#include "biodsp/stats.hpp"
#include "biodsp/types.hpp"

#include <cmath>
#include <cstddef>

namespace biodsp {

template <std::size_t Window>
class ArtifactDetector {
  static_assert(Window >= 8, "Artifact window must be at least 8 samples");

 public:
  struct Config {
    double rail = 1.0e6;
    double flatline_eps = 1.0e-9;
  };

  ArtifactDetector() noexcept = default;
  explicit ArtifactDetector(Config cfg) noexcept : cfg_(cfg) {}

  void set_config(Config cfg) noexcept { cfg_ = cfg; }
  void reset() noexcept { stats_.reset(); }

  [[nodiscard]] std::uint32_t update(double x) noexcept {
    std::uint32_t flags = kArtifactNone;
    if (!is_finite(x)) {
      flags |= kArtifactNonFinite;
      stats_.push(0.0);
      return flags;
    }
    if (std::abs(x) >= cfg_.rail) {
      flags |= kArtifactSaturation;
    }
    stats_.push(x);
    if (stats_.full() && stats_.stddev() <= cfg_.flatline_eps) {
      flags |= kArtifactFlatline;
    }
    return flags;
  }

  [[nodiscard]] const StreamingStats<Window>& stats() const noexcept { return stats_; }
  [[nodiscard]] const Config& config() const noexcept { return cfg_; }

 private:
  Config cfg_{};
  StreamingStats<Window> stats_{};
};

}  // namespace biodsp

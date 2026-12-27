#pragma once

#include "biodsp/window.hpp"

#include <algorithm>
#include <cstddef>

namespace biodsp {

// RuntimeWindowStats with a compile-time window, plus min and max.
template <std::size_t Window>
class StreamingStats {
  static_assert(Window >= 1, "StreamingStats window must be at least 1");

 public:
  void reset() noexcept {
    stats_.reset();
    min_ = 0.0;
    max_ = 0.0;
  }

  void push(double x) noexcept {
    stats_.push(x);
    min_ = x;
    max_ = x;
    for (std::size_t i = 0; i < stats_.size(); ++i) {
      min_ = std::min(min_, stats_.value(i));
      max_ = std::max(max_, stats_.value(i));
    }
  }

  [[nodiscard]] std::size_t size() const noexcept { return stats_.size(); }
  [[nodiscard]] bool full() const noexcept { return stats_.full(); }
  [[nodiscard]] double mean() const noexcept { return stats_.mean(); }
  [[nodiscard]] double mean_square() const noexcept { return stats_.mean_square(); }
  [[nodiscard]] double rms() const noexcept { return stats_.rms(); }
  [[nodiscard]] double variance() const noexcept { return stats_.variance(); }
  [[nodiscard]] double stddev() const noexcept { return stats_.stddev(); }
  [[nodiscard]] double min() const noexcept { return min_; }
  [[nodiscard]] double max() const noexcept { return max_; }

 private:
  RuntimeWindowStats<Window> stats_{};
  double min_ = 0.0;
  double max_ = 0.0;
};

}  // namespace biodsp

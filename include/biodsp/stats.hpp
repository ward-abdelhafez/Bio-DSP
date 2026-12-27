#pragma once

#include "biodsp/ring_buffer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace biodsp {

template <std::size_t Window>
class StreamingStats {
  static_assert(Window >= 1, "StreamingStats window must be at least 1");

 public:
  void reset() noexcept {
    buf_.clear();
    sum_ = 0.0;
    sum_sq_ = 0.0;
    min_ = 0.0;
    max_ = 0.0;
  }

  void push(double x) noexcept {
    if (buf_.full()) {
      const double old = buf_[0];
      sum_ -= old;
      sum_sq_ -= old * old;
      double dropped = 0.0;
      buf_.pop(dropped);
    }
    buf_.push(x);
    sum_ += x;
    sum_sq_ += x * x;
    recompute_minmax();
  }

  [[nodiscard]] std::size_t size() const noexcept { return buf_.size(); }
  [[nodiscard]] bool full() const noexcept { return buf_.full(); }

  [[nodiscard]] double mean() const noexcept {
    return buf_.empty() ? 0.0 : sum_ / static_cast<double>(buf_.size());
  }

  [[nodiscard]] double mean_square() const noexcept {
    return buf_.empty() ? 0.0 : sum_sq_ / static_cast<double>(buf_.size());
  }

  [[nodiscard]] double rms() const noexcept { return std::sqrt(std::max(0.0, mean_square())); }

  [[nodiscard]] double variance() const noexcept {
    const double m = mean();
    return std::max(0.0, mean_square() - m * m);
  }

  [[nodiscard]] double stddev() const noexcept { return std::sqrt(variance()); }

  [[nodiscard]] double min() const noexcept { return buf_.empty() ? 0.0 : min_; }
  [[nodiscard]] double max() const noexcept { return buf_.empty() ? 0.0 : max_; }

 private:
  void recompute_minmax() noexcept {
    if (buf_.empty()) {
      min_ = 0.0;
      max_ = 0.0;
      return;
    }
    min_ = buf_[0];
    max_ = buf_[0];
    for (std::size_t i = 1; i < buf_.size(); ++i) {
      min_ = std::min(min_, buf_[i]);
      max_ = std::max(max_, buf_[i]);
    }
  }

  RingBuffer<double, Window> buf_{};
  double sum_ = 0.0;
  double sum_sq_ = 0.0;
  double min_ = 0.0;
  double max_ = 0.0;
};

}  // namespace biodsp

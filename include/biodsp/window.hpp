#pragma once

#include "biodsp/ring_buffer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace biodsp {

template <std::size_t MaxWindow>
class RuntimeWindowStats {
  static_assert(MaxWindow >= 1, "MaxWindow must be at least 1");

 public:
  bool configure(std::size_t window) noexcept {
    if (window < 1 || window > MaxWindow) {
      return false;
    }
    window_ = window;
    reset();
    return true;
  }

  void reset() noexcept {
    buf_.clear();
    sum_ = 0.0;
    sum_sq_ = 0.0;
  }

  void push(double x) noexcept {
    if (buf_.size() == window_) {
      const double old = buf_[0];
      sum_ -= old;
      sum_sq_ -= old * old;
      double dropped = 0.0;
      buf_.pop(dropped);
    }
    buf_.push(x);
    sum_ += x;
    sum_sq_ += x * x;
  }

  [[nodiscard]] std::size_t size() const noexcept { return buf_.size(); }
  [[nodiscard]] std::size_t window() const noexcept { return window_; }
  [[nodiscard]] bool full() const noexcept { return buf_.size() == window_; }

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

 private:
  RingBuffer<double, MaxWindow> buf_{};
  std::size_t window_ = MaxWindow;
  double sum_ = 0.0;
  double sum_sq_ = 0.0;
};

template <std::size_t MaxLen>
class DelayLine {
 public:
  bool configure(std::size_t length) noexcept {
    if (length < 1 || length > MaxLen) {
      return false;
    }
    length_ = length;
    reset();
    return true;
  }

  void reset() noexcept {
    buf_.clear();
    for (std::size_t i = 0; i < length_; ++i) {
      buf_.push(0.0);
    }
  }

  void push(double x) noexcept {
    if (buf_.size() == length_) {
      double dropped = 0.0;
      buf_.pop(dropped);
    }
    buf_.push(x);
  }

  // 0 = newest, 1 = one sample ago, ...
  [[nodiscard]] double ago(std::size_t k) const noexcept {
    if (buf_.empty() || k >= buf_.size()) {
      return 0.0;
    }
    return buf_[buf_.size() - 1 - k];
  }

  [[nodiscard]] std::size_t length() const noexcept { return length_; }

 private:
  RingBuffer<double, MaxLen> buf_{};
  std::size_t length_ = 1;
};

}  // namespace biodsp

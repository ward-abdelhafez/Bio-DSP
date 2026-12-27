#pragma once

#include "biodsp/ring_buffer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace biodsp {

// Both window classes below keep running sums. Subtracting the sample that leaves
// is only exact up to rounding, so after one large sample a plain running sum would
// stay wrong for good. They therefore build a second sum from scratch and switch to
// it once it covers a whole window: O(1) per sample, and any error is gone after at
// most two windows.

// Mean of the last `window` samples.
template <std::size_t MaxWindow>
class MovingMean {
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
    next_sum_ = 0.0;
    next_count_ = 0;
  }

  void push(double x) noexcept {
    if (buf_.size() == window_) {
      double old = 0.0;
      buf_.pop(old);
      sum_ -= old;
    }
    buf_.push(x);
    sum_ += x;
    next_sum_ += x;
    if (++next_count_ == window_) {
      sum_ = next_sum_;
      next_sum_ = 0.0;
      next_count_ = 0;
    }
  }

  [[nodiscard]] std::size_t size() const noexcept { return buf_.size(); }
  [[nodiscard]] double mean() const noexcept {
    return buf_.empty() ? 0.0 : sum_ / static_cast<double>(buf_.size());
  }

 private:
  RingBuffer<double, MaxWindow> buf_{};
  std::size_t window_ = MaxWindow;
  std::size_t next_count_ = 0;
  double sum_ = 0.0;
  double next_sum_ = 0.0;
};

// Mean, RMS and population variance of the last `window` samples. Sums are taken
// about a reference sample from the signal itself, so a small variance on a large
// offset (a railed ADC, electrode DC) does not cancel to rounding noise.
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
    now_ = Sums{};
    next_ = Sums{};
    next_count_ = 0;
  }

  void push(double x) noexcept {
    if (buf_.empty()) {
      now_.ref = x;
    }
    if (buf_.size() == window_) {
      double old = 0.0;
      buf_.pop(old);
      now_.remove(old);
    }
    buf_.push(x);
    now_.add(x);
    if (next_count_ == 0) {
      next_ = Sums{};
      next_.ref = x;
    }
    next_.add(x);
    if (++next_count_ == window_) {
      now_ = next_;
      next_count_ = 0;
    }
  }

  [[nodiscard]] std::size_t size() const noexcept { return buf_.size(); }
  [[nodiscard]] std::size_t window() const noexcept { return window_; }
  [[nodiscard]] bool full() const noexcept { return buf_.size() == window_; }
  [[nodiscard]] double value(std::size_t i) const noexcept { return buf_[i]; }  // 0 = oldest

  [[nodiscard]] double mean() const noexcept {
    return buf_.empty() ? 0.0 : now_.ref + now_.d / count();
  }

  [[nodiscard]] double variance() const noexcept {
    if (buf_.empty()) {
      return 0.0;
    }
    const double m = now_.d / count();
    return std::max(0.0, now_.dd / count() - m * m);
  }

  [[nodiscard]] double mean_square() const noexcept {
    const double m = mean();
    return variance() + m * m;
  }

  [[nodiscard]] double rms() const noexcept { return std::sqrt(mean_square()); }
  [[nodiscard]] double stddev() const noexcept { return std::sqrt(variance()); }

 private:
  struct Sums {
    double ref = 0.0;
    double d = 0.0;   // sum of (x - ref)
    double dd = 0.0;  // sum of (x - ref)^2

    void add(double x) noexcept {
      const double v = x - ref;
      d += v;
      dd += v * v;
    }
    void remove(double x) noexcept {
      const double v = x - ref;
      d -= v;
      dd -= v * v;
    }
  };

  [[nodiscard]] double count() const noexcept { return static_cast<double>(buf_.size()); }

  RingBuffer<double, MaxWindow> buf_{};
  std::size_t window_ = MaxWindow;
  std::size_t next_count_ = 0;
  Sums now_{};
  Sums next_{};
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

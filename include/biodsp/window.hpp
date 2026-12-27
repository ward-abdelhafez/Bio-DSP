#pragma once

#include "biodsp/ring_buffer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace biodsp {

// The window classes below keep running sums. Subtracting the sample that leaves
// is only exact up to rounding, so after one large sample a plain running sum would
// stay wrong for good. They therefore build a second sum from scratch and switch to
// it once it covers a whole window: O(1) per sample, and any error is gone after at
// most two windows. The sums are double for float samples too: they are a handful of
// additions per sample, and in float a quiet stretch after a large sample would lose
// its variance to rounding and be reported as flat.

// Mean of the last `window` samples.
template <std::size_t MaxWindow, typename T = double>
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

  void push(T x) noexcept {
    if (buf_.size() == window_) {
      T old = T(0);
      buf_.pop(old);
      sum_ -= static_cast<double>(old);
    }
    buf_.push(x);
    const double v = static_cast<double>(x);
    sum_ += v;
    next_sum_ += v;
    if (++next_count_ == window_) {
      sum_ = next_sum_;
      next_sum_ = 0.0;
      next_count_ = 0;
    }
  }

  [[nodiscard]] std::size_t size() const noexcept { return buf_.size(); }
  [[nodiscard]] T mean() const noexcept {
    return buf_.empty() ? T(0) : static_cast<T>(sum_) / static_cast<T>(buf_.size());
  }

 private:
  RingBuffer<T, MaxWindow> buf_{};
  std::size_t window_ = MaxWindow;
  std::size_t next_count_ = 0;
  double sum_ = 0.0;
  double next_sum_ = 0.0;
};

// Mean and population variance of the last `window` samples, for a caller that stores
// the samples itself. Sums are taken about a reference sample from the signal itself,
// so a small variance on a large offset (a railed ADC, electrode DC) does not cancel
// to rounding noise.
template <typename T = double>
class WindowSums {
 public:
  void configure(std::size_t window) noexcept {
    window_ = window;
    reset();
  }

  void reset() noexcept {
    now_ = Sums{};
    next_ = Sums{};
    size_ = 0;
    next_count_ = 0;
  }

  // `leaving` is the sample pushed `window` pushes ago; it is ignored until full().
  void push(T x, T leaving) noexcept {
    if (size_ == 0) {
      now_.ref = static_cast<double>(x);
    }
    if (size_ == window_) {
      now_.remove(leaving);
    } else {
      ++size_;
    }
    now_.add(x);
    if (next_count_ == 0) {
      next_ = Sums{};
      next_.ref = static_cast<double>(x);
    }
    next_.add(x);
    if (++next_count_ == window_) {
      now_ = next_;
      next_count_ = 0;
    }
  }

  [[nodiscard]] std::size_t size() const noexcept { return size_; }
  [[nodiscard]] std::size_t window() const noexcept { return window_; }
  [[nodiscard]] bool full() const noexcept { return size_ == window_; }

  [[nodiscard]] double mean() const noexcept {
    return size_ == 0 ? 0.0 : now_.ref + now_.d / count();
  }

  [[nodiscard]] double variance() const noexcept {
    if (size_ == 0) {
      return 0.0;
    }
    const double m = now_.d / count();
    return std::max(0.0, now_.dd / count() - m * m);
  }

 private:
  struct Sums {
    double ref = 0.0;
    double d = 0.0;   // sum of (x - ref)
    double dd = 0.0;  // sum of (x - ref)^2

    void add(T x) noexcept {
      const double v = static_cast<double>(x) - ref;
      d += v;
      dd += v * v;
    }
    void remove(T x) noexcept {
      const double v = static_cast<double>(x) - ref;
      d -= v;
      dd -= v * v;
    }
  };

  [[nodiscard]] double count() const noexcept { return static_cast<double>(size_); }

  std::size_t window_ = 1;
  std::size_t size_ = 0;
  std::size_t next_count_ = 0;
  Sums now_{};
  Sums next_{};
};

// WindowSums with its own sample storage, plus RMS.
template <std::size_t MaxWindow, typename T = double>
class RuntimeWindowStats {
  static_assert(MaxWindow >= 1, "MaxWindow must be at least 1");

 public:
  RuntimeWindowStats() noexcept { sums_.configure(MaxWindow); }

  bool configure(std::size_t window) noexcept {
    if (window < 1 || window > MaxWindow) {
      return false;
    }
    buf_.clear();
    sums_.configure(window);
    return true;
  }

  void reset() noexcept {
    buf_.clear();
    sums_.reset();
  }

  void push(T x) noexcept {
    T leaving = T(0);
    if (sums_.full()) {
      buf_.pop(leaving);
    }
    buf_.push(x);
    sums_.push(x, leaving);
  }

  [[nodiscard]] std::size_t size() const noexcept { return sums_.size(); }
  [[nodiscard]] std::size_t window() const noexcept { return sums_.window(); }
  [[nodiscard]] bool full() const noexcept { return sums_.full(); }
  [[nodiscard]] T value(std::size_t i) const noexcept { return buf_[i]; }  // 0 = oldest
  [[nodiscard]] double mean() const noexcept { return sums_.mean(); }
  [[nodiscard]] double variance() const noexcept { return sums_.variance(); }

  [[nodiscard]] double mean_square() const noexcept {
    const double m = mean();
    return variance() + m * m;
  }

  [[nodiscard]] double rms() const noexcept { return std::sqrt(mean_square()); }
  [[nodiscard]] double stddev() const noexcept { return std::sqrt(variance()); }

 private:
  RingBuffer<T, MaxWindow> buf_{};
  WindowSums<T> sums_{};
};

template <std::size_t MaxLen, typename T = double>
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
      buf_.push(T(0));
    }
  }

  void push(T x) noexcept {
    if (buf_.size() == length_) {
      T dropped = T(0);
      buf_.pop(dropped);
    }
    buf_.push(x);
  }

  // 0 = newest, 1 = one sample ago, ...
  [[nodiscard]] T ago(std::size_t k) const noexcept {
    if (buf_.empty() || k >= buf_.size()) {
      return T(0);
    }
    return buf_[buf_.size() - 1 - k];
  }

  [[nodiscard]] std::size_t length() const noexcept { return length_; }

 private:
  RingBuffer<T, MaxLen> buf_{};
  std::size_t length_ = 1;
};

}  // namespace biodsp

#pragma once

#include "biodsp/biquad.hpp"
#include "biodsp/filter_design.hpp"
#include "biodsp/types.hpp"

namespace biodsp {

template <typename T>
class BasicButterworthBandpass {
 public:
  bool configure(double fs, double low_hz, double high_hz, int order = 4) noexcept {
    SosCascade sos{};
    if (!design_butterworth_bandpass(fs, low_hz, high_hz, order, sos)) {
      // A failed reconfigure must not keep the previous cascade.
      ready_ = false;
      filter_.reset();
      return false;
    }
    fs_ = fs;
    low_hz_ = low_hz;
    high_hz_ = high_hz;
    order_ = order;
    sos_ = sos;
    ready_ = filter_.set_cascade(sos_);
    return ready_;
  }

  void reset() noexcept { filter_.reset(); }

  [[nodiscard]] T process(T x) noexcept {
    const T xin = usable_or_zero(x);
    if (!ready_) {
      return xin;
    }
    return filter_.process(xin);
  }

  [[nodiscard]] bool ready() const noexcept { return ready_; }
  [[nodiscard]] double fs() const noexcept { return fs_; }
  [[nodiscard]] double low_hz() const noexcept { return low_hz_; }
  [[nodiscard]] double high_hz() const noexcept { return high_hz_; }
  [[nodiscard]] int order() const noexcept { return order_; }
  [[nodiscard]] const SosCascade& sos() const noexcept { return sos_; }

 private:
  BasicSosFilter<T> filter_{};
  SosCascade sos_{};
  double fs_ = 0.0;
  double low_hz_ = 0.0;
  double high_hz_ = 0.0;
  int order_ = 0;
  bool ready_ = false;
};

using ButterworthBandpass = BasicButterworthBandpass<double>;

template <typename T>
class BasicNotchFilter {
 public:
  bool configure(double fs, double f0_hz, double q = 30.0) noexcept {
    BiquadCoeffs c{};
    if (!design_notch(fs, f0_hz, q, c)) {
      ready_ = false;
      return false;
    }
    fs_ = fs;
    f0_hz_ = f0_hz;
    q_ = q;
    biquad_.set_coeffs(c);
    biquad_.reset();
    coeffs_ = c;
    ready_ = true;
    return true;
  }

  void reset() noexcept { biquad_.reset(); }

  [[nodiscard]] T process(T x) noexcept {
    if (!ready_) {
      return usable_or_zero(x);
    }
    return biquad_.process(usable_or_zero(x));
  }

  [[nodiscard]] bool ready() const noexcept { return ready_; }
  [[nodiscard]] const BiquadCoeffs& coeffs() const noexcept { return coeffs_; }
  [[nodiscard]] double fs() const noexcept { return fs_; }
  [[nodiscard]] double f0_hz() const noexcept { return f0_hz_; }
  [[nodiscard]] double q() const noexcept { return q_; }

 private:
  BasicBiquad<T> biquad_{};
  BiquadCoeffs coeffs_{};
  double fs_ = 0.0;
  double f0_hz_ = 0.0;
  double q_ = 30.0;
  bool ready_ = false;
};

using NotchFilter = BasicNotchFilter<double>;

}  // namespace biodsp

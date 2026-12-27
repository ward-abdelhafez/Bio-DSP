#pragma once

#include "biodsp/types.hpp"

#include <cmath>

namespace biodsp {

class Biquad {
 public:
  void set_coeffs(const BiquadCoeffs& c) noexcept { c_ = c; }

  void reset() noexcept {
    z1_ = 0.0;
    z2_ = 0.0;
  }

  [[nodiscard]] double process(double x) noexcept {
    const double y = c_.b0 * x + z1_;
    z1_ = c_.b1 * x - c_.a1 * y + z2_;
    z2_ = c_.b2 * x - c_.a2 * y;
    // After the input goes to zero the state decays towards subnormal numbers, which
    // some FPUs process ~100x slower. Drop it long before that, and only as a pair:
    // zeroing one state at a time can sustain an oscillation at the cutoff level.
    if (std::abs(z1_) + std::abs(z2_) < 1.0e-30) {
      z1_ = 0.0;
      z2_ = 0.0;
    }
    return y;
  }

  [[nodiscard]] const BiquadCoeffs& coeffs() const noexcept { return c_; }

 private:
  BiquadCoeffs c_{};
  double z1_ = 0.0;
  double z2_ = 0.0;
};

class SosFilter {
 public:
  bool set_cascade(const SosCascade& sos) noexcept {
    if (sos.count < 1 || sos.count > kMaxSosSections) {
      ready_ = false;
      count_ = 0;
      return false;
    }
    count_ = sos.count;
    for (int i = 0; i < count_; ++i) {
      stages_[i].set_coeffs(sos.sections[i]);
    }
    reset();
    ready_ = true;
    return true;
  }

  void reset() noexcept {
    for (int i = 0; i < count_; ++i) {
      stages_[i].reset();
    }
  }

  [[nodiscard]] double process(double x) noexcept {
    if (!ready_) {
      return x;
    }
    double y = x;
    for (int i = 0; i < count_; ++i) {
      y = stages_[i].process(y);
    }
    return y;
  }

  [[nodiscard]] bool ready() const noexcept { return ready_; }
  [[nodiscard]] int section_count() const noexcept { return count_; }
  [[nodiscard]] const Biquad& stage(int i) const noexcept { return stages_[i]; }

 private:
  Biquad stages_[kMaxSosSections]{};
  int count_ = 0;
  bool ready_ = false;
};

}  // namespace biodsp

#pragma once

#include "biodsp/types.hpp"

#include <cmath>
#include <cstdint>

namespace biodsp {

class Lcg {
 public:
  explicit Lcg(std::uint32_t seed = 1) noexcept : state_(seed ? seed : 1u) {}

  std::uint32_t next_u32() noexcept {
    state_ = state_ * 1664525u + 1013904223u;
    return state_;
  }

  double uniform() noexcept {
    return static_cast<double>(next_u32()) / 4294967296.0;
  }

  double normal() noexcept {
    // Box-Muller
    const double u1 = std::max(uniform(), 1e-12);
    const double u2 = uniform();
    constexpr double kPi = 3.14159265358979323846;
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * kPi * u2);
  }

 private:
  std::uint32_t state_;
};

struct SyntheticEcgConfig {
  double fs = 250.0;
  double bpm = 72.0;
  double amplitude = 1.0;
  double noise_std = 0.02;
  double powerline_hz = 50.0;
  double powerline_amp = 0.05;
  double baseline_amp = 0.05;
  std::uint32_t seed = 1;
};

class SyntheticEcg {
 public:
  bool configure(const SyntheticEcgConfig& cfg) noexcept {
    if (!(cfg.fs > 0.0) || !(cfg.bpm > 0.0)) {
      return false;
    }
    cfg_ = cfg;
    rng_ = Lcg(cfg.seed);
    n_ = 0;
    rr_ = 60.0 / cfg.bpm;
    return true;
  }

  [[nodiscard]] double next() noexcept {
    const double t = static_cast<double>(n_) / cfg_.fs;
    const double phase = std::fmod(t, rr_);
    const double x = cfg_.amplitude * pqrst(phase) +
                     cfg_.baseline_amp * std::sin(2.0 * detail_pi() * 0.25 * t) +
                     cfg_.powerline_amp * std::sin(2.0 * detail_pi() * cfg_.powerline_hz * t) +
                     cfg_.noise_std * rng_.normal();
    ++n_;
    return x;
  }

  // Ground-truth R time of the beat nearest to sample index, in samples.
  [[nodiscard]] std::int64_t r_index_for_beat(std::int64_t beat) const noexcept {
    const double t = (static_cast<double>(beat) + 0.40) * rr_;  // R at 0.40 of RR in pqrst()
    return static_cast<std::int64_t>(std::llround(t * cfg_.fs));
  }

  [[nodiscard]] double rr_seconds() const noexcept { return rr_; }
  [[nodiscard]] std::int64_t sample_index() const noexcept { return n_; }

 private:
  static constexpr double detail_pi() noexcept { return 3.14159265358979323846; }

  static double gauss(double t, double mu, double sigma, double amp) noexcept {
    const double z = (t - mu) / sigma;
    return amp * std::exp(-0.5 * z * z);
  }

  [[nodiscard]] double pqrst(double phase) const noexcept {
    // phase in seconds within the RR interval. R placed at 0.40 * RR.
    const double r = 0.40 * rr_;
    return gauss(phase, r - 0.18, 0.025, 0.12) + gauss(phase, r - 0.04, 0.012, -0.15) +
           gauss(phase, r, 0.012, 1.00) + gauss(phase, r + 0.04, 0.012, -0.25) +
           gauss(phase, r + 0.22, 0.040, 0.30);
  }

  SyntheticEcgConfig cfg_{};
  Lcg rng_{1};
  std::int64_t n_ = 0;
  double rr_ = 60.0 / 72.0;
};

struct SyntheticEmgConfig {
  double fs = 1000.0;
  double noise_std = 0.02;
  double burst_amp = 0.4;
  double onset_s = 1.0;
  double offset_s = 2.5;
  double powerline_hz = 50.0;
  double powerline_amp = 0.03;
  std::uint32_t seed = 2;
};

class SyntheticEmg {
 public:
  bool configure(const SyntheticEmgConfig& cfg) noexcept {
    if (!(cfg.fs > 0.0) || !(cfg.offset_s > cfg.onset_s)) {
      return false;
    }
    cfg_ = cfg;
    rng_ = Lcg(cfg.seed);
    n_ = 0;
    return true;
  }

  [[nodiscard]] double next() noexcept {
    constexpr double kPi = 3.14159265358979323846;
    const double t = static_cast<double>(n_) / cfg_.fs;
    double x = cfg_.noise_std * rng_.normal() +
               cfg_.powerline_amp * std::sin(2.0 * kPi * cfg_.powerline_hz * t);
    if (t >= cfg_.onset_s && t < cfg_.offset_s) {
      x += cfg_.burst_amp * (std::sin(2.0 * kPi * 40.0 * t) + 0.7 * std::sin(2.0 * kPi * 80.0 * t) +
                             0.5 * std::sin(2.0 * kPi * 120.0 * t) + 0.3 * rng_.normal());
    }
    ++n_;
    return x;
  }

 private:
  SyntheticEmgConfig cfg_{};
  Lcg rng_{2};
  std::int64_t n_ = 0;
};

struct SyntheticEegConfig {
  double fs = 256.0;
  double noise_std = 0.05;
  std::uint32_t seed = 3;
};

class SyntheticEeg {
 public:
  bool configure(const SyntheticEegConfig& cfg) noexcept {
    if (!(cfg.fs > 0.0)) {
      return false;
    }
    cfg_ = cfg;
    rng_ = Lcg(cfg.seed);
    n_ = 0;
    return true;
  }

  [[nodiscard]] double next() noexcept {
    constexpr double kPi = 3.14159265358979323846;
    const double t = static_cast<double>(n_) / cfg_.fs;
    const double x = 1.20 * std::sin(2.0 * kPi * 2.0 * t) + 0.80 * std::sin(2.0 * kPi * 6.0 * t) +
                     1.00 * std::sin(2.0 * kPi * 10.0 * t) + 0.50 * std::sin(2.0 * kPi * 20.0 * t) +
                     0.25 * std::sin(2.0 * kPi * 40.0 * t) + cfg_.noise_std * rng_.normal();
    ++n_;
    return x;
  }

 private:
  SyntheticEegConfig cfg_{};
  Lcg rng_{3};
  std::int64_t n_ = 0;
};

}  // namespace biodsp

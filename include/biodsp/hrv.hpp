#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace biodsp {

inline constexpr std::size_t kHrvMaxRr = 32;
inline constexpr double kHrvIrregularBpm = 6.0;  // limit of EcgHrv::irregularity_bpm

// Normal-to-normal (NN) statistics: RR intervals next to ectopic, missed or extra
// beats are left out. Values are 0 until enough intervals remain (see SPEC.md 3.7.1).
struct EcgHrv {
  int rr_count = 0;  // intervals looked at
  int nn_count = 0;  // intervals kept
  int nn_pairs = 0;  // successive differences behind rmssd_ms
  double mean_nn_ms = 0.0;
  double rmssd_ms = 0.0;
  double sdnn_ms = 0.0;
  // Median beat-to-beat change of the instantaneous rate 60000 / RR; 0 until 8 changes are known.
  double irregularity_bpm = 0.0;
  // irregularity_bpm > kHrvIrregularBpm: too uneven for the values above, as in atrial
  // fibrillation or bigeminy. A hint about these numbers, not a diagnosis.
  bool irregular = false;
};

namespace detail {
// Sorts v[0..n), n > 0.
inline double sorted_median(double* v, std::size_t n) noexcept {
  for (std::size_t i = 1; i < n; ++i) {
    const double x = v[i];
    std::size_t k = i;
    for (; k > 0 && v[k - 1] > x; --k) {
      v[k] = v[k - 1];
    }
    v[k] = x;
  }
  return 0.5 * (v[(n - 1) / 2] + v[n / 2]);
}
}  // namespace detail

// rr_ms: n intervals, oldest first. Bit k of `follows` says that the interval k places
// before the newest one directly follows the interval before it (no gap in between).
inline EcgHrv nn_hrv(const double* rr_ms, std::size_t n, std::uint32_t follows) noexcept {
  constexpr std::size_t kReach = 4;         // median of up to 9 intervals
  constexpr double kOutlier = 0.25;         // lone interval, relative to that median
  constexpr double kPair = 0.12;            // early beat plus pause: short interval ...
  constexpr double kPairLong = 0.06;        // ... followed by a long one ...
  constexpr double kPairSum = 0.15;         // ... that nearly makes up for it
  constexpr std::size_t kMinChanges = 8;    // for irregularity_bpm
  EcgHrv out;
  n = std::min(n, kHrvMaxRr);
  out.rr_count = static_cast<int>(n);
  if (n < 3) {
    return out;
  }
  const auto linked = [&](std::size_t i) { return i > 0 && ((follows >> (n - 1 - i)) & 1u) != 0; };

  {
    std::array<double, kHrvMaxRr> v{};
    std::size_t m = 0;
    for (std::size_t i = 1; i < n; ++i) {
      // Rate, not RR: a fast rhythm varies less in RR, and atrial fibrillation would look regular.
      if (linked(i) && rr_ms[i] > 0.0 && rr_ms[i - 1] > 0.0) {
        v[m++] = std::abs(60000.0 / rr_ms[i] - 60000.0 / rr_ms[i - 1]);
      }
    }
    if (m >= kMinChanges) {
      out.irregularity_bpm = detail::sorted_median(v.data(), m);
      out.irregular = out.irregularity_bpm > kHrvIrregularBpm;
    }
  }

  std::array<double, kHrvMaxRr> dev{};  // relative deviation from the local median
  std::array<bool, kHrvMaxRr> keep{};
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t first = i > kReach ? i - kReach : 0;
    const std::size_t last = std::min(n - 1, i + kReach);
    std::array<double, 2 * kReach + 1> w{};
    std::size_t m = 0;
    for (std::size_t j = first; j <= last; ++j, ++m) {
      std::size_t k = m;
      for (; k > 0 && w[k - 1] > rr_ms[j]; --k) {
        w[k] = w[k - 1];
      }
      w[k] = rr_ms[j];
    }
    const double median = 0.5 * (w[(m - 1) / 2] + w[m / 2]);
    if (!(median > 0.0)) {
      return out;
    }
    dev[i] = rr_ms[i] / median - 1.0;
    keep[i] = std::abs(dev[i]) <= kOutlier;
  }
  for (std::size_t i = 0; i + 1 < n; ++i) {
    // The interval before must be ordinary: breathing changes RR gradually.
    const bool sudden = !linked(i) || std::abs(dev[i - 1]) < kPairLong;
    if (linked(i + 1) && sudden && dev[i] < -kPair && dev[i + 1] > kPairLong &&
        std::abs(dev[i] + dev[i + 1]) < kPairSum) {
      keep[i] = false;
      keep[i + 1] = false;
    }
  }

  double sum = 0.0;
  double sum_sq_diff = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (!keep[i]) {
      continue;
    }
    ++out.nn_count;
    sum += rr_ms[i];
    if (linked(i) && keep[i - 1]) {
      const double d = rr_ms[i] - rr_ms[i - 1];
      sum_sq_diff += d * d;
      ++out.nn_pairs;
    }
  }
  if (out.nn_count < 3) {
    return out;
  }
  out.mean_nn_ms = sum / out.nn_count;
  double var = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (keep[i]) {
      const double d = rr_ms[i] - out.mean_nn_ms;
      var += d * d;
    }
  }
  out.sdnn_ms = std::sqrt(var / (out.nn_count - 1));
  if (out.nn_pairs >= 2) {
    out.rmssd_ms = std::sqrt(sum_sq_diff / out.nn_pairs);
  }
  return out;
}

}  // namespace biodsp

#pragma once

#include "biodsp/fft.hpp"
#include "biodsp/ring_buffer.hpp"
#include "biodsp/types.hpp"
#include "biodsp/window.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>

namespace biodsp {

template <typename T>
struct BasicEegBandPowers {
  T delta_abs = T(0);
  T theta_abs = T(0);
  T alpha_abs = T(0);
  T beta_abs = T(0);
  T gamma_abs = T(0);
  T delta_rel = T(0);
  T theta_rel = T(0);
  T alpha_rel = T(0);
  T beta_rel = T(0);
  T gamma_rel = T(0);
};
using EegBandPowers = BasicEegBandPowers<double>;

// Which FFT bins belong to each band: [0.5, 4), [4, 8), [8, 13), [13, 30), [30, 45] Hz.
class EegBandBins {
 public:
  void configure(double fs, std::size_t window) noexcept {
    constexpr double kEdges[kBands + 1] = {0.5, 4.0, 8.0, 13.0, 30.0, 45.0};
    const double df = fs / static_cast<double>(window);
    std::size_t k = 0;
    for (std::size_t b = 0; b <= kBands; ++b) {
      const auto below = [&](double f) { return b == kBands ? f <= kEdges[b] : f < kEdges[b]; };
      while (k <= window / 2 && below(static_cast<double>(k) * df)) {
        ++k;
      }
      first_[b] = static_cast<std::uint16_t>(k);
    }
  }

  // power(k) is |X[k]|^2 of bin k.
  template <typename T, typename Power>
  [[nodiscard]] BasicEegBandPowers<T> powers(Power power) const noexcept {
    T abs[kBands] = {};
    T total = T(0);
    for (std::size_t b = 0; b < kBands; ++b) {
      for (std::size_t k = first_[b]; k < first_[b + 1]; ++k) {
        const T p = power(k);
        abs[b] += p;
        total += p;
      }
    }
    BasicEegBandPowers<T> out{};
    out.delta_abs = abs[0];
    out.theta_abs = abs[1];
    out.alpha_abs = abs[2];
    out.beta_abs = abs[3];
    out.gamma_abs = abs[4];
    if (total > T(0)) {
      out.delta_rel = abs[0] / total;
      out.theta_rel = abs[1] / total;
      out.alpha_rel = abs[2] / total;
      out.beta_rel = abs[3] / total;
      out.gamma_rel = abs[4] / total;
    }
    return out;
  }

 private:
  static constexpr std::size_t kBands = 5;
  std::uint16_t first_[kBands + 1] = {};  // band b is first_[b] .. first_[b + 1] - 1
};

struct EegConfig {
  double fs = 256.0;
  std::size_t hop = 0;  // 0 => Window/2
  double rail = 1.0e3;
  double flatline_eps = 1.0e-9;
};

template <typename T>
struct BasicEegSample {
  BasicEegBandPowers<T> bands{};
  bool spectrum_ready = false;
  std::uint32_t artifacts = 0;
  std::int64_t sample_index = -1;
};

using EegSample = BasicEegSample<double>;

// T is the sample type: double, or float for chips without a double-precision FPU.
// MaxFs is the highest sample rate configure() accepts; a lower one saves memory.
template <std::size_t Window, typename T = double, std::size_t MaxFs = 4096>
class EegPipeline {
  static_assert(Window >= 32 && Window <= 1024 && (Window & (Window - 1)) == 0,
                "EEG window must be a power of two in [32, 1024]");
  static_assert(MaxFs >= 1, "MaxFs must be at least 1 Hz");

 public:
  using Sample = BasicEegSample<T>;
  static constexpr std::size_t kWindow = Window;
  static constexpr std::size_t kMaxFs = MaxFs;

  bool configure(const EegConfig& cfg) noexcept {
    if (!is_usable_config(cfg.fs) || !is_usable_config(cfg.rail) || !is_usable_config(cfg.flatline_eps) ||
        !(cfg.fs > 0.0) || !(cfg.fs <= static_cast<double>(MaxFs)) || !(cfg.rail > 0.0) || !(cfg.flatline_eps >= 0.0)) {
      ready_ = false;
      return false;
    }
    cfg_ = cfg;
    rail_ = static_cast<T>(cfg.rail);
    flat_variance_ = cfg.flatline_eps * cfg.flatline_eps;
    hop_ = cfg.hop == 0 ? (Window / 2) : cfg.hop;
    if (hop_ < 1 || hop_ > Window) {
      ready_ = false;
      return false;
    }
    artifact_window_ = 8;
    const std::size_t half_sec = static_cast<std::size_t>(std::llround(0.5 * cfg.fs));
    if (half_sec > artifact_window_) {
      artifact_window_ = half_sec;
    }
    art_sums_.configure(artifact_window_);
    fft_.init_tables();
    bins_.configure(cfg.fs, Window);
    reset();
    ready_ = true;
    return true;
  }

  void reset() noexcept {
    hist_.clear();
    art_sums_.reset();
    sample_index_ = -1;
    since_hop_ = 0;
    bands_ = BasicEegBandPowers<T>{};
  }

  Sample process(T x) noexcept {
    Sample out{};
    if (!ready_) {
      return out;
    }
    ++sample_index_;
    out.sample_index = sample_index_;
    out.artifacts = artifact_flags(x);
    ++since_hop_;
    out.spectrum_ready = false;
    if (hist_.size() >= Window && since_hop_ >= hop_) {
      compute_spectrum();
      since_hop_ = 0;
      out.spectrum_ready = true;
    }
    out.bands = bands_;
    return out;
  }

  [[nodiscard]] bool ready() const noexcept { return ready_; }
  [[nodiscard]] const BasicEegBandPowers<T>& bands() const noexcept { return bands_; }

 private:
  // 0.5 s for the flatline check (at least 8 samples, always less than a window).
  static constexpr std::size_t kHistory = std::max(Window, (MaxFs + 1) / 2);

  std::uint32_t artifact_flags(T x) noexcept {
    std::uint32_t flags = kArtifactNone;
    store(usable_or_zero(x));
    if (!is_usable(x)) {
      flags |= kArtifactNonFinite;
      return flags;
    }
    if (std::abs(x) >= rail_) {
      flags |= kArtifactSaturation;
    }
    if (art_sums_.full() && art_sums_.variance() <= flat_variance_) {
      flags |= kArtifactFlatline;
    }
    return flags;
  }

  // One history serves both the flatline check and the FFT.
  void store(T x) noexcept {
    const T leaving = art_sums_.full() ? hist_[hist_.size() - artifact_window_] : T(0);
    art_sums_.push(x, leaving);
    hist_.push_overwrite(x);
  }

  void compute_spectrum() noexcept {
    // Remove the window mean: the Hann main lobe would otherwise spread electrode
    // DC into the first bins, which belong to delta when fs / Window >= 0.5 Hz.
    // Taken about the oldest sample so that a large offset costs no precision.
    T buf[Window];
    T mean = T(0);
    const std::size_t first = hist_.size() - Window;
    for (std::size_t i = 0; i < Window; ++i) {
      buf[i] = hist_[first + i] - hist_[first];
      mean += buf[i];
    }
    mean /= static_cast<T>(Window);
    for (std::size_t i = 0; i < Window; ++i) {
      buf[i] -= mean;
    }
    fft_.apply_hann(buf);
    typename Radix2Fft<Window, T>::Complex spec[Window];
    fft_.forward_real(buf, spec);

    bands_ = bins_.powers<T>([&](std::size_t k) { return std::norm(spec[k]); });
  }

  EegConfig cfg_{};
  Radix2Fft<Window, T> fft_{};
  EegBandBins bins_{};
  RingBuffer<T, kHistory> hist_{};
  WindowSums<T> art_sums_{};
  BasicEegBandPowers<T> bands_{};
  std::size_t hop_ = Window / 2;
  std::size_t since_hop_ = 0;
  std::size_t artifact_window_ = 8;
  std::int64_t sample_index_ = -1;
  double flat_variance_ = 0.0;
  T rail_ = T(0);
  bool ready_ = false;
};

using EegPipeline256 = EegPipeline<256>;

template <std::size_t Window, std::size_t MaxFs = 4096>
using EegPipelineF = EegPipeline<Window, float, MaxFs>;

}  // namespace biodsp

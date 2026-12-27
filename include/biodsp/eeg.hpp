#pragma once

#include "biodsp/fft.hpp"
#include "biodsp/ring_buffer.hpp"
#include "biodsp/types.hpp"
#include "biodsp/window.hpp"

#include <cmath>
#include <complex>
#include <cstdint>

namespace biodsp {

struct EegBandPowers {
  double delta_abs = 0.0;
  double theta_abs = 0.0;
  double alpha_abs = 0.0;
  double beta_abs = 0.0;
  double gamma_abs = 0.0;
  double delta_rel = 0.0;
  double theta_rel = 0.0;
  double alpha_rel = 0.0;
  double beta_rel = 0.0;
  double gamma_rel = 0.0;
};

struct EegConfig {
  double fs = 256.0;
  std::size_t hop = 0;  // 0 => Window/2
  double rail = 1.0e3;
  double flatline_eps = 1.0e-9;
};

struct EegSample {
  EegBandPowers bands{};
  bool spectrum_ready = false;
  std::uint32_t artifacts = 0;
  std::int64_t sample_index = -1;
};

template <std::size_t Window>
class EegPipeline {
  static_assert(Window >= 32 && Window <= 1024 && (Window & (Window - 1)) == 0,
                "EEG window must be a power of two in [32, 1024]");

 public:
  static constexpr std::size_t kWindow = Window;

  bool configure(const EegConfig& cfg) noexcept {
    if (!is_usable_config(cfg.fs) || !is_usable_config(cfg.rail) || !is_usable_config(cfg.flatline_eps) ||
        !(cfg.fs > 0.0) || !(cfg.rail > 0.0) || !(cfg.flatline_eps >= 0.0)) {
      ready_ = false;
      return false;
    }
    cfg_ = cfg;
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
    if (artifact_window_ > 2048) {
      ready_ = false;
      return false;
    }
    if (!art_stats_.configure(artifact_window_)) {
      ready_ = false;
      return false;
    }
    fft_.init_tables();
    reset();
    ready_ = true;
    return true;
  }

  void reset() noexcept {
    hist_.clear();
    art_stats_.reset();
    sample_index_ = -1;
    since_hop_ = 0;
    bands_ = EegBandPowers{};
  }

  EegSample process(double x) noexcept {
    EegSample out{};
    if (!ready_) {
      return out;
    }
    ++sample_index_;
    out.sample_index = sample_index_;
    out.artifacts = artifact_flags(x);
    hist_.push_overwrite(usable_or_zero(x));
    ++since_hop_;
    out.spectrum_ready = false;
    if (hist_.full() && since_hop_ >= hop_) {
      compute_spectrum();
      since_hop_ = 0;
      out.spectrum_ready = true;
    }
    out.bands = bands_;
    return out;
  }

  [[nodiscard]] bool ready() const noexcept { return ready_; }
  [[nodiscard]] const EegBandPowers& bands() const noexcept { return bands_; }

 private:
  std::uint32_t artifact_flags(double x) noexcept {
    std::uint32_t flags = kArtifactNone;
    if (!is_usable(x)) {
      flags |= kArtifactNonFinite;
      art_stats_.push(0.0);
      return flags;
    }
    if (std::abs(x) >= cfg_.rail) {
      flags |= kArtifactSaturation;
    }
    art_stats_.push(x);
    if (art_stats_.full() && art_stats_.stddev() <= cfg_.flatline_eps) {
      flags |= kArtifactFlatline;
    }
    return flags;
  }

  static bool in_band(double f, double lo, double hi, bool last) noexcept {
    if (last) {
      return f >= lo && f <= hi;
    }
    return f >= lo && f < hi;
  }

  void compute_spectrum() noexcept {
    // Remove the window mean: the Hann main lobe would otherwise spread electrode
    // DC into the first bins, which belong to delta when fs / Window >= 0.5 Hz.
    // Taken about the oldest sample so that a large offset costs no precision.
    double buf[Window];
    double mean = 0.0;
    for (std::size_t i = 0; i < Window; ++i) {
      buf[i] = hist_[i] - hist_[0];
      mean += buf[i];
    }
    mean /= static_cast<double>(Window);
    for (std::size_t i = 0; i < Window; ++i) {
      buf[i] -= mean;
    }
    fft_.apply_hann(buf);
    typename Radix2Fft<Window>::Complex spec[Window];
    fft_.forward_real(buf, spec);

    EegBandPowers b{};
    double total = 0.0;
    const double df = cfg_.fs / static_cast<double>(Window);
    for (std::size_t k = 0; k <= Window / 2; ++k) {
      const double f = static_cast<double>(k) * df;
      const double p = std::norm(spec[k]);
      if (in_band(f, 0.5, 4.0, false)) {
        b.delta_abs += p;
      }
      if (in_band(f, 4.0, 8.0, false)) {
        b.theta_abs += p;
      }
      if (in_band(f, 8.0, 13.0, false)) {
        b.alpha_abs += p;
      }
      if (in_band(f, 13.0, 30.0, false)) {
        b.beta_abs += p;
      }
      if (in_band(f, 30.0, 45.0, true)) {
        b.gamma_abs += p;
      }
      if (f >= 0.5 && f <= 45.0) {
        total += p;
      }
    }
    if (total > 0.0) {
      b.delta_rel = b.delta_abs / total;
      b.theta_rel = b.theta_abs / total;
      b.alpha_rel = b.alpha_abs / total;
      b.beta_rel = b.beta_abs / total;
      b.gamma_rel = b.gamma_abs / total;
    }
    bands_ = b;
  }

  EegConfig cfg_{};
  Radix2Fft<Window> fft_{};
  RingBuffer<double, Window> hist_{};
  RuntimeWindowStats<2048> art_stats_{};
  EegBandPowers bands_{};
  std::size_t hop_ = Window / 2;
  std::size_t since_hop_ = 0;
  std::size_t artifact_window_ = 8;
  std::int64_t sample_index_ = -1;
  bool ready_ = false;
};

using EegPipeline256 = EegPipeline<256>;

}  // namespace biodsp

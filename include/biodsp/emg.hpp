#pragma once

#include "biodsp/filters.hpp"
#include "biodsp/types.hpp"
#include "biodsp/window.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace biodsp {

struct EmgConfig {
  double fs = 1000.0;
  double low_hz = 20.0;
  double high_hz = 450.0;
  int order = 4;
  bool enable_notch = true;
  double notch_hz = 50.0;
  double notch_q = 30.0;
  double rms_window_s = 0.100;
  double threshold = 0.05;
  double onset_s = 0.050;
  double offset_s = 0.050;
  double rail = 5.0;
  double flatline_eps = 1.0e-6;
};

template <typename T>
struct BasicEmgSample {
  T filtered = T(0);
  T rectified = T(0);
  T envelope = T(0);
  bool active = false;
  bool onset = false;
  bool offset = false;
  std::uint32_t artifacts = 0;
  std::int64_t sample_index = -1;
};

using EmgSample = BasicEmgSample<double>;

// T is the sample type: double, or float for chips without a double-precision FPU.
// MaxFs is the highest sample rate configure() accepts; a lower one saves memory. The
// RMS window can hold MaxFs / 2 samples.
template <typename T, std::size_t MaxFs = 4096>
class BasicEmgPipeline {
  static_assert(MaxFs >= 50 && MaxFs <= 4096, "MaxFs must be in [50, 4096]");

 public:
  using Sample = BasicEmgSample<T>;
  static constexpr std::size_t kMaxFsWindow = (MaxFs + 1) / 2;
  static constexpr std::size_t kMaxFs = MaxFs;

  bool configure(const EmgConfig& cfg) noexcept {
    if (!is_usable_config(cfg.fs) || !is_usable_config(cfg.low_hz) || !is_usable_config(cfg.high_hz) ||
        !is_usable_config(cfg.notch_hz) || !is_usable_config(cfg.notch_q) ||
        !is_usable_config(cfg.rms_window_s) || !is_usable_config(cfg.threshold) ||
        !is_usable_config(cfg.onset_s) || !is_usable_config(cfg.offset_s) ||
        !is_usable_config(cfg.rail) || !is_usable_config(cfg.flatline_eps) || !(cfg.fs >= 50.0) ||
        !(cfg.fs <= 4000.0) || !(cfg.fs <= static_cast<double>(MaxFs)) || !(cfg.rms_window_s >= 0.0) || !(cfg.onset_s >= 0.0) ||
        !(cfg.offset_s >= 0.0) || !(cfg.rail > 0.0) || !(cfg.flatline_eps >= 0.0) ||
        !(cfg.threshold >= 0.0)) {
      ready_ = false;
      return false;
    }
    cfg_ = cfg;
    threshold_ = static_cast<T>(cfg.threshold);
    rail_ = static_cast<T>(cfg.rail);
    flat_variance_ = cfg.flatline_eps * cfg.flatline_eps;
    double low = cfg.low_hz;
    double high = cfg.high_hz;
    if (cfg.fs <= 50.0) {
      low = 0.05 * cfg.fs;
    }
    if (high >= 0.45 * cfg.fs) {
      high = 0.45 * cfg.fs;
    }
    if (low >= high) {
      low = 0.05 * cfg.fs;
    }
    if (!bp_.configure(cfg.fs, low, high, cfg.order)) {
      ready_ = false;
      return false;
    }
    if (cfg.enable_notch &&
        (!is_usable_config(cfg.notch_hz) || !is_usable_config(cfg.notch_q) || !(cfg.notch_hz > 0.0) ||
         !(cfg.notch_q > 0.0))) {
      ready_ = false;
      return false;
    }
    notch_enabled_ = cfg.enable_notch && cfg.notch_hz < 0.5 * cfg.fs;
    if (notch_enabled_ && !notch_.configure(cfg.fs, cfg.notch_hz, cfg.notch_q)) {
      ready_ = false;
      return false;
    }
    rms_len_ = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(cfg.rms_window_s * cfg.fs)));
    artifact_window_ = std::max<std::size_t>(8, static_cast<std::size_t>(std::llround(0.5 * cfg.fs)));
    onset_needed_ = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(cfg.onset_s * cfg.fs)));
    offset_needed_ =
        std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(cfg.offset_s * cfg.fs)));
    if (rms_len_ > kMaxFsWindow || artifact_window_ > kMaxFsWindow) {
      ready_ = false;
      return false;
    }
    if (!mean_square_.configure(rms_len_) || !art_stats_.configure(artifact_window_)) {
      ready_ = false;
      return false;
    }
    reset();
    ready_ = true;
    return true;
  }

  void reset() noexcept {
    bp_.reset();
    notch_.reset();
    mean_square_.reset();
    art_stats_.reset();
    sample_index_ = -1;
    active_ = false;
    above_count_ = 0;
    below_count_ = 0;
  }

  Sample process(T x) noexcept {
    Sample out{};
    if (!ready_) {
      return out;
    }
    ++sample_index_;
    out.sample_index = sample_index_;
    out.artifacts = artifact_flags(x);
    T y = usable_or_zero(x);
    if (notch_enabled_) {
      y = notch_.process(y);
    }
    y = bp_.process(y);
    out.filtered = y;
    out.rectified = std::abs(y);
    mean_square_.push(y * y);
    out.envelope = std::sqrt(std::max(T(0), mean_square_.mean()));

    out.onset = false;
    out.offset = false;
    if (out.envelope >= threshold_) {
      ++above_count_;
      below_count_ = 0;
      if (!active_ && above_count_ >= onset_needed_) {
        active_ = true;
        out.onset = true;
      }
    } else {
      ++below_count_;
      above_count_ = 0;
      if (active_ && below_count_ >= offset_needed_) {
        active_ = false;
        out.offset = true;
      }
    }
    out.active = active_;
    return out;
  }

  [[nodiscard]] bool ready() const noexcept { return ready_; }
  [[nodiscard]] bool notch_active() const noexcept { return ready_ && notch_enabled_; }

 private:
  std::uint32_t artifact_flags(T x) noexcept {
    std::uint32_t flags = kArtifactNone;
    if (!is_usable(x)) {
      flags |= kArtifactNonFinite;
      art_stats_.push(T(0));
      return flags;
    }
    if (std::abs(x) >= rail_) {
      flags |= kArtifactSaturation;
    }
    art_stats_.push(x);
    if (art_stats_.full() && art_stats_.variance() <= flat_variance_) {
      flags |= kArtifactFlatline;
    }
    return flags;
  }

  EmgConfig cfg_{};
  BasicButterworthBandpass<T> bp_{};
  BasicNotchFilter<T> notch_{};
  MovingMean<kMaxFsWindow, T> mean_square_{};
  RuntimeWindowStats<kMaxFsWindow, T> art_stats_{};
  std::size_t rms_len_ = 1;
  std::size_t artifact_window_ = 8;
  std::size_t onset_needed_ = 1;
  std::size_t offset_needed_ = 1;
  std::size_t above_count_ = 0;
  std::size_t below_count_ = 0;
  std::int64_t sample_index_ = -1;
  double flat_variance_ = 0.0;
  T rail_ = T(0);
  T threshold_ = T(0);
  bool active_ = false;
  bool notch_enabled_ = false;
  bool ready_ = false;
};

using EmgPipeline = BasicEmgPipeline<double>;
using EmgPipelineF = BasicEmgPipeline<float>;

}  // namespace biodsp

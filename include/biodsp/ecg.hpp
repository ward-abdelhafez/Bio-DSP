#pragma once

#include "biodsp/filters.hpp"
#include "biodsp/ring_buffer.hpp"
#include "biodsp/types.hpp"
#include "biodsp/window.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace biodsp {

struct EcgConfig {
  double fs = 250.0;
  double low_hz = 5.0;
  double high_hz = 15.0;
  int order = 2;
  bool enable_notch = true;
  double notch_hz = 50.0;
  double notch_q = 30.0;
  double rail = 5.0;
  double flatline_eps = 1.0e-6;
};

struct EcgSample {
  double filtered = 0.0;
  double integrated = 0.0;
  bool r_peak = false;
  std::int64_t r_index = -1;
  double bpm = 0.0;
  double rmssd_ms = 0.0;
  double sdnn_ms = 0.0;
  std::uint32_t artifacts = 0;
  std::int64_t sample_index = -1;
};

class EcgPipeline {
 public:
  static constexpr std::size_t kMaxFsWindow = 1024;
  static constexpr std::size_t kRrCapacity = 32;
  static constexpr std::size_t kMaxMwiWindow = 320;    // 150 ms at 2 kHz is 300
  static constexpr std::size_t kMaxPeakHistory = 832;  // 400 ms at 2 kHz, plus smoothing margin

  bool configure(const EcgConfig& cfg) noexcept {
    if (!is_usable_config(cfg.fs) || !is_usable_config(cfg.low_hz) || !is_usable_config(cfg.high_hz) ||
        !is_usable_config(cfg.notch_hz) || !is_usable_config(cfg.notch_q) ||
        !is_usable_config(cfg.rail) || !is_usable_config(cfg.flatline_eps) || !(cfg.fs >= 50.0) ||
        !(cfg.fs <= 2000.0) || !(cfg.rail > 0.0) || !(cfg.flatline_eps >= 0.0)) {
      ready_ = false;
      return false;
    }
    cfg_ = cfg;
    double high = cfg.high_hz;
    if (high >= 0.45 * cfg.fs) {
      high = 0.40 * cfg.fs;
    }
    if (!(cfg.low_hz > 0.0) || !(high > cfg.low_hz)) {
      ready_ = false;
      return false;
    }
    if (!bp_.configure(cfg.fs, cfg.low_hz, high, cfg.order)) {
      ready_ = false;
      return false;
    }
    // Reject unusable notch parameters, but skip a notch that sits on or above
    // Nyquist so default 50 Hz configs still work at low sample rates.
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

    mwi_len_ = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(0.150 * cfg.fs)));
    refractory_ = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(0.200 * cfg.fs)));
    t_wave_window_ = std::llround(0.360 * cfg.fs);
    silence_ = std::llround(4.0 * cfg.fs);
    learn_samples_ = std::llround(2.0 * cfg.fs);
    flat_limit_ = std::llround(1.5 * cfg.fs);
    artifact_window_ = std::max<std::size_t>(8, static_cast<std::size_t>(std::llround(0.5 * cfg.fs)));
    // A peak is confirmed at most one refractory period late, and both the R search
    // and the slope measurement then look back up to 200 ms from the peak itself.
    const std::size_t history = 2 * refractory_ + 2;
    if (!mwi_.configure(mwi_len_) || !raw_hist_.configure(history) ||
        !slope_hist_.configure(history) || !art_stats_.configure(artifact_window_)) {
      ready_ = false;
      return false;
    }
    reset();
    ready_ = true;
    return true;
  }

  void reset() noexcept {
    restart_signal_chain();
    art_stats_.reset();
    rr_.clear();
    sample_index_ = -1;
    learn_start_ = 0;
    last_r_index_ = -1;
    last_qrs_mwi_index_ = -1;
    last_activity_ = 0;
    last_slope_ = 0.0;
    mean_rr_samples_ = 0.0;
    flat_run_ = 0;
    offset_ = 0.0;
    have_offset_ = false;
    bpm_ = 0.0;
    rmssd_ = 0.0;
    sdnn_ = 0.0;
  }

  EcgSample process(double x) noexcept {
    EcgSample out{};
    if (!ready_) {
      return out;
    }
    ++sample_index_;
    out.sample_index = sample_index_;
    out.artifacts = artifact_flags(x);
    out.bpm = bpm_;
    out.rmssd_ms = rmssd_;
    out.sdnn_ms = sdnn_;
    if (lead_off(x, out.artifacts)) {
      return out;
    }

    // Remove the first sample's offset so electrode DC or an ADC mid-scale does
    // not ring the bandpass while the thresholds are being learned.
    if (!have_offset_ && is_usable(x)) {
      offset_ = x;
      have_offset_ = true;
    }
    double y = is_usable(x) ? x - offset_ : 0.0;
    if (notch_enabled_) {
      y = notch_.process(y);
    }
    raw_hist_.push(y);
    y = bp_.process(y);
    out.filtered = y;

    const double d = (2.0 * y + d1_ - d3_ - 2.0 * d4_) / 8.0;
    d4_ = d3_;
    d3_ = d2_;
    d2_ = d1_;
    d1_ = y;
    const double sq = d * d;
    mwi_.push(sq);
    const double integ = mwi_.mean();
    out.integrated = integ;

    slope_hist_.push(std::abs(d));
    detect(integ, out);

    out.bpm = bpm_;
    out.rmssd_ms = rmssd_;
    out.sdnn_ms = sdnn_;
    return out;
  }

  [[nodiscard]] bool ready() const noexcept { return ready_; }
  [[nodiscard]] bool notch_active() const noexcept { return ready_ && notch_enabled_; }
  [[nodiscard]] const EcgConfig& config() const noexcept { return cfg_; }

 private:
  struct Peak {
    double value = 0.0;       // MWI height
    double slope = 0.0;       // max |derivative| over the MWI window ending at the peak
    std::int64_t index = -1;  // MWI peak sample
    std::int64_t r_index = -1;
  };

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

  void restart_signal_chain() noexcept {
    bp_.reset();
    notch_.reset();
    mwi_.reset();
    raw_hist_.reset();
    slope_hist_.reset();
    d1_ = d2_ = d3_ = d4_ = 0.0;
    prev_integ_ = 0.0;
    peak_value_ = 0.0;
    peak_index_ = -1;
    candidate_ = Peak{};
    spki_ = npki_ = threshold1_ = threshold2_ = 0.0;
    learn_max_ = 0.0;
    learned_ = false;
    rr_linked_ = false;
  }

  // A trace that stays flat is a detached lead: decaying thresholds would end up
  // tracking noise, and an RR interval across the gap is meaningless. Hold the
  // chain in reset and relearn from the first live sample.
  bool lead_off(double x, std::uint32_t artifacts) noexcept {
    if ((artifacts & kArtifactFlatline) == 0) {
      flat_run_ = 0;
      return false;
    }
    if (flat_run_ < flat_limit_) {
      ++flat_run_;
      return false;
    }
    if (flat_run_ == flat_limit_) {
      ++flat_run_;
      restart_signal_chain();
    }
    offset_ = x;
    have_offset_ = true;
    learn_start_ = sample_index_ + 1;
    return true;
  }

  // Peak picker on the MWI. A peak is confirmed once the MWI has halved, so ripples
  // on the plateau of one QRS stay one peak, or after a refractory period at most.
  void detect(double integ, EcgSample& out) noexcept {
    if (peak_value_ > 0.0 ? integ > peak_value_ : integ > prev_integ_) {
      peak_value_ = integ;
      peak_index_ = sample_index_;
    } else if (peak_value_ > 0.0 &&
               (integ <= 0.5 * peak_value_ || sample_index_ - peak_index_ >= refractory())) {
      if (learned_) {
        classify(measure_peak(), out);
      }
      peak_value_ = 0.0;
    }
    prev_integ_ = integ;

    if (!learned_) {
      learn(integ);
    } else if (!out.r_peak) {
      searchback(out);
      if (!out.r_peak) {
        decay_if_silent();
      }
    }
  }

  void learn(double integ) noexcept {
    learn_max_ = std::max(learn_max_, integ);
    if (sample_index_ - learn_start_ + 1 < learn_samples_) {
      return;
    }
    learn_start_ = sample_index_ + 1;
    if (!(learn_max_ > 0.0)) {
      return;  // nothing seen yet; try the next window
    }
    // A start-up artifact can leave this too high; decay_if_silent() recovers. Too
    // low is worse: at slow rates the window may hold one beat and mostly noise.
    spki_ = 0.5 * learn_max_;
    npki_ = 0.05 * learn_max_;
    learn_max_ = 0.0;
    update_thresholds();
    learned_ = true;
    last_activity_ = sample_index_;
  }

  [[nodiscard]] Peak measure_peak() const noexcept {
    Peak p;
    p.value = peak_value_;
    p.index = peak_index_;
    const std::size_t age = static_cast<std::size_t>(sample_index_ - peak_index_);
    for (std::size_t k = age; k < age + mwi_len_; ++k) {
      p.slope = std::max(p.slope, slope_hist_.ago(k));
    }
    p.r_index = locate_r(age);
    return p;
  }

  // R is the dominant deflection of the notch-filtered trace (3-sample mean) in the
  // 200 ms before the MWI peak. The 5-15 Hz bandpass crest is not used because it can
  // sit on the S wave. The negative extreme wins only when clearly larger, so a
  // normal S wave does not capture the fiducial but an inverted lead does.
  [[nodiscard]] std::int64_t locate_r(std::size_t age) const noexcept {
    const std::size_t first = std::max<std::size_t>(1, age);
    const std::size_t last = age + refractory_;
    double mean = 0.0;
    for (std::size_t k = first; k <= last; ++k) {
      mean += raw_hist_.ago(k);
    }
    mean /= static_cast<double>(last - first + 1);

    double above = 0.0;
    double below = 0.0;
    std::size_t k_above = first;
    std::size_t k_below = first;
    for (std::size_t k = first; k <= last; ++k) {
      const double v =
          (raw_hist_.ago(k - 1) + raw_hist_.ago(k) + raw_hist_.ago(k + 1)) / 3.0 - mean;
      if (v > above) {
        above = v;
        k_above = k;
      }
      if (-v > below) {
        below = -v;
        k_below = k;
      }
    }
    const std::size_t k = below > 1.25 * above ? k_below : k_above;
    return sample_index_ - static_cast<std::int64_t>(k);
  }

  void classify(const Peak& p, EcgSample& out) noexcept {
    const bool have_qrs = last_r_index_ >= 0;
    const std::int64_t since = p.index - last_qrs_mwi_index_;
    if (have_qrs && (since < refractory() || p.r_index - last_r_index_ < refractory())) {
      return;  // still the previous beat: neither signal nor noise
    }
    const bool t_wave = have_qrs && since < t_wave_window_ && p.slope < 0.5 * last_slope_;
    if (!t_wave && p.value > threshold1_) {
      accept_qrs(p, 0.125, out);
      return;
    }
    npki_ += 0.125 * (std::min(p.value, spki_) - npki_);
    update_thresholds();
    if (!t_wave && p.value > candidate_.value) {
      candidate_ = p;
    }
  }

  // Runs every sample: a missed beat is recovered on time rather than when the
  // next MWI peak happens to arrive.
  void searchback(EcgSample& out) noexcept {
    if (candidate_.value > threshold2_ && mean_rr_samples_ > 0.0 && rr_linked_ &&
        static_cast<double>(sample_index_ - last_qrs_mwi_index_) > 1.66 * mean_rr_samples_) {
      accept_qrs(candidate_, 0.25, out);
    }
  }

  // Without this, a level set too high (artifact, gain change) would never come
  // back down, because SPKI is only updated by accepted beats.
  void decay_if_silent() noexcept {
    if (sample_index_ - last_activity_ < silence_) {
      return;
    }
    last_activity_ += silence_ / 4;
    spki_ *= 0.5;
    npki_ *= 0.5;
    update_thresholds();
  }

  // By value: searchback passes candidate_, which is cleared here.
  void accept_qrs(Peak p, double gain, EcgSample& out) noexcept {
    // Clamp the update so that one artifact cannot lift the level out of reach.
    spki_ += gain * (std::min(p.value, 4.0 * spki_) - spki_);
    update_thresholds();
    candidate_ = Peak{};

    const std::int64_t rr = p.r_index - last_r_index_;
    if (rr_linked_ && rr <= silence_) {
      rr_.push_overwrite(1000.0 * static_cast<double>(rr) / cfg_.fs);
      update_hrv();
    }
    rr_linked_ = true;
    last_r_index_ = p.r_index;
    last_qrs_mwi_index_ = p.index;
    last_slope_ = p.slope;
    last_activity_ = sample_index_;
    out.r_peak = true;
    out.r_index = p.r_index;
  }

  [[nodiscard]] std::int64_t refractory() const noexcept {
    return static_cast<std::int64_t>(refractory_);
  }

  void update_thresholds() noexcept {
    threshold1_ = npki_ + 0.25 * (spki_ - npki_);
    threshold2_ = 0.5 * threshold1_;
  }

  void update_hrv() noexcept {
    double total = 0.0;
    for (std::size_t i = 0; i < rr_.size(); ++i) {
      total += rr_[i];
    }
    mean_rr_samples_ = total / static_cast<double>(rr_.size()) * cfg_.fs / 1000.0;
    if (rr_.size() >= 2) {
      double sum = 0.0;
      for (std::size_t i = 0; i < rr_.size(); ++i) {
        sum += rr_[i];
      }
      const double mean = sum / static_cast<double>(rr_.size());
      bpm_ = (mean > 0.0) ? (60000.0 / mean) : 0.0;
    }
    if (rr_.size() >= 3) {
      double sum_sq = 0.0;
      for (std::size_t i = 1; i < rr_.size(); ++i) {
        const double d = rr_[i] - rr_[i - 1];
        sum_sq += d * d;
      }
      rmssd_ = std::sqrt(sum_sq / static_cast<double>(rr_.size() - 1));

      double sum = 0.0;
      for (std::size_t i = 0; i < rr_.size(); ++i) {
        sum += rr_[i];
      }
      const double mean = sum / static_cast<double>(rr_.size());
      double var = 0.0;
      for (std::size_t i = 0; i < rr_.size(); ++i) {
        const double d = rr_[i] - mean;
        var += d * d;
      }
      sdnn_ = std::sqrt(var / static_cast<double>(rr_.size() - 1));
    }
  }

  EcgConfig cfg_{};
  ButterworthBandpass bp_{};
  NotchFilter notch_{};
  MovingMean<kMaxMwiWindow> mwi_{};
  RuntimeWindowStats<kMaxFsWindow> art_stats_{};
  DelayLine<kMaxPeakHistory> raw_hist_{};
  DelayLine<kMaxPeakHistory> slope_hist_{};
  RingBuffer<double, kRrCapacity> rr_{};
  Peak candidate_{};
  std::size_t mwi_len_ = 1;
  std::size_t refractory_ = 1;
  std::size_t artifact_window_ = 8;
  std::int64_t t_wave_window_ = 0;
  std::int64_t silence_ = 0;
  std::int64_t learn_samples_ = 0;
  std::int64_t learn_start_ = 0;
  std::int64_t flat_limit_ = 0;
  std::int64_t flat_run_ = 0;
  std::int64_t sample_index_ = -1;
  std::int64_t peak_index_ = -1;
  std::int64_t last_r_index_ = -1;
  std::int64_t last_qrs_mwi_index_ = -1;
  std::int64_t last_activity_ = 0;
  double offset_ = 0.0;
  double d1_ = 0.0, d2_ = 0.0, d3_ = 0.0, d4_ = 0.0;
  double prev_integ_ = 0.0, peak_value_ = 0.0, last_slope_ = 0.0;
  double spki_ = 0.0, npki_ = 0.0, threshold1_ = 0.0, threshold2_ = 0.0;
  double learn_max_ = 0.0;
  double mean_rr_samples_ = 0.0;
  double bpm_ = 0.0, rmssd_ = 0.0, sdnn_ = 0.0;
  bool have_offset_ = false;
  bool rr_linked_ = false;
  bool notch_enabled_ = false;
  bool learned_ = false;
  bool ready_ = false;
};

}  // namespace biodsp

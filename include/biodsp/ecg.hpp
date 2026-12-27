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

  bool configure(const EcgConfig& cfg) noexcept {
    if (!(cfg.fs >= 50.0) || !(cfg.fs <= 2000.0)) {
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
    notch_enabled_ = cfg.enable_notch && cfg.notch_hz < 0.45 * cfg.fs;
    if (notch_enabled_ && !notch_.configure(cfg.fs, cfg.notch_hz, cfg.notch_q)) {
      ready_ = false;
      return false;
    }

    mwi_len_ = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(0.150 * cfg.fs)));
    refractory_ = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(0.200 * cfg.fs)));
    search_len_ = refractory_;
    learn_samples_ = static_cast<std::int64_t>(std::llround(2.0 * cfg.fs));
    artifact_window_ = std::max<std::size_t>(8, static_cast<std::size_t>(std::llround(0.5 * cfg.fs)));
    if (mwi_len_ > kMaxFsWindow || search_len_ > kMaxFsWindow || artifact_window_ > kMaxFsWindow) {
      ready_ = false;
      return false;
    }
    if (!mwi_.configure(mwi_len_) || !bp_hist_.configure(search_len_) ||
        !raw_hist_.configure(search_len_) || !art_stats_.configure(artifact_window_)) {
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
    mwi_.reset();
    bp_hist_.reset();
    raw_hist_.reset();
    art_stats_.reset();
    rr_.clear();
    sample_index_ = -1;
    last_r_index_ = -1;
    samples_since_qrs_ = 1000000;
    mwi_z1_ = 0.0;
    mwi_z2_ = 0.0;
    d1_ = d2_ = d3_ = d4_ = 0.0;
    spki_ = 0.0;
    npki_ = 0.0;
    threshold1_ = 0.0;
    threshold2_ = 0.0;
    learn_max_ = 0.0;
    learned_ = false;
    bpm_ = 0.0;
    rmssd_ = 0.0;
    sdnn_ = 0.0;
    have_searchback_peak_ = false;
    searchback_peak_value_ = 0.0;
    searchback_peak_mwi_index_ = -1;
  }

  EcgSample process(double x) noexcept {
    EcgSample out{};
    if (!ready_) {
      return out;
    }
    ++sample_index_;
    out.sample_index = sample_index_;
    out.artifacts = artifact_flags(x);
    const double xin = finite_or_zero(x);

    double y = xin;
    if (notch_enabled_) {
      y = notch_.process(y);
    }
    raw_hist_.push(y);
    y = bp_.process(y);
    out.filtered = y;
    bp_hist_.push(y);

    const double d = (2.0 * y + d1_ - d3_ - 2.0 * d4_) / 8.0;
    d4_ = d3_;
    d3_ = d2_;
    d2_ = d1_;
    d1_ = y;
    const double sq = d * d;
    mwi_.push(sq);
    const double integ = mwi_.mean();
    out.integrated = integ;

    ++samples_since_qrs_;
    detect(integ, out);

    out.bpm = bpm_;
    out.rmssd_ms = rmssd_;
    out.sdnn_ms = sdnn_;
    mwi_z2_ = mwi_z1_;
    mwi_z1_ = integ;
    return out;
  }

  [[nodiscard]] bool ready() const noexcept { return ready_; }
  [[nodiscard]] const EcgConfig& config() const noexcept { return cfg_; }

 private:
  std::uint32_t artifact_flags(double x) noexcept {
    std::uint32_t flags = kArtifactNone;
    if (!is_finite(x)) {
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

  void detect(double integ, EcgSample& out) noexcept {
    if (!learned_) {
      learn_max_ = std::max(learn_max_, integ);
      if (sample_index_ + 1 >= learn_samples_) {
        spki_ = 0.25 * learn_max_;
        npki_ = 0.05 * learn_max_;
        update_thresholds();
        learned_ = true;
      }
    }

    // Local peak of MWI at sample_index-1 using previous two MWI values.
    const bool is_peak = (sample_index_ >= 2) && (mwi_z1_ > mwi_z2_) && (mwi_z1_ >= integ);
    if (!is_peak) {
      return;
    }
    const double peak = mwi_z1_;
    const std::int64_t peak_index = sample_index_ - 1;

    if (!learned_) {
      return;
    }

    if (peak > threshold1_ && samples_since_qrs_ >= static_cast<std::int64_t>(refractory_)) {
      accept_qrs(peak, peak_index, out);
      have_searchback_peak_ = false;
      return;
    }

    if (peak > threshold2_) {
      if (!have_searchback_peak_ || peak > searchback_peak_value_) {
        have_searchback_peak_ = true;
        searchback_peak_value_ = peak;
        searchback_peak_mwi_index_ = peak_index;
      }
    } else {
      npki_ = 0.125 * peak + 0.875 * npki_;
      update_thresholds();
    }

    const double mean_rr = mean_rr_samples();
    if (last_r_index_ >= 0 && mean_rr > 0.0 &&
        static_cast<double>(samples_since_qrs_) > 1.66 * mean_rr && have_searchback_peak_ &&
        samples_since_qrs_ >= static_cast<std::int64_t>(refractory_)) {
      accept_qrs(searchback_peak_value_, searchback_peak_mwi_index_, out);
      have_searchback_peak_ = false;
    }
  }

  void accept_qrs(double peak, std::int64_t /*mwi_index*/, EcgSample& out) noexcept {
    spki_ = 0.125 * peak + 0.875 * spki_;
    update_thresholds();

    // Localise R on the notch-filtered history. The 5–15 Hz bandpass crest can
    // sit on the S wave; powerline on the raw trace can shift the sample max.
    std::int64_t r_index = sample_index_;
    double best = raw_hist_.ago(0);
    const std::size_t n = raw_hist_.length();
    for (std::size_t k = 0; k < n; ++k) {
      double v = raw_hist_.ago(k);
      if (k > 0 && k + 1 < n) {
        v = (raw_hist_.ago(k - 1) + raw_hist_.ago(k) + raw_hist_.ago(k + 1)) / 3.0;
      }
      if (v > best) {
        best = v;
        r_index = sample_index_ - static_cast<std::int64_t>(k);
      }
    }

    if (last_r_index_ >= 0) {
      const double rr_samples = static_cast<double>(r_index - last_r_index_);
      if (rr_samples > 0.0) {
        const double rr_ms = 1000.0 * rr_samples / cfg_.fs;
        rr_.push_overwrite(rr_ms);
        update_hrv();
      }
    }
    last_r_index_ = r_index;
    samples_since_qrs_ = 0;
    out.r_peak = true;
    out.r_index = r_index;
  }

  void update_thresholds() noexcept {
    threshold1_ = npki_ + 0.25 * (spki_ - npki_);
    threshold2_ = 0.5 * threshold1_;
  }

  [[nodiscard]] double mean_rr_samples() const noexcept {
    if (rr_.empty()) {
      return 0.0;
    }
    double sum = 0.0;
    for (std::size_t i = 0; i < rr_.size(); ++i) {
      sum += rr_[i];
    }
    const double mean_ms = sum / static_cast<double>(rr_.size());
    return mean_ms * cfg_.fs / 1000.0;
  }

  void update_hrv() noexcept {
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
  RuntimeWindowStats<kMaxFsWindow> mwi_{};
  RuntimeWindowStats<kMaxFsWindow> art_stats_{};
  DelayLine<kMaxFsWindow> bp_hist_{};
  DelayLine<kMaxFsWindow> raw_hist_{};
  RingBuffer<double, kRrCapacity> rr_{};
  std::size_t mwi_len_ = 1;
  std::size_t refractory_ = 1;
  std::size_t search_len_ = 1;
  std::size_t artifact_window_ = 8;
  std::int64_t learn_samples_ = 0;
  std::int64_t sample_index_ = -1;
  std::int64_t last_r_index_ = -1;
  std::int64_t samples_since_qrs_ = 1000000;
  double d1_ = 0.0, d2_ = 0.0, d3_ = 0.0, d4_ = 0.0;
  double mwi_z1_ = 0.0, mwi_z2_ = 0.0;
  double spki_ = 0.0, npki_ = 0.0, threshold1_ = 0.0, threshold2_ = 0.0;
  double learn_max_ = 0.0;
  double bpm_ = 0.0, rmssd_ = 0.0, sdnn_ = 0.0;
  bool have_searchback_peak_ = false;
  double searchback_peak_value_ = 0.0;
  std::int64_t searchback_peak_mwi_index_ = -1;
  bool notch_enabled_ = false;
  bool learned_ = false;
  bool ready_ = false;
};

}  // namespace biodsp

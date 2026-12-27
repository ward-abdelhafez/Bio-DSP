#pragma once

#include "eeg.hpp"
#include "fft.hpp"
#include "types.hpp"
#include "window.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>

namespace biodsp {

struct MultiEegConfig {
  double fs = 256.0;
  std::size_t hop = 0;  // 0 => Window/2
  double rail = 1.0e3;
  double flatline_eps = 1.0e-9;
  // false: every channel gets its spectrum on the same frame, from the same window.
  // true: channel pairs (0 and 1, 2 and 3, ...) take turns, which lowers the worst-case
  // work per frame. Windows of different pairs then end at different times, less than one
  // hop apart, and bands[] holds each pair's latest spectrum. Waiting until every channel
  // has been ready does not line them up. Keep this false for features that compare
  // channels at the same instant, such as asymmetry or spatial maps.
  bool spread_ffts = false;
};

template <typename T, std::size_t Channels>
struct BasicMultiEegSample {
  std::array<BasicEegBandPowers<T>, Channels> bands{};
  std::array<std::uint32_t, Channels> artifacts{};
  std::array<bool, Channels> spectrum_ready{};  // true on the frame where bands[c] was updated
  std::int64_t sample_index = -1;
};

// Several EEG channels sampled together, each processed as EegPipeline would. They share
// the configuration, the FFT tables and work buffer, and two channels share each FFT.
// MaxFs is the highest sample rate configure() accepts.
template <std::size_t Channels, std::size_t Window = 256, typename T = double,
          std::size_t MaxFs = 2 * Window>
class MultiEegPipeline {
  static_assert(Channels >= 1, "at least one channel");
  static_assert(Window >= 32 && Window <= 1024 && (Window & (Window - 1)) == 0,
                "EEG window must be a power of two in [32, 1024]");
  static_assert(MaxFs >= 1, "MaxFs must be at least 1 Hz");
  static_assert(kIsSampleType<T>, "sample type must be double or float");

 public:
  using Sample = BasicMultiEegSample<T, Channels>;
  static constexpr std::size_t kChannels = Channels;
  static constexpr std::size_t kWindow = Window;
  static constexpr std::size_t kMaxFs = MaxFs;

  bool configure(const MultiEegConfig& cfg) noexcept {
    ready_ = false;
    out_ = Sample{};
    if (!is_usable_config(cfg.fs) || !is_usable_config(cfg.rail) || !is_usable_config(cfg.flatline_eps) ||
        !(cfg.fs > 0.0) || !(cfg.fs <= static_cast<double>(MaxFs)) || !(cfg.rail > 0.0) ||
        !(cfg.flatline_eps >= 0.0) || cfg.hop > Window) {
      return false;
    }
    hop_ = cfg.hop == 0 ? Window / 2 : cfg.hop;
    rail_ = static_cast<T>(cfg.rail);
    flat_variance_ = cfg.flatline_eps * cfg.flatline_eps;
    spread_ffts_ = cfg.spread_ffts;
    artifact_window_ = std::max<std::size_t>(8, static_cast<std::size_t>(std::llround(0.5 * cfg.fs)));
    for (WindowSums<T>& s : art_sums_) {
      s.configure(artifact_window_);
    }
    fft_.init_tables();
    bins_.configure(cfg.fs, Window);
    reset();
    ready_ = true;
    return true;
  }

  void reset() noexcept {
    out_ = Sample{};
    for (WindowSums<T>& s : art_sums_) {
      s.reset();
    }
    head_ = 0;
    for (std::size_t p = 0; p < kPairs; ++p) {
      frames_to_fft_[p] = static_cast<std::uint32_t>(Window + (spread_ffts_ ? p * hop_ / kPairs : 0));
    }
  }

  // One sample per channel, taken at the same instant. The result stays valid, and
  // unchanged, until the next call.
  const Sample& process(std::span<const T, Channels> frame) noexcept {
    if (!ready_) {
      return out_;
    }
    ++out_.sample_index;
    const std::size_t leaving = (head_ + kHistory - artifact_window_) % kHistory;
    for (std::size_t c = 0; c < Channels; ++c) {
      out_.artifacts[c] = push(c, frame[c], leaving);
    }
    head_ = (head_ + 1) % kHistory;
    for (std::size_t p = 0; p < kPairs; ++p) {
      const bool due = --frames_to_fft_[p] == 0;
      out_.spectrum_ready[2 * p] = due;
      if (2 * p + 1 < Channels) {
        out_.spectrum_ready[2 * p + 1] = due;
      }
      if (due) {
        frames_to_fft_[p] = static_cast<std::uint32_t>(hop_);
        compute_pair(2 * p);
      }
    }
    return out_;
  }

  [[nodiscard]] bool ready() const noexcept { return ready_; }

 private:
  using Complex = typename Radix2Fft<Window, T>::Complex;
  static constexpr std::size_t kPairs = (Channels + 1) / 2;
  // 0.5 s for the flatline check (at least 8 samples, always less than a window).
  static constexpr std::size_t kHistory = std::max(Window, (MaxFs + 1) / 2);

  std::uint32_t push(std::size_t c, T x, std::size_t leaving) noexcept {
    const T v = usable_or_zero(x);
    art_sums_[c].push(v, history_[c][leaving]);
    history_[c][head_] = v;
    if (!is_usable(x)) {
      return kArtifactNonFinite;
    }
    std::uint32_t flags = kArtifactNone;
    if (std::abs(x) >= rail_) {
      flags |= kArtifactSaturation;
    }
    if (art_sums_[c].full() && art_sums_[c].variance() <= flat_variance_) {
      flags |= kArtifactFlatline;
    }
    return flags;
  }

  void compute_pair(std::size_t c) noexcept {
    const bool two = c + 1 < Channels;
    // Two real signals fit in one complex FFT, x + iy, and separate again by symmetry.
    const T scale_x = load(c, [](Complex& w, T v) { w = Complex(v, T(0)); });
    const T scale_y = two ? load(c + 1, [](Complex& w, T v) { w.imag(v); }) : T(0);
    fft_.forward_inplace(work_.data());
    out_.bands[c] = bins_.template powers<T>([&](std::size_t k) {
      const Complex a = work_[k];
      const Complex b = work_[(Window - k) % Window];
      return scale_x * norm(a.real() + b.real(), a.imag() - b.imag());
    });
    if (two) {
      out_.bands[c + 1] = bins_.template powers<T>([&](std::size_t k) {
        const Complex a = work_[k];
        const Complex b = work_[(Window - k) % Window];
        return scale_y * norm(a.real() - b.real(), a.imag() + b.imag());
      });
    }
  }

  static T norm(T re, T im) noexcept { return re * re + im * im; }

  // Writes the last Window samples of a channel to the work buffer: mean removed and Hann
  // taper as in EegPipeline, then scaled to a peak between 0.5 and 1. Without the scaling,
  // rounding errors of a railed or loose electrode would swamp the channel it shares the
  // FFT with. A power of two adds no rounding of its own. Returns the factor that takes
  // |X[k] + conj(X[N - k])|^2 back to the channel's own power.
  template <typename Store>
  T load(std::size_t c, Store store) noexcept {
    const std::array<T, kHistory>& h = history_[c];
    const std::size_t first = (head_ + kHistory - Window) % kHistory;
    const T ref = h[first];
    T mean = T(0);
    T lo = T(0);
    T hi = T(0);
    for (std::size_t i = 0, k = first; i < Window; ++i, k = next(k)) {
      const T v = h[k] - ref;
      mean += v;
      lo = std::min(lo, v);
      hi = std::max(hi, v);
    }
    mean /= static_cast<T>(Window);
    const T peak = std::max(hi - mean, mean - lo);
    int exponent = 0;
    (void)std::frexp(peak, &exponent);
    exponent = std::max(exponent, -60);  // keeps the factors finite in float
    const T gain = std::ldexp(T(1), -exponent);
    const std::array<T, Window>& hann = fft_.hann();
    for (std::size_t i = 0, k = first; i < Window; ++i, k = next(k)) {
      store(work_[i], (h[k] - ref - mean) * gain * hann[i]);
    }
    // A flat channel has no power. What the FFT leaves there comes from its partner.
    return peak > T(0) ? std::ldexp(T(0.25), 2 * exponent) : T(0);
  }

  static std::size_t next(std::size_t k) noexcept { return k + 1 == kHistory ? 0 : k + 1; }

  Sample out_{};
  Radix2Fft<Window, T> fft_{};
  EegBandBins bins_{};
  std::array<Complex, Window> work_{};  // a member, so that process() needs little stack
  std::array<std::array<T, kHistory>, Channels> history_{};
  std::array<WindowSums<T>, Channels> art_sums_{};
  std::array<std::uint32_t, kPairs> frames_to_fft_{};
  std::size_t head_ = 0;  // where the next frame goes
  std::size_t hop_ = Window / 2;
  std::size_t artifact_window_ = 8;
  double flat_variance_ = 0.0;
  T rail_ = T(0);
  bool spread_ffts_ = false;
  bool ready_ = false;
};

template <std::size_t Channels, std::size_t Window = 256, std::size_t MaxFs = 2 * Window>
using MultiEegPipelineF = MultiEegPipeline<Channels, Window, float, MaxFs>;

}  // namespace biodsp

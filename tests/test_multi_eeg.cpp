// Every channel of MultiEegPipeline must behave like its own EegPipeline.
#include "harness.hpp"

#include "biodsp/biodsp.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <type_traits>

namespace {

template <typename T>
constexpr double kTol = std::is_same_v<T, float> ? 1.0e-5 : 1.0e-13;

template <typename T>
std::array<double, 10> values(const biodsp::BasicEegBandPowers<T>& b) {
  return {double(b.delta_abs), double(b.theta_abs), double(b.alpha_abs), double(b.beta_abs), double(b.gamma_abs),
          double(b.delta_rel), double(b.theta_rel), double(b.alpha_rel), double(b.beta_rel), double(b.gamma_rel)};
}

// Largest difference, relative to the channel's total power.
template <typename T>
double error(const biodsp::BasicEegBandPowers<T>& a, const biodsp::BasicEegBandPowers<T>& b) {
  const auto x = values(a);
  const auto y = values(b);
  const double total = x[0] + x[1] + x[2] + x[3] + x[4];
  double worst = 0.0;
  for (std::size_t i = 0; i < 10; ++i) {
    const double scale = i < 5 && total > 0.0 ? total : 1.0;
    const double d = std::abs(x[i] - y[i]) / scale;
    worst = d <= worst ? worst : d;  // keeps a NaN
  }
  return worst;
}

// Different rhythm, offset and disturbance on each channel. Deterministic.
struct Signals {
  std::uint32_t state = 1;
  double noise() {
    state = state * 1664525u + 1013904223u;
    return static_cast<double>(static_cast<std::int32_t>(state)) / 2147483648.0;
  }
  double at(std::size_t c, int i, double fs) {
    const double t = i / fs;
    const double k = static_cast<double>(c);
    double x = 10.0 * std::sin(6.283185307179586 * (3.0 + 4.0 * k) * t) + 2.0 * noise() + 40.0 * k;
    if (c % 3 == 1 && i > 700 && i < 1500) x = 12.5;                             // stuck
    if (c % 3 == 2 && i % 401 == 400) x = 5000.0;                                // railed
    if (c % 4 == 3 && i % 333 == 5) x = std::numeric_limits<double>::infinity();  // corrupt
    return x;
  }
};

template <typename T, std::size_t Channels, std::size_t Window, std::size_t MaxFs>
void matches(double fs, std::size_t hop) {
  auto multi = std::make_unique<biodsp::MultiEegPipeline<Channels, Window, T, MaxFs>>();
  auto single = std::make_unique<std::array<biodsp::EegPipeline<Window, T, MaxFs>, Channels>>();
  biodsp::MultiEegConfig mc;
  mc.fs = fs;
  mc.hop = hop;
  biodsp::EegConfig sc;
  sc.fs = fs;
  sc.hop = hop;
  EXPECT_TRUE(multi->configure(mc));
  for (auto& p : *single) EXPECT_TRUE(p.configure(sc));
  Signals sig;
  int spectra = 0;
  int flags_seen = 0;
  int different = 0;
  double worst = 0.0;
  for (int i = 0; i < 5000; ++i) {
    std::array<T, Channels> x;
    for (std::size_t c = 0; c < Channels; ++c) x[c] = static_cast<T>(sig.at(c, i, fs));
    const auto& out = multi->process(x);
    different += out.sample_index == i ? 0 : 1;
    for (std::size_t c = 0; c < Channels; ++c) {
      const auto s = (*single)[c].process(x[c]);
      different += s.artifacts == out.artifacts[c] && s.spectrum_ready == out.spectrum_ready[c] ? 0 : 1;
      spectra += s.spectrum_ready ? 1 : 0;
      flags_seen |= static_cast<int>(s.artifacts);
      const double e = error(s.bands, out.bands[c]);
      worst = e <= worst ? worst : e;
    }
  }
  EXPECT_TRUE(spectra >= 8);
  EXPECT_TRUE(Channels < 8 || flags_seen == 7);
  EXPECT_EQ(different, 0);
  EXPECT_TRUE(worst < kTol<T>);
}

// A bad electrode must not disturb the channel that shares its FFT. Measured per band,
// because the quiet channel's weakest band is the first to drown.
template <typename T>
void isolation(double loud) {
  auto multi = std::make_unique<biodsp::MultiEegPipeline<4, 256, T>>();
  auto alone = std::make_unique<biodsp::EegPipeline<256>>();
  biodsp::MultiEegConfig mc;
  EXPECT_TRUE(multi->configure(mc));
  EXPECT_TRUE(alone->configure(biodsp::EegConfig{}));
  Signals sig;
  double worst = 0.0;
  for (int i = 0; i < 4000; ++i) {
    const T quiet = static_cast<T>(std::sin(0.25 * i) + sig.noise());
    const T bad = static_cast<T>(loud * (sig.noise() + 3.0 * std::sin(0.02 * i)));
    const std::array<T, 4> frame = {quiet, bad, bad, quiet};
    const auto& out = multi->process(frame);
    const auto ref = alone->process(static_cast<double>(quiet));
    for (std::size_t c : {std::size_t(0), std::size_t(3)}) {
      EXPECT_EQ(out.artifacts[c], ref.artifacts);
      if (!out.spectrum_ready[c]) continue;
      const auto a = values(out.bands[c]);
      const auto b = values(ref.bands);
      for (std::size_t k = 0; k < 10; ++k) worst = std::max(worst, std::abs(a[k] / b[k] - 1.0));
    }
  }
  EXPECT_TRUE(worst < (std::is_same_v<T, float> ? 1.0e-4 : 1.0e-11));
}

// With spread_ffts, pairs take turns. Each spectrum still covers the last Window samples.
void spread() {
  constexpr std::size_t kCh = 5;  // pairs (0,1) (2,3) (4)
  auto multi = std::make_unique<biodsp::MultiEegPipeline<kCh, 128>>();
  auto single = std::make_unique<std::array<biodsp::EegPipeline<128>, kCh>>();
  biodsp::MultiEegConfig mc;
  mc.hop = 60;
  mc.spread_ffts = true;
  biodsp::EegConfig every;
  every.hop = 20;  // the pairs are 20 frames apart, so this covers all of them
  EXPECT_TRUE(multi->configure(mc));
  for (auto& p : *single) EXPECT_TRUE(p.configure(every));
  Signals sig;
  std::array<int, kCh> count{};
  int most_pairs = 0;
  int wrong_time = 0;
  double worst = 0.0;
  for (int i = 0; i < 2000; ++i) {
    std::array<double, kCh> x;
    for (std::size_t c = 0; c < kCh; ++c) x[c] = sig.at(c, i, 256.0);
    const auto& out = multi->process(x);
    int pairs = 0;
    for (std::size_t c = 0; c < kCh; ++c) {
      const auto s = (*single)[c].process(x[c]);
      const int since = i - 127 - 20 * static_cast<int>(c / 2);
      wrong_time += out.spectrum_ready[c] == (since >= 0 && since % 60 == 0) ? 0 : 1;
      if (out.spectrum_ready[c]) {
        wrong_time += s.spectrum_ready ? 0 : 1;
        ++count[c];
        pairs += c % 2 == 0 ? 1 : 0;
        worst = std::max(worst, error(s.bands, out.bands[c]));
      }
    }
    most_pairs = std::max(most_pairs, pairs);
  }
  EXPECT_EQ(wrong_time, 0);
  EXPECT_EQ(most_pairs, 1);
  EXPECT_TRUE(*std::min_element(count.begin(), count.end()) > 25);
  EXPECT_TRUE(worst < 1.0e-13);
}

void config_and_reset() {
  auto p = std::make_unique<biodsp::MultiEegPipelineF<3, 64>>();
  const std::array<float, 3> x = {1.0f, 2.0f, 3.0f};
  EXPECT_EQ(p->process(x).sample_index, -1);  // not configured yet
  const double nan = std::numeric_limits<double>::quiet_NaN();
  biodsp::MultiEegConfig good;
  good.fs = 128.0;
  auto refuses = [&](auto change) {
    EXPECT_TRUE(p->configure(good));
    (void)p->process(x);
    biodsp::MultiEegConfig bad = good;
    change(bad);
    EXPECT_TRUE(!p->configure(bad));
    EXPECT_TRUE(!p->ready());
    EXPECT_EQ(p->process(x).sample_index, -1);
  };
  refuses([](auto& c) { c.fs = 128.5; });  // above MaxFs = 2 * Window
  refuses([](auto& c) { c.fs = 0.0; });
  refuses([&](auto& c) { c.fs = nan; });
  refuses([](auto& c) { c.hop = 65; });
  refuses([](auto& c) { c.rail = 0.0; });
  refuses([&](auto& c) { c.flatline_eps = nan; });

  // reset() starts over, whatever came before.
  good.spread_ffts = true;
  EXPECT_TRUE(p->configure(good));
  std::array<double, 2> first{};
  for (int run = 0; run < 2; ++run) {
    double sum = 0.0;
    std::int64_t last = -1;
    Signals sig;
    for (int i = 0; i < 300; ++i) {
      std::array<float, 3> f;
      for (std::size_t c = 0; c < 3; ++c) f[c] = static_cast<float>(sig.at(c, i, 128.0));
      const auto& out = p->process(f);
      last = out.sample_index;
      for (std::size_t c = 0; c < 3; ++c) sum += static_cast<double>(out.bands[c].alpha_rel) + out.artifacts[c];
    }
    EXPECT_EQ(last, 299);
    first[static_cast<std::size_t>(run)] = sum;
    p->reset();
  }
  EXPECT_EQ(first[0], first[1]);

  // Silence is zero power, not a division by zero, and tiny signals stay finite.
  EXPECT_TRUE(p->configure(good));
  const std::array<float, 3> tiny = {0.0f, 1.0e-42f, -1.0e-20f};
  bool finite = true;
  for (int i = 0; i < 300; ++i) {
    std::array<float, 3> f = tiny;
    if (i % 2 != 0) f = {0.0f, -1.0e-42f, 1.0e-20f};
    const auto& out = p->process(f);
    for (const auto& b : out.bands) {
      for (double v : values(b)) finite = finite && std::isfinite(v);
    }
    finite = finite && out.bands[0].alpha_rel == 0.0f;
  }
  EXPECT_TRUE(finite);

  // A flat channel reads exactly zero whatever its partner does.
  EXPECT_TRUE(p->configure(good));
  Signals sig;
  bool zero = true;
  for (int i = 0; i < 300; ++i) {
    const auto& out = p->process(std::array<float, 3>{static_cast<float>(sig.at(0, i, 128.0)), 12.5f, 0.0f});
    for (double v : values(out.bands[1])) zero = zero && v == 0.0;
  }
  EXPECT_TRUE(zero);
}

template <typename T>
void all() {
  matches<T, 1, 256, 256>(256.0, 0);
  matches<T, 2, 128, 256>(250.0, 37);
  matches<T, 3, 512, 1000>(1000.0, 511);
  matches<T, 8, 256, 512>(256.0, 0);
  matches<T, 8, 32, 500>(500.0, 5);  // flatline window longer than the FFT window
  matches<T, 2, 1024, 256>(100.0, 1000);
  for (double loud : {1.0, 1.0e3, 1.0e6, 1.0e9}) isolation<T>(loud);
}

}  // namespace

int test_multi_eeg() {
  const int start = g_failures;
  all<double>();
  all<float>();
  spread();
  config_and_reset();
  return g_failures - start;
}

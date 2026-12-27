// Regression tests for detector failure modes that a clean synthetic ECG cannot show.
#include "harness.hpp"

#include "biodsp/ecg.hpp"
#include "biodsp/synthetic.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {

constexpr double kFs = 250.0;

struct Beat {
  double t;
  double amp = 1.0;
  double width = 1.0;
};

std::vector<Beat> regular(double bpm, double seconds) {
  std::vector<Beat> beats;
  for (double t = 0.4; t < seconds; t += 60.0 / bpm) beats.push_back(Beat{t});
  return beats;
}

std::vector<double> render(const std::vector<Beat>& beats, double seconds, double t_wave = 0.3) {
  const auto bump = [](double t, double mu, double sigma, double amp) {
    const double z = (t - mu) / sigma;
    return amp * std::exp(-0.5 * z * z);
  };
  std::vector<double> x(static_cast<std::size_t>(seconds * kFs));
  biodsp::Lcg rng(5);
  for (std::size_t i = 0; i < x.size(); ++i) {
    const double t = static_cast<double>(i) / kFs;
    x[i] = 0.01 * rng.normal();
    for (const Beat& b : beats) {
      const double w = 0.012 * b.width;
      x[i] += b.amp * (bump(t, b.t - 0.04 * b.width, w, -0.15) + bump(t, b.t, w, 1.0) +
                       bump(t, b.t + 0.04 * b.width, w, -0.25) + bump(t, b.t + 0.25, 0.04, t_wave));
    }
  }
  return x;
}

struct Score {
  int missed = 0;
  int extra = 0;
  bool ordered = true;
  biodsp::EcgSample last{};
};

// Beats and detections before `from` seconds are ignored (learning or recovery).
Score run(const std::vector<double>& x, const std::vector<Beat>& beats, double from = 2.5) {
  biodsp::EcgPipeline pipe;
  biodsp::EcgConfig cfg;
  cfg.fs = kFs;
  Score s;
  EXPECT_TRUE(pipe.configure(cfg));
  std::vector<double> found;
  std::int64_t previous = -1;
  for (const double v : x) {
    s.last = pipe.process(v);
    if (!s.last.r_peak) continue;
    // Never the same beat twice, never out of order.
    if (previous >= 0 && s.last.r_index - previous < static_cast<std::int64_t>(0.2 * kFs)) {
      s.ordered = false;
    }
    previous = s.last.r_index;
    found.push_back(static_cast<double>(previous) / kFs);
  }
  const auto near = [](double a, double b) { return std::abs(a - b) <= 0.02; };
  const double end = static_cast<double>(x.size()) / kFs - 0.5;
  for (const Beat& b : beats) {
    if (b.t < from || b.t > end) continue;
    if (std::none_of(found.begin(), found.end(), [&](double r) { return near(r, b.t); })) ++s.missed;
  }
  for (const double r : found) {
    if (r < from) continue;
    if (std::none_of(beats.begin(), beats.end(), [&](const Beat& b) { return near(r, b.t); })) {
      ++s.extra;
    }
  }
  return s;
}

void expect_clean(const Score& s) {
  EXPECT_EQ(s.missed, 0);
  EXPECT_EQ(s.extra, 0);
  EXPECT_TRUE(s.ordered);
}

}  // namespace

int test_ecg_robust() {
  const int start = g_failures;
  const auto beats = regular(72.0, 40.0);
  const auto clean = render(beats, 40.0);
  expect_clean(run(clean, beats));

  // An electrode or ADC offset must not inflate the learned level.
  for (const double dc : {10.0, 300.0, -2048.0}) {
    auto x = clean;
    for (double& v : x) v += dc;
    expect_clean(run(x, beats));
  }

  // One large artifact used to end detection for good.
  for (const double amp : {10.0, 50.0, 1000.0}) {
    auto x = clean;
    for (std::size_t i = 0; i < 5; ++i) x[2500 + i] += amp;
    expect_clean(run(x, beats, 14.0));
  }

  // Start-up transient inside the learning window.
  {
    auto x = clean;
    for (std::size_t i = 1; i < 250; ++i) x[i] += 20.0 * std::exp(-static_cast<double>(i) / 50.0);
    expect_clean(run(x, beats, 15.0));
  }

  // Amplitude drop to 40 %.
  {
    auto x = clean;
    for (std::size_t i = 2500; i < x.size(); ++i) x[i] *= 0.4;
    expect_clean(run(x, beats));
  }

  // Rates, including slow ones where the learning window may hold a single beat.
  for (const double bpm : {25.0, 30.0, 40.0, 120.0, 180.0}) {
    const auto b = regular(bpm, 40.0);
    const auto s = run(render(b, 40.0, bpm > 150.0 ? 0.1 : 0.3), b);
    expect_clean(s);
    EXPECT_NEAR(s.last.bpm, bpm, 1.0);
  }

  // T wave taller than R; wide QRS; inverted lead.
  expect_clean(run(render(beats, 40.0, 1.2), beats));
  {
    auto wide = beats;
    for (Beat& b : wide) b.width = 3.0;
    expect_clean(run(render(wide, 40.0), wide));
    auto x = clean;
    for (double& v : x) v = -v;
    expect_clean(run(x, beats));
  }

  // Searchback must report the missed beat's own R, not the newest samples.
  {
    auto weak = beats;
    weak[12].amp = 0.35;
    const auto s = run(render(weak, 16.0), weak);
    expect_clean(s);
    EXPECT_TRUE(s.last.rmssd_ms < 10.0);
  }

  // Detached lead: silent while flat, and no RR interval across the gap.
  {
    biodsp::EcgPipeline pipe;
    EXPECT_TRUE(pipe.configure(biodsp::EcgConfig{}));
    int while_flat = 0;
    int after = 0;
    for (std::size_t i = 0; i < clean.size(); ++i) {
      const double t = static_cast<double>(i) / kFs;
      const bool off = t >= 10.0 && t < 20.0;
      const auto s = pipe.process(off ? 1.65 : clean[i]);
      if (s.r_peak && t > 10.5 && t < 20.0) ++while_flat;
      if (s.r_peak && t > 23.0) ++after;
      if (t > 10.0) EXPECT_TRUE(s.bpm > 65.0 && s.bpm < 80.0);
    }
    EXPECT_EQ(while_flat, 0);
    EXPECT_TRUE(after >= 19);
  }
  return g_failures - start;
}

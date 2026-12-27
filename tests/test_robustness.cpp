// Corrupt, offset and silent input must not leave lasting damage in any state.
#include "harness.hpp"

#include "biodsp/biodsp.hpp"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kBad[] = {1e160, -1e300, 5e9, std::numeric_limits<double>::infinity(),
                           std::numeric_limits<double>::quiet_NaN()};

// Flags seen in the last 1000 samples of a trace that is active, then stuck at `level`.
template <typename Pipe>
std::uint32_t stuck_at(Pipe& pipe, double level, double activity) {
  biodsp::Lcg rng(4);
  std::uint32_t all = ~0u;
  for (int i = 0; i < 5000; ++i) {
    const double x = i < 2000 ? level + activity * rng.normal() : level;
    const std::uint32_t flags = pipe.process(x).artifacts;
    if (i >= 4000) all &= flags;
  }
  return all;
}

}  // namespace

// Twins are compared bit for bit, so both must run the same machine code. When the
// compiler may fuse multiply-adds, two inlined copies of process() can round differently.
template <typename Pipeline>
[[gnu::noinline]] auto step(Pipeline& p, double x) {
  return p.process(x);
}

int test_robustness() {
  const int start = g_failures;

  // Guard boundaries.
  EXPECT_TRUE(biodsp::is_usable(0.0) && biodsp::is_usable(-8388608.0));
  EXPECT_TRUE(biodsp::is_usable(biodsp::kMaxInputMagnitude));
  for (const double bad : kBad) EXPECT_TRUE(!biodsp::is_usable(bad));

  // Running sums recover from a large sample instead of keeping its rounding error.
  {
    biodsp::MovingMean<16> mean;
    biodsp::RuntimeWindowStats<16> stats;
    EXPECT_TRUE(mean.configure(10) && stats.configure(10));
    for (int i = 0; i < 40; ++i) {
      const double x = i == 7 ? 1e18 : 0.1 * (i % 5);
      mean.push(x);
      stats.push(x);
    }
    EXPECT_NEAR(mean.mean(), 0.2, 1e-15);
    EXPECT_NEAR(stats.mean(), 0.2, 1e-15);
    EXPECT_NEAR(stats.variance(), 0.02, 1e-15);
    EXPECT_NEAR(stats.rms(), std::sqrt(0.06), 1e-15);
  }

  // Corrupt samples are flagged, and each pipeline returns to the output of a twin
  // that received 0 instead.
  for (const double bad : kBad) {
    biodsp::EcgPipeline ecg, ecg_ref;
    biodsp::EmgPipeline emg, emg_ref;
    biodsp::EegPipeline<128> eeg, eeg_ref;
    EXPECT_TRUE(ecg.configure({}) && ecg_ref.configure({}));
    EXPECT_TRUE(emg.configure({}) && emg_ref.configure({}));
    EXPECT_TRUE(eeg.configure({}) && eeg_ref.configure({}));
    biodsp::SyntheticEcg gen;
    EXPECT_TRUE(gen.configure({}));
    int beats = 0;
    for (int i = 0; i < 5000; ++i) {
      const double x = i == 0 ? 0.0 : gen.next();
      const bool hit = i == 1500;
      const auto a = step(ecg, hit ? bad : x);
      const auto b = step(emg, hit ? bad : x);
      const auto c = step(eeg, hit ? bad : x);
      const auto ar = step(ecg_ref, hit ? 0.0 : x);
      const auto br = step(emg_ref, hit ? 0.0 : x);
      const auto cr = step(eeg_ref, hit ? 0.0 : x);
      EXPECT_EQ((a.artifacts & biodsp::kArtifactNonFinite) != 0, hit);
      EXPECT_EQ((b.artifacts & biodsp::kArtifactNonFinite) != 0, hit);
      EXPECT_EQ((c.artifacts & biodsp::kArtifactNonFinite) != 0, hit);
      EXPECT_TRUE(a.integrated == ar.integrated && b.envelope == br.envelope &&
                  c.bands.alpha_abs == cr.bands.alpha_abs);
      if (a.r_peak && i > 1500) ++beats;
    }
    EXPECT_TRUE(beats >= 15);
  }

  // The largest accepted input passes through and decays without lasting effect.
  {
    biodsp::EmgPipeline emg, ref;
    EXPECT_TRUE(emg.configure({}) && ref.configure({}));
    biodsp::Lcg rng(3);
    for (int i = 0; i < 12000; ++i) {
      const double x = 0.2 * rng.normal();
      const double a = emg.process(i == 2000 ? 4e9 : x).envelope;
      const double b = ref.process(i == 2000 ? 0.0 : x).envelope;
      if (i == 11999) EXPECT_NEAR(a, b, 1e-9);
    }
  }

  // A stuck input is a flatline at any level, in volts, microvolts or ADC counts.
  for (const double level : {0.0, 0.1, 0.3, 1.65, -2048.0, 8388607.0}) {
    biodsp::EcgPipeline ecg;
    biodsp::EmgPipeline emg;
    biodsp::EegPipeline256 eeg;
    EXPECT_TRUE(ecg.configure({}) && emg.configure({}) && eeg.configure({}));
    EXPECT_TRUE((stuck_at(ecg, level, 0.5) & biodsp::kArtifactFlatline) != 0);
    EXPECT_TRUE((stuck_at(emg, level, 0.5) & biodsp::kArtifactFlatline) != 0);
    EXPECT_TRUE((stuck_at(eeg, level, 20.0) & biodsp::kArtifactFlatline) != 0);
  }

  // Electrode DC must not appear as delta power.
  for (const double dc : {0.0, 50.0, -500.0, 8.0e6}) {
    biodsp::EegPipeline256 eeg;
    EXPECT_TRUE(eeg.configure({}));
    biodsp::EegSample s;
    for (int i = 0; i < 1024; ++i) s = eeg.process(dc + 10.0 * std::sin(2.0 * kPi * 10.0 * i / 256.0));
    EXPECT_TRUE(s.bands.alpha_rel > 0.999);
    EXPECT_TRUE(s.bands.delta_rel < 1e-6);
  }

  // Silence settles to exactly zero and never passes through subnormals.
  for (const double fs : {250.0, 1000.0}) {
    biodsp::ButterworthBandpass bp;
    biodsp::NotchFilter notch;
    EXPECT_TRUE(bp.configure(fs, 5.0, 15.0, 4) && notch.configure(fs, 50.0));
    biodsp::Lcg rng(6);
    bool subnormal = false;
    double y = 0.0;
    for (int i = 0; i < 200000; ++i) {
      const double x = i < 1000 ? rng.normal() : 0.0;
      y = bp.process(x);
      const double z = notch.process(x);
      subnormal = subnormal || std::fpclassify(y) == FP_SUBNORMAL || std::fpclassify(z) == FP_SUBNORMAL;
      y = std::abs(y) + std::abs(z);
    }
    EXPECT_TRUE(!subnormal);
    EXPECT_EQ(y, 0.0);
  }
  return g_failures - start;
}

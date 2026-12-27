// The single-precision pipelines must behave like the double ones on the same input.
#include "harness.hpp"

#include "biodsp/biodsp.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>

namespace {

// Beat positions must be identical: the R search looks at whole samples.
void ecg_matches(double fs, double offset, double gain, double notch_hz) {
  biodsp::SyntheticEcg gen;
  biodsp::SyntheticEcgConfig sc;
  sc.fs = fs;
  gen.configure(sc);
  biodsp::EcgConfig cfg;
  cfg.fs = fs;
  cfg.notch_hz = notch_hz;
  cfg.rail = 1.0e9;
  biodsp::EcgPipeline d;
  biodsp::EcgPipelineF f;
  EXPECT_TRUE(d.configure(cfg));
  EXPECT_TRUE(f.configure(cfg));
  int beats = 0;
  int different = 0;
  double worst_hrv = 0.0;
  for (int i = 0; i < static_cast<int>(30.0 * fs); ++i) {
    const float x = static_cast<float>(offset + gain * gen.next());
    const auto a = d.process(static_cast<double>(x));
    const auto b = f.process(x);
    beats += a.r_peak ? 1 : 0;
    different += (a.r_peak != b.r_peak || a.r_index != b.r_index || a.artifacts != b.artifacts) ? 1 : 0;
    worst_hrv = std::max(worst_hrv, std::abs(a.rmssd_ms - static_cast<double>(b.rmssd_ms)));
  }
  EXPECT_TRUE(beats > 20);
  EXPECT_EQ(different, 0);
  EXPECT_TRUE(worst_hrv < 1.0e-3);
}

template <std::size_t Window>
void eeg_matches(double offset) {
  biodsp::SyntheticEeg gen;
  biodsp::SyntheticEegConfig sc;
  sc.fs = 256.0;
  gen.configure(sc);
  biodsp::EegConfig cfg;
  cfg.fs = 256.0;
  biodsp::EegPipeline<Window> d;
  biodsp::EegPipelineF<Window> f;
  EXPECT_TRUE(d.configure(cfg));
  EXPECT_TRUE(f.configure(cfg));
  double worst = 0.0;
  for (int i = 0; i < 5000; ++i) {
    const float x = static_cast<float>(offset + gen.next());
    const auto a = d.process(static_cast<double>(x));
    const auto b = f.process(x);
    EXPECT_EQ(a.spectrum_ready, b.spectrum_ready);
    worst = std::max({worst, std::abs(a.bands.delta_rel - static_cast<double>(b.bands.delta_rel)),
                      std::abs(a.bands.alpha_rel - static_cast<double>(b.bands.alpha_rel)),
                      std::abs(a.bands.gamma_rel - static_cast<double>(b.bands.gamma_rel))});
  }
  EXPECT_TRUE(worst < 1.0e-5);
}

}  // namespace

int test_float() {
  const int start = g_failures;

  // v1.0 names still mean double.
  static_assert(std::is_same_v<decltype(biodsp::EcgSample{}.filtered), double>);
  static_assert(std::is_same_v<decltype(biodsp::EegSample{}.bands.alpha_abs), double>);
  static_assert(std::is_same_v<decltype(biodsp::EcgPipelineF{}.process(0.0f).filtered), float>);
  EXPECT_TRUE(biodsp::is_usable(5));

  const float inf = std::numeric_limits<float>::infinity();
  EXPECT_TRUE(biodsp::is_usable(4294967296.0f));
  EXPECT_TRUE(!biodsp::is_usable(std::nextafter(4294967296.0f, inf)));
  EXPECT_TRUE(!biodsp::is_usable(-inf));
  EXPECT_TRUE(!biodsp::is_usable(std::numeric_limits<float>::quiet_NaN()));

  ecg_matches(125.0, 0.0, 1.0, 50.0);
  ecg_matches(250.0, 0.0, 1.0, 50.0);
  ecg_matches(360.0, 0.0, 1.0, 60.0);
  ecg_matches(1000.0, 0.0, 1.0, 50.0);
  ecg_matches(2000.0, 0.0, 1.0, 50.0);
  ecg_matches(250.0, 2048.0, 200.0, 50.0);  // 12-bit ADC counts around mid-scale

  eeg_matches<128>(0.0);
  eeg_matches<256>(0.0);
  eeg_matches<1024>(0.0);
  eeg_matches<256>(100.0);

  // EMG: envelope and activity.
  {
    biodsp::SyntheticEmg gen;
    biodsp::SyntheticEmgConfig sc;
    sc.fs = 1000.0;
    gen.configure(sc);
    biodsp::EmgConfig cfg;
    cfg.fs = 1000.0;
    biodsp::EmgPipeline d;
    biodsp::EmgPipelineF f;
    EXPECT_TRUE(d.configure(cfg));
    EXPECT_TRUE(f.configure(cfg));
    double worst = 0.0;
    int different = 0;
    for (int i = 0; i < 10000; ++i) {
      const float x = static_cast<float>(gen.next());
      const auto a = d.process(static_cast<double>(x));
      const auto b = f.process(x);
      worst = std::max(worst, std::abs(a.envelope - static_cast<double>(b.envelope)));
      different += (a.onset != b.onset || a.offset != b.offset) ? 1 : 0;
    }
    EXPECT_TRUE(worst < 1.0e-5);
    EXPECT_EQ(different, 0);
  }

  // A quiet but live trace after a full-scale sample is not flat. With float
  // running sums its variance would vanish in rounding.
  {
    biodsp::RuntimeWindowStats<128, float> w;
    EXPECT_TRUE(w.configure(125));
    w.push(1000.0f);
    double smallest = 1.0e9;
    for (int i = 0; i < 400; ++i) {
      w.push((i % 2 == 0) ? 1.0e-3f : -1.0e-3f);
      if (w.full()) smallest = std::min(smallest, w.stddev());
    }
    EXPECT_NEAR(smallest, 1.0e-3, 1.0e-5);
  }

  // One corrupt sample is flagged and does not poison the state.
  {
    biodsp::EcgConfig cfg;
    biodsp::EcgPipelineF p;
    EXPECT_TRUE(p.configure(cfg));
    for (int i = 0; i < 1000; ++i) {
      const float x = i == 500 ? inf : 0.1f * std::sin(0.25f * static_cast<float>(i));
      const auto s = p.process(x);
      EXPECT_TRUE(std::isfinite(s.filtered) && std::isfinite(s.integrated));
      EXPECT_EQ((s.artifacts & biodsp::kArtifactNonFinite) != 0, i == 500);
    }
  }
  return g_failures - start;
}

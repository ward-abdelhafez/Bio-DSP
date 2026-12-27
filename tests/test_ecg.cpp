#include "harness.hpp"

#include "biodsp/ecg.hpp"
#include "biodsp/synthetic.hpp"

#include <cmath>
#include <limits>
#include <vector>

int test_ecg() {
  const int start = g_failures;
  biodsp::EcgPipeline pipe;
  biodsp::EcgConfig cfg;
  cfg.fs = 250.0;
  cfg.enable_notch = true;
  cfg.notch_hz = 50.0;
  EXPECT_TRUE(pipe.configure(cfg));

  biodsp::SyntheticEcg gen;
  biodsp::SyntheticEcgConfig sc;
  sc.fs = 250.0;
  sc.bpm = 72.0;
  sc.noise_std = 0.01;
  sc.powerline_amp = 0.04;
  EXPECT_TRUE(gen.configure(sc));

  int detections = 0;
  double last_bpm = 0.0;
  const int n = static_cast<int>(12.0 * sc.fs);
  for (int i = 0; i < n; ++i) {
    const auto s = pipe.process(gen.next());
    EXPECT_TRUE(std::isfinite(s.filtered));
    EXPECT_TRUE(std::isfinite(s.integrated));
    if (s.r_peak) {
      ++detections;
      EXPECT_TRUE(s.r_index >= 0);
    }
    last_bpm = s.bpm;
  }
  EXPECT_TRUE(detections >= 8);
  EXPECT_NEAR(last_bpm, 72.0, 4.0);

  // Flatline
  EXPECT_TRUE(pipe.configure(cfg));
  std::uint32_t flags = 0;
  for (int i = 0; i < 200; ++i) {
    flags = pipe.process(0.0).artifacts;
  }
  EXPECT_TRUE((flags & biodsp::kArtifactFlatline) != 0);

  // Saturation and NaN
  const auto sat = pipe.process(10.0);
  EXPECT_TRUE((sat.artifacts & biodsp::kArtifactSaturation) != 0);
  const auto nan = pipe.process(std::numeric_limits<double>::quiet_NaN());
  EXPECT_TRUE((nan.artifacts & biodsp::kArtifactNonFinite) != 0);
  EXPECT_TRUE(std::isfinite(nan.filtered));

  // Varied sample rates
  for (double fs : {128.0, 250.0, 360.0, 500.0}) {
    biodsp::EcgPipeline p;
    biodsp::EcgConfig c;
    c.fs = fs;
    c.notch_hz = 50.0;
    EXPECT_TRUE(p.configure(c));
    biodsp::SyntheticEcg g;
    biodsp::SyntheticEcgConfig gc;
    gc.fs = fs;
    gc.bpm = 60.0;
    gc.noise_std = 0.005;
    gc.powerline_amp = 0.0;
    EXPECT_TRUE(g.configure(gc));
    int det = 0;
    const int nn = static_cast<int>(10.0 * fs);
    double bpm = 0.0;
    for (int i = 0; i < nn; ++i) {
      const auto s = p.process(g.next());
      if (s.r_peak) ++det;
      bpm = s.bpm;
    }
    EXPECT_TRUE(det >= 6);
    if (bpm > 0.0) {
      EXPECT_NEAR(bpm, 60.0, 6.0);
    }
  }
  return g_failures - start;
}

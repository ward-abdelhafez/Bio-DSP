#include "harness.hpp"

#include "biodsp/emg.hpp"
#include "biodsp/synthetic.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

int test_emg() {
  const int start = g_failures;
  biodsp::EmgPipeline pipe;
  biodsp::EmgConfig cfg;
  cfg.fs = 1000.0;
  cfg.threshold = 0.08;
  cfg.enable_notch = true;
  EXPECT_TRUE(pipe.configure(cfg));

  biodsp::SyntheticEmg gen;
  biodsp::SyntheticEmgConfig sc;
  sc.fs = 1000.0;
  sc.onset_s = 1.0;
  sc.offset_s = 2.5;
  EXPECT_TRUE(gen.configure(sc));

  bool saw_onset = false;
  bool saw_offset = false;
  double max_env_rest = 0.0;
  double max_env_burst = 0.0;
  const int n = static_cast<int>(4.0 * sc.fs);
  for (int i = 0; i < n; ++i) {
    const auto s = pipe.process(gen.next());
    EXPECT_TRUE(std::isfinite(s.envelope));
    const double t = static_cast<double>(i) / sc.fs;
    if (t < 0.8) max_env_rest = std::max(max_env_rest, s.envelope);
    if (t > 1.3 && t < 2.3) max_env_burst = std::max(max_env_burst, s.envelope);
    if (s.onset) saw_onset = true;
    if (s.offset) saw_offset = true;
  }
  EXPECT_TRUE(max_env_burst > max_env_rest * 3.0);
  EXPECT_TRUE(saw_onset);
  EXPECT_TRUE(saw_offset);

  EXPECT_TRUE(pipe.configure(cfg));
  std::uint32_t flags = 0;
  for (int i = 0; i < 600; ++i) flags = pipe.process(0.0).artifacts;
  EXPECT_TRUE((flags & biodsp::kArtifactFlatline) != 0);
  EXPECT_TRUE((pipe.process(20.0).artifacts & biodsp::kArtifactSaturation) != 0);
  const auto nan = pipe.process(std::numeric_limits<double>::quiet_NaN());
  EXPECT_TRUE((nan.artifacts & biodsp::kArtifactNonFinite) != 0);
  EXPECT_TRUE(std::isfinite(nan.envelope));

  biodsp::EmgPipeline p2;
  biodsp::EmgConfig c2;
  c2.fs = 500.0;
  c2.high_hz = 200.0;
  EXPECT_TRUE(p2.configure(c2));
  EXPECT_TRUE(std::isfinite(p2.process(0.01).envelope));
  return g_failures - start;
}

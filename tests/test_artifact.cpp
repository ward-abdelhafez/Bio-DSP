#include "harness.hpp"

#include "biodsp/artifact.hpp"
#include "biodsp/types.hpp"

#include <cmath>
#include <limits>

int test_artifact() {
  const int start = g_failures;
  biodsp::ArtifactDetector<16> det;
  biodsp::ArtifactDetector<16>::Config cfg;
  cfg.rail = 1.0;
  cfg.flatline_eps = 1e-9;
  det.set_config(cfg);

  EXPECT_EQ(det.update(0.1) & biodsp::kArtifactSaturation, 0u);
  EXPECT_TRUE((det.update(1.5) & biodsp::kArtifactSaturation) != 0);
  EXPECT_TRUE((det.update(std::numeric_limits<double>::quiet_NaN()) & biodsp::kArtifactNonFinite) !=
              0);
  EXPECT_TRUE((det.update(std::numeric_limits<double>::infinity()) & biodsp::kArtifactNonFinite) !=
              0);

  det.reset();
  std::uint32_t flags = 0;
  for (int i = 0; i < 16; ++i) {
    flags = det.update(0.0);
  }
  EXPECT_TRUE((flags & biodsp::kArtifactFlatline) != 0);

  det.reset();
  for (int i = 0; i < 16; ++i) {
    flags = det.update(0.01 * static_cast<double>(i));
  }
  EXPECT_EQ(flags & biodsp::kArtifactFlatline, 0u);
  return g_failures - start;
}

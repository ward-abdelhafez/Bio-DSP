#include "harness.hpp"

#include "biodsp/filters.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace {

double rms(const std::vector<double>& x, std::size_t skip) {
  double s = 0.0;
  std::size_t n = 0;
  for (std::size_t i = skip; i < x.size(); ++i) {
    s += x[i] * x[i];
    ++n;
  }
  return n ? std::sqrt(s / static_cast<double>(n)) : 0.0;
}

std::vector<double> tone(double fs, double f, double seconds, double amp = 1.0) {
  const int n = static_cast<int>(seconds * fs);
  std::vector<double> x(static_cast<std::size_t>(n));
  constexpr double kPi = 3.14159265358979323846;
  for (int i = 0; i < n; ++i) {
    x[static_cast<std::size_t>(i)] =
        amp * std::sin(2.0 * kPi * f * static_cast<double>(i) / fs);
  }
  return x;
}

}  // namespace

int test_filters() {
  const int start = g_failures;

  biodsp::ButterworthBandpass bp;
  EXPECT_TRUE(!bp.configure(250.0, 15.0, 5.0, 4));
  EXPECT_TRUE(bp.configure(250.0, 5.0, 15.0, 4));

  auto pass = tone(250.0, 10.0, 2.0);
  auto stop = tone(250.0, 40.0, 2.0);
  std::vector<double> yp(pass.size()), ys(stop.size());
  for (std::size_t i = 0; i < pass.size(); ++i) yp[i] = bp.process(pass[i]);
  bp.reset();
  for (std::size_t i = 0; i < stop.size(); ++i) ys[i] = bp.process(stop[i]);
  EXPECT_TRUE(rms(yp, 250) > 0.4);
  EXPECT_TRUE(rms(ys, 250) < 0.05);

  // NaN/Inf must not poison state.
  bp.reset();
  const double y_nan = bp.process(std::nan(""));
  const double y_inf = bp.process(INFINITY);
  EXPECT_TRUE(std::isfinite(y_nan));
  EXPECT_TRUE(std::isfinite(y_inf));
  for (int i = 0; i < 100; ++i) {
    EXPECT_TRUE(std::isfinite(bp.process(pass[static_cast<std::size_t>(i)])));
  }

  biodsp::NotchFilter notch;
  EXPECT_TRUE(notch.configure(250.0, 50.0, 30.0));
  auto line = tone(250.0, 50.0, 2.0);
  auto keep = tone(250.0, 10.0, 2.0);
  std::vector<double> yn(line.size()), yk(keep.size());
  for (std::size_t i = 0; i < line.size(); ++i) yn[i] = notch.process(line[i]);
  notch.reset();
  for (std::size_t i = 0; i < keep.size(); ++i) yk[i] = notch.process(keep[i]);
  EXPECT_TRUE(rms(yn, 250) < 0.05);
  EXPECT_TRUE(rms(yk, 250) > 0.5);

  // 60 Hz notch at 360 Hz
  EXPECT_TRUE(notch.configure(360.0, 60.0, 30.0));
  auto line60 = tone(360.0, 60.0, 2.0);
  double acc = 0.0;
  for (std::size_t i = 0; i < line60.size(); ++i) {
    const double y = notch.process(line60[i]);
    if (i > 360) acc += y * y;
  }
  EXPECT_TRUE(std::sqrt(acc / (line60.size() - 360)) < 0.05);

  // Varied sample rates
  for (double fs : {128.0, 250.0, 256.0, 500.0, 1000.0}) {
    biodsp::ButterworthBandpass f;
    const double hi = std::min(40.0, 0.4 * fs);
    EXPECT_TRUE(f.configure(fs, 0.5, hi, 2));
    EXPECT_TRUE(std::isfinite(f.process(0.1)));
  }

  return g_failures - start;
}

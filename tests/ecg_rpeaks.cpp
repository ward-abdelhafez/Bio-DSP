// Validation helper: raw float64 samples on stdin, one line per beat on
// stdout: r_index, rmssd_ms, then rmssd_ms, sdnn_ms, nn_pairs and irregular from hrv(). Arguments: fs, notch Hz, and the pipeline:
// "double", "float", or either with "-360" for MaxFs = 360.
// With a fourth argument N: "R <r_index>" per beat and "Q <quality()>" every N samples.
// The CLI writes a full CSV row per sample, too slow for 30-minute records.
#include "biodsp/ecg.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>

template <typename T, std::size_t MaxFs>
static int run(const biodsp::EcgConfig& cfg, long quality_every) {
  static biodsp::BasicEcgPipeline<T, MaxFs> pipe;
  if (!pipe.configure(cfg)) {
    std::fputs("invalid ECG configuration\n", stderr);
    return 1;
  }
  double x = 0.0;
  while (std::fread(&x, sizeof x, 1, stdin) == 1) {
    const auto s = pipe.process(static_cast<T>(x));
    if (quality_every > 0) {
      if (s.sample_index % quality_every == quality_every - 1) std::printf("Q %.6f\n", pipe.quality());
      if (s.r_peak) std::printf("R %lld\n", static_cast<long long>(s.r_index));
    } else if (s.r_peak) {
      const biodsp::EcgHrv v = pipe.hrv();
      std::printf("%lld %.3f %.3f %.3f %d %d\n", static_cast<long long>(s.r_index),
                  static_cast<double>(s.rmssd_ms), v.rmssd_ms, v.sdnn_ms, v.nn_pairs, v.irregular ? 1 : 0);
    }
  }
  return 0;
}

int main(int argc, char** argv) {
  biodsp::EcgConfig cfg;
  if (argc > 1) cfg.fs = std::atof(argv[1]);
  if (argc > 2) cfg.notch_hz = std::atof(argv[2]);
  const char* pipeline = argc > 3 ? argv[3] : "double";
  const bool single = std::strncmp(pipeline, "float", 5) == 0;
  const long every = argc > 4 ? std::atol(argv[4]) : 0;
  if (std::strstr(pipeline, "-360") != nullptr) {
    return single ? run<float, 360>(cfg, every) : run<double, 360>(cfg, every);
  }
  return single ? run<float, 2000>(cfg, every) : run<double, 2000>(cfg, every);
}

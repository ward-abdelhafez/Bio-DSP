// Validation helper: raw float64 samples on stdin, one line per beat on
// stdout: r_index, rmssd_ms, then rmssd_ms, sdnn_ms and nn_pairs from hrv(). Arguments: fs, notch Hz, and "float" for the single-precision pipeline.
// The CLI writes a full CSV row per sample, too slow for 30-minute records.
#include "biodsp/ecg.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>

template <typename T>
static int run(const biodsp::EcgConfig& cfg) {
  static biodsp::BasicEcgPipeline<T> pipe;
  if (!pipe.configure(cfg)) {
    std::fputs("invalid ECG configuration\n", stderr);
    return 1;
  }
  double x = 0.0;
  while (std::fread(&x, sizeof x, 1, stdin) == 1) {
    const auto s = pipe.process(static_cast<T>(x));
    if (s.r_peak) {
      const biodsp::EcgHrv v = pipe.hrv();
      std::printf("%lld %.3f %.3f %.3f %d\n", static_cast<long long>(s.r_index),
                  static_cast<double>(s.rmssd_ms), v.rmssd_ms, v.sdnn_ms, v.nn_pairs);
    }
  }
  return 0;
}

int main(int argc, char** argv) {
  biodsp::EcgConfig cfg;
  if (argc > 1) cfg.fs = std::atof(argv[1]);
  if (argc > 2) cfg.notch_hz = std::atof(argv[2]);
  const bool single = argc > 3 && std::strcmp(argv[3], "float") == 0;
  return single ? run<float>(cfg) : run<double>(cfg);
}

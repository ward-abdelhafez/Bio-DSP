#include "biodsp/biodsp.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

struct Stats {
  double p50_ns = 0.0;
  double p99_ns = 0.0;
  double samples_per_sec = 0.0;
  double mean_ns = 0.0;
};

Stats summarize(std::vector<double>& ns, double total_s, std::size_t n) {
  std::sort(ns.begin(), ns.end());
  Stats s;
  s.p50_ns = ns[ns.size() / 2];
  s.p99_ns = ns[static_cast<std::size_t>(0.99 * static_cast<double>(ns.size() - 1))];
  double sum = 0.0;
  for (double v : ns) sum += v;
  s.mean_ns = sum / static_cast<double>(ns.size());
  s.samples_per_sec = static_cast<double>(n) / total_s;
  return s;
}

template <typename Fn>
Stats bench_loop(std::size_t n, Fn&& fn) {
  std::vector<double> lat;
  lat.resize(n);
  const auto t0 = Clock::now();
  for (std::size_t i = 0; i < n; ++i) {
    const auto a = Clock::now();
    fn(i);
    const auto b = Clock::now();
    lat[i] = std::chrono::duration<double, std::nano>(b - a).count();
  }
  const auto t1 = Clock::now();
  const double total_s = std::chrono::duration<double>(t1 - t0).count();
  return summarize(lat, total_s, n);
}

void print_stats(const char* name, const Stats& s) {
  std::cout << name << "  p50=" << s.p50_ns << " ns/sample  p99=" << s.p99_ns
            << " ns/sample  mean=" << s.mean_ns << " ns/sample  throughput=" << s.samples_per_sec
            << " samples/s\n";
}

void write_json(const std::string& path, const Stats& ecg, const Stats& emg, const Stats& eeg) {
  std::ofstream out(path);
  out << "{\n"
      << "  \"ecg\": {\"p50_ns\": " << ecg.p50_ns << ", \"p99_ns\": " << ecg.p99_ns
      << ", \"mean_ns\": " << ecg.mean_ns << ", \"samples_per_sec\": " << ecg.samples_per_sec
      << "},\n"
      << "  \"emg\": {\"p50_ns\": " << emg.p50_ns << ", \"p99_ns\": " << emg.p99_ns
      << ", \"mean_ns\": " << emg.mean_ns << ", \"samples_per_sec\": " << emg.samples_per_sec
      << "},\n"
      << "  \"eeg\": {\"p50_ns\": " << eeg.p50_ns << ", \"p99_ns\": " << eeg.p99_ns
      << ", \"mean_ns\": " << eeg.mean_ns << ", \"samples_per_sec\": " << eeg.samples_per_sec
      << "}\n"
      << "}\n";
}

}  // namespace

int main(int argc, char** argv) {
  std::string json_path;
  for (int i = 1; i < argc; ++i) {
    if (std::string(argv[i]) == "--json" && i + 1 < argc) {
      json_path = argv[++i];
    }
  }

  constexpr std::size_t kN = 20000;

  biodsp::SyntheticEcg ecg_gen;
  biodsp::SyntheticEcgConfig ecfg;
  ecfg.fs = 250.0;
  ecg_gen.configure(ecfg);
  std::vector<double> ecg_x(kN);
  for (double& v : ecg_x) v = ecg_gen.next();

  biodsp::SyntheticEmg emg_gen;
  biodsp::SyntheticEmgConfig mcfg;
  mcfg.fs = 1000.0;
  emg_gen.configure(mcfg);
  std::vector<double> emg_x(kN);
  for (double& v : emg_x) v = emg_gen.next();

  biodsp::SyntheticEeg eeg_gen;
  biodsp::SyntheticEegConfig gcfg;
  gcfg.fs = 256.0;
  eeg_gen.configure(gcfg);
  std::vector<double> eeg_x(kN);
  for (double& v : eeg_x) v = eeg_gen.next();

  biodsp::EcgPipeline ecg;
  biodsp::EcgConfig e;
  e.fs = 250.0;
  ecg.configure(e);
  biodsp::EmgPipeline emg;
  biodsp::EmgConfig m;
  m.fs = 1000.0;
  emg.configure(m);
  biodsp::EegPipeline<256> eeg;
  biodsp::EegConfig g;
  g.fs = 256.0;
  eeg.configure(g);

  // Warm caches / branch predictors.
  for (std::size_t i = 0; i < 512; ++i) {
    (void)ecg.process(ecg_x[i]);
    (void)emg.process(emg_x[i]);
    (void)eeg.process(eeg_x[i]);
  }
  ecg.reset();
  emg.reset();
  eeg.reset();

  const Stats ecg_s = bench_loop(kN, [&](std::size_t i) { (void)ecg.process(ecg_x[i]); });
  const Stats emg_s = bench_loop(kN, [&](std::size_t i) { (void)emg.process(emg_x[i]); });
  const Stats eeg_s = bench_loop(kN, [&](std::size_t i) { (void)eeg.process(eeg_x[i]); });

  std::cout << "Bio-DSP C++ streaming benchmark (" << kN << " samples)\n";
  print_stats("ECG", ecg_s);
  print_stats("EMG", emg_s);
  print_stats("EEG", eeg_s);

  if (!json_path.empty()) {
    write_json(json_path, ecg_s, emg_s, eeg_s);
  }
  return 0;
}

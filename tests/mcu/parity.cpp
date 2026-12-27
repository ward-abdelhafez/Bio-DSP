// Runs every pipeline on an input that is bit-identical on all targets (integer
// arithmetic only) and prints the results' bit patterns. tests/validate_mcu.py
// compares the desktop and Cortex-M output. On the MCU it also reports how much
// stack configure() and process() use, and how many instructions process() runs.
#include "biodsp/biodsp.hpp"

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <type_traits>

namespace {

std::uint32_t g_rng = 1;
double noise() {  // uniform in [-1/64, 1/64)
  g_rng = g_rng * 1664525u + 1013904223u;
  return static_cast<double>(static_cast<std::int32_t>(g_rng)) / 137438953472.0;
}

double tri(int phase, int centre, int half) {
  const int d = phase > centre ? phase - centre : centre - phase;
  return d >= half ? 0.0 : static_cast<double>(half - d) / half;
}

// Beats every 200 samples (75 BPM at 250 Hz) with P, QRS and T shapes.
double ecg_input(int i) {
  const int p = i % 200;
  return 0.1 * tri(p, 40, 10) + 1.0 * tri(p, 80, 5) - 0.2 * tri(p, 87, 4) + 0.25 * tri(p, 140, 20) +
         noise();
}
double emg_input(int i) { return ((i / 1000) % 2 != 0 ? 24.0 : 1.0) * noise(); }
double eeg_input(int i) { return tri(i % 26, 13, 13) + 0.3 * tri(i % 9, 4, 4) + noise(); }

#if defined(__arm__) && !defined(__linux__)
constexpr std::size_t kStackWords = 16384;  // 64 KB watched
std::uint32_t* stack_floor() {
  std::uint32_t* sp;
  __asm__ volatile("mov %0, sp" : "=r"(sp));
  return sp;
}
template <typename Fn>
__attribute__((noinline)) long stack_used(Fn&& fn) {
  std::uint32_t* const top = stack_floor();
  volatile std::uint32_t* const low = top - kStackWords;
  for (std::size_t i = 0; i < kStackWords - 16; ++i) low[i] = 0xA5A5A5A5u;
  fn();
  std::size_t i = 0;
  while (i < kStackWords && low[i] == 0xA5A5A5A5u) ++i;
  return static_cast<long>((kStackWords - i) * 4);
}

// SysTick. validate_mcu.py runs QEMU with -icount shift=0, where one instruction
// takes 1 ns of emulated time, so one 25 MHz tick is 40 instructions. This counts
// instructions, not cycles, and is no substitute for timing real hardware.
constexpr std::uint32_t kInstrPerTick = 40;
void counter_start() {
  *reinterpret_cast<volatile std::uint32_t*>(0xE000E014u) = 0x00FFFFFFu;
  *reinterpret_cast<volatile std::uint32_t*>(0xE000E018u) = 0u;
  *reinterpret_cast<volatile std::uint32_t*>(0xE000E010u) = 5u;
}
std::uint32_t counter() { return *reinterpret_cast<volatile std::uint32_t*>(0xE000E018u); }
std::uint32_t instructions(std::uint32_t from, std::uint32_t to) {
  return ((from - to) & 0x00FFFFFFu) * kInstrPerTick;  // counts down
}
#else
void counter_start() {}
std::uint32_t counter() { return 0; }
std::uint32_t instructions(std::uint32_t, std::uint32_t) { return 0; }
template <typename Fn>
long stack_used(Fn&& fn) {
  fn();
  return -1;
}
#endif

// newlib's printf has no %a, so print the IEEE-754 bits.
void print_bits(double v) {
  std::uint64_t b;
  std::memcpy(&b, &v, sizeof(b));
  std::printf(" %08lx%08lx", static_cast<unsigned long>(b >> 32),
              static_cast<unsigned long>(b & 0xFFFFFFFFu));
}

constexpr int kN = 5000;
double g_out[kN][3];
std::uint32_t g_max_instr = 0;
std::uint64_t g_sum_instr = 0;

template <typename T>
struct Pipes {
  biodsp::BasicEcgPipeline<T> ecg;
  biodsp::BasicEmgPipeline<T> emg;
  biodsp::EegPipeline<128, T> eeg128;
  biodsp::EegPipeline<256, T> eeg256;
  biodsp::EegPipeline<512, T> eeg512;
  biodsp::EegPipeline<1024, T> eeg1024;
  biodsp::BasicEcgPipeline<T, 250> ecg_small;
  biodsp::BasicEmgPipeline<T, 1000> emg_small;
  biodsp::EegPipeline<256, T, 256> eeg256_small;
  biodsp::MultiEegPipeline<8, 256, T> multi;
  biodsp::MultiEegPipeline<8, 256, T> multi_spread;
};
Pipes<double> g_double;
Pipes<float> g_float;

// X is what process() takes: one sample, or one frame of samples.
template <typename T, typename X = T, typename P, typename Cfg, typename Input, typename Store>
void run(const char* name, P& pipe, const Cfg& cfg, Input input, Store store) {
  g_rng = 1;
  g_max_instr = 0;
  g_sum_instr = 0;
  bool ok = false;
  const long c = stack_used([&] { ok = pipe.configure(cfg); });
  counter_start();
  const long s = stack_used([&] {
    for (int i = 0; i < kN; ++i) {
      const X x = static_cast<X>(input(i));
      const std::uint32_t t0 = counter();
      const auto& out = pipe.process(x);
      const std::uint32_t n = instructions(t0, counter());
      g_sum_instr += n;
      if (n > g_max_instr) g_max_instr = n;
      store(i, out);
    }
  });
  const char* suffix = std::is_same_v<T, float> ? "-float" : "";
  std::printf("SIZE %s%s %d %lu %ld %ld %lu %lu\n", name, suffix, ok ? 1 : 0,
              static_cast<unsigned long>(sizeof(P)), c, s,
              static_cast<unsigned long>(g_sum_instr / kN), static_cast<unsigned long>(g_max_instr));
  for (int i = 0; i < kN; ++i) {
    std::printf("OUT %s%s", name, suffix);
    for (double v : g_out[i]) print_bits(v);
    std::printf("\n");
  }
}

template <typename T, typename P>
void run_eeg(const char* name, P& pipe) {
  biodsp::EegConfig g;
  g.fs = 256.0;
  run<T>(name, pipe, g, eeg_input, [](int i, const auto& s) {
    g_out[i][0] = static_cast<double>(s.bands.alpha_abs);
    g_out[i][1] = static_cast<double>(s.bands.beta_abs);
    g_out[i][2] = static_cast<double>(s.bands.delta_rel);
  });
}

template <typename T, typename P>
void run_multi(const char* name, P& pipe, bool spread_ffts) {
  biodsp::MultiEegConfig g;
  g.fs = 256.0;
  g.spread_ffts = spread_ffts;
  const auto input = [](int i) {
    std::array<T, 8> x;
    for (int c = 0; c < 8; ++c) x[static_cast<std::size_t>(c)] = static_cast<T>((c + 1) * eeg_input(i + 3 * c));
    return x;
  };
  run<T, std::array<T, 8>>(name, pipe, g, input, [](int i, const auto& s) {
    g_out[i][0] = static_cast<double>(s.bands[0].alpha_abs);
    g_out[i][1] = static_cast<double>(s.bands[5].beta_abs);
    g_out[i][2] = static_cast<double>(s.bands[7].delta_rel);
  });
}

template <typename T, typename P>
void run_ecg(const char* name, P& pipe) {
  biodsp::EcgConfig e;
  e.fs = 250.0;
  int beats[64];
  int n_beats = 0;
  run<T>(name, pipe, e, ecg_input, [&](int i, const auto& s) {
    g_out[i][0] = static_cast<double>(s.filtered);
    g_out[i][1] = static_cast<double>(s.integrated);
    g_out[i][2] = static_cast<double>(s.rmssd_ms);
    if (s.r_peak && n_beats < 64) beats[n_beats++] = static_cast<int>(s.r_index);
  });
  for (int i = 0; i < n_beats; ++i) std::printf("BEAT %d\n", beats[i]);
}

template <typename T, typename P>
void run_emg(const char* name, P& pipe) {
  biodsp::EmgConfig m;
  m.fs = 1000.0;
  m.threshold = 0.05;
  run<T>(name, pipe, m, emg_input, [](int i, const auto& s) {
    g_out[i][0] = static_cast<double>(s.filtered);
    g_out[i][1] = static_cast<double>(s.envelope);
    g_out[i][2] = s.active ? 1.0 : 0.0;
  });
}

template <typename T>
void run_all(Pipes<T>& p) {
  run_ecg<T>("ecg", p.ecg);
  run_emg<T>("emg", p.emg);
  run_eeg<T>("eeg128", p.eeg128);
  run_eeg<T>("eeg256", p.eeg256);
  run_eeg<T>("eeg512", p.eeg512);
  run_eeg<T>("eeg1024", p.eeg1024);
  // Same pipelines, storage cut to the sample rate in use.
  run_ecg<T>("ecg-250Hz", p.ecg_small);
  run_emg<T>("emg-1000Hz", p.emg_small);
  run_eeg<T>("eeg256-256Hz", p.eeg256_small);
  run_multi<T>("eeg256x8", p.multi, false);
  run_multi<T>("eeg256x8-spread", p.multi_spread, true);
}

}  // namespace

int main() {
  run_all(g_double);
  run_all(g_float);
  std::printf("DONE\n");
  return 0;
}

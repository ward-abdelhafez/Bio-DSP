// Bio-DSP board benchmark: how long does one sample take on your board?
//
// Build with the library's include/ folder on the include path and C++20. The
// README section "Microcontrollers" has the arduino-cli command.
//
// Open the serial monitor at 115200 baud and paste the output into a "Board
// report" issue. No sensor is needed: the input is synthetic.

#include <biodsp/biodsp.hpp>

#include <array>
#include <memory>
#include <new>

#if defined(ARDUINO_ARCH_ESP32)
// A 256-sample EEG FFT needs about 6.5 KB of stack; the default loop task has 8 KB.
SET_LOOP_TASK_STACK_SIZE(16 * 1024);
#endif

namespace {

constexpr int kSamples = 2000;

struct Timing {
  uint32_t max_us = 0;
  uint32_t total_us = 0;
};

biodsp::SyntheticEcg ecg_gen;
biodsp::SyntheticEmg emg_gen;
biodsp::SyntheticEeg eeg_gen;
volatile double sink = 0.0;

// Pipelines are allocated one at a time: all of them together do not fit in the
// static memory of an ESP32. A real program would keep its one pipeline static.
// next() gives what process() takes: one sample, or one frame of samples.
template <typename Pipeline, typename Config, typename Next, typename Read>
Timing measure_input(const Config& cfg, Next next, Read read) {
  Timing t;
  std::unique_ptr<Pipeline> p(new (std::nothrow) Pipeline());
  if (!p || !p->configure(cfg)) {
    Serial.println("Not enough memory, or configure() failed");
    return t;
  }
  for (int i = 0; i < kSamples; ++i) {
    const auto x = next();  // not timed
    const uint32_t t0 = micros();
    const auto& out = p->process(x);
    const uint32_t dt = micros() - t0;
    sink = static_cast<double>(read(out));
    t.total_us += dt;
    if (dt > t.max_us) t.max_us = dt;
    if (i % 100 == 0) yield();
  }
  return t;
}

template <typename Pipeline, typename T, typename Config, typename Gen, typename Read>
Timing measure(const Config& cfg, Gen& gen, Read read) {
  return measure_input<Pipeline>(cfg, [&] { return static_cast<T>(gen.next()); }, read);
}

void report(const char* name, double fs, const Timing& t) {
  const double budget_us = 1.0e6 / fs;
  Serial.print(name);
  Serial.print(": mean ");
  Serial.print(static_cast<double>(t.total_us) / kSamples, 1);
  Serial.print(" us, max ");
  Serial.print(t.max_us);
  Serial.print(" us, budget ");
  Serial.print(budget_us, 0);
  Serial.print(" us per sample at ");
  Serial.print(fs, 0);
  Serial.print(" Hz, worst case uses ");
  Serial.print(100.0 * t.max_us / budget_us, 1);
  Serial.println(" %");
}

void run() {
  Serial.println();
  Serial.print("Bio-DSP ");
  Serial.print(biodsp::version());
  Serial.println(" board benchmark");
#if defined(ARDUINO_BOARD)
  Serial.print("Board: ");
  Serial.println(ARDUINO_BOARD);
#endif
#if defined(F_CPU)
  Serial.print("CPU clock (Hz): ");
  Serial.println(static_cast<unsigned long>(F_CPU));
#endif
  Serial.print("Compiler: ");
  Serial.println(__VERSION__);

  biodsp::SyntheticEcgConfig ecg_sc;
  ecg_sc.fs = 250.0;
  ecg_gen.configure(ecg_sc);
  biodsp::EcgConfig ecg_cfg;
  ecg_cfg.fs = 250.0;

  biodsp::SyntheticEmgConfig emg_sc;
  emg_sc.fs = 1000.0;
  emg_gen.configure(emg_sc);
  biodsp::EmgConfig emg_cfg;
  emg_cfg.fs = 1000.0;

  biodsp::SyntheticEegConfig eeg_sc;
  eeg_sc.fs = 256.0;
  eeg_gen.configure(eeg_sc);
  biodsp::EegConfig eeg_cfg;
  eeg_cfg.fs = 256.0;

  int beats = 0;
  int beats_f = 0;
  report("ECG double", 250.0,
         measure<biodsp::EcgPipeline, double>(ecg_cfg, ecg_gen, [&](const auto& s) {
           beats += s.r_peak ? 1 : 0;
           return s.integrated;
         }));
  ecg_gen.configure(ecg_sc);  // same signal again
  report("ECG float", 250.0,
         measure<biodsp::EcgPipelineF, float>(ecg_cfg, ecg_gen, [&](const auto& s) {
           beats_f += s.r_peak ? 1 : 0;
           return s.integrated;
         }));
  const auto envelope = [](const auto& s) { return s.envelope; };
  report("EMG double", 1000.0, measure<biodsp::EmgPipeline, double>(emg_cfg, emg_gen, envelope));
  report("EMG float", 1000.0, measure<biodsp::EmgPipelineF, float>(emg_cfg, emg_gen, envelope));
  const auto alpha = [](const auto& s) { return s.bands.alpha_rel; };
  report("EEG-256 double", 256.0,
         measure<biodsp::EegPipeline<256>, double>(eeg_cfg, eeg_gen, alpha));
  report("EEG-256 float", 256.0,
         measure<biodsp::EegPipelineF<256>, float>(eeg_cfg, eeg_gen, alpha));

  // Eight channels at once; a "sample" below is one frame of all eight.
  const auto frame = [&] {
    std::array<float, 8> x;
    for (float& v : x) v = static_cast<float>(eeg_gen.next());
    return x;
  };
  const auto alpha0 = [](const auto& s) { return s.bands[0].alpha_rel; };
  biodsp::MultiEegConfig multi_cfg;
  multi_cfg.fs = 256.0;
  report("EEG-256 float, 8 channels", 256.0,
         measure_input<biodsp::MultiEegPipelineF<8>>(multi_cfg, frame, alpha0));
  multi_cfg.spread_ffts = true;
  report("EEG-256 float, 8 channels, FFTs spread", 256.0,
         measure_input<biodsp::MultiEegPipelineF<8>>(multi_cfg, frame, alpha0));

  Serial.print("Beats found (double, float): ");
  Serial.print(beats);
  Serial.print(", ");
  Serial.println(beats_f);
#if defined(ARDUINO_ARCH_ESP32)
  Serial.print("Loop task stack never used (bytes): ");
  Serial.println(static_cast<unsigned long>(uxTaskGetStackHighWaterMark(nullptr)));
#endif
  Serial.println("Done. Repeats in 10 s.");
}

}  // namespace

void setup() {
  Serial.begin(115200);
  delay(1000);
}

void loop() {
  run();
  delay(10000);
}

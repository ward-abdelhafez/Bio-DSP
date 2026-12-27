// Bio-DSP heart rate: finds heartbeats and prints the heart rate.
//
// Runs without a sensor, on a synthetic ECG. To use your own ECG front end,
// replace read_ecg(). Needs Espressif's ESP32 core 3 or later (C++20).
//
// Not a medical device. While electrodes are on a person, run the board from a
// battery, not from a mains-powered computer or charger.

#include <BioDSP.h>

constexpr uint32_t kFs = 250;  // samples per second

// float, with memory sized for this sample rate. Keep pipelines global or static:
// they are too large for the stack.
biodsp::BasicEcgPipeline<float, kFs> ecg;
biodsp::SyntheticEcg synthetic;

// One ECG sample. Any unit works, but values at or beyond EcgConfig::rail (5.0 by
// default) count as saturated, so convert raw ADC counts to volts or raise the rail.
float read_ecg() {
  return static_cast<float>(synthetic.next());
  // return analogReadMilliVolts(34) / 1000.0f;
}

void setup() {
  Serial.begin(115200);

  biodsp::SyntheticEcgConfig source;
  source.fs = kFs;
  synthetic.configure(source);

  biodsp::EcgConfig cfg;
  cfg.fs = kFs;
  cfg.notch_hz = 50.0;  // 60.0 where the mains frequency is 60 Hz
  if (!ecg.configure(cfg)) {
    Serial.println("Invalid configuration");
    while (true) delay(1000);
  }
}

void loop() {
  // Good enough for a demo. For accurate HRV, sample from a hardware timer.
  static uint32_t next = micros();
  if (static_cast<int32_t>(micros() - next) < 0) return;
  next += 1000000UL / kFs;

  const auto s = ecg.process(read_ecg());
  if (s.r_peak) {
    Serial.print("Beat. Heart rate: ");
    Serial.print(s.bpm, 1);
    Serial.print(" bpm, signal quality: ");
    Serial.println(ecg.quality(), 2);
  }
}

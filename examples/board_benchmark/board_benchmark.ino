// Bio-DSP board benchmark: how long does one sample take on your board?
//
// Install the library, then open this sketch from File > Examples > Bio-DSP. Needs
// Espressif's ESP32 core 3 or later (C++20).
//
// Open the serial monitor at 115200 baud and paste the output into a "Board
// report" issue. No sensor is needed: the input is synthetic.

#include <BioDSP.h>

#include "benchmark.h"

#if defined(ARDUINO_ARCH_ESP32)
// A 256-sample EEG FFT needs about 6.5 KB of stack; the default loop task has 8 KB.
SET_LOOP_TASK_STACK_SIZE(16 * 1024);
#endif

void setup() {
  Serial.begin(115200);
  delay(1000);
}

void loop() {
  run();
  delay(10000);
}

// One pipeline per build, used to measure code size (BIODSP_FOOTPRINT: 0 none,
// 1 ECG, 2 EMG, 3 EEG with a 256-sample window) and sample type (BIODSP_SAMPLE). Built without exceptions or RTTI.
#include "biodsp/biodsp.hpp"

volatile BIODSP_SAMPLE g_in = 0;
volatile BIODSP_SAMPLE g_sink = 0;

#if BIODSP_FOOTPRINT == 1
biodsp::BasicEcgPipeline<BIODSP_SAMPLE> g_pipe;
biodsp::EcgConfig g_cfg;
static BIODSP_SAMPLE step(BIODSP_SAMPLE x) { return g_pipe.process(x).bpm; }
#elif BIODSP_FOOTPRINT == 2
biodsp::BasicEmgPipeline<BIODSP_SAMPLE> g_pipe;
biodsp::EmgConfig g_cfg;
static BIODSP_SAMPLE step(BIODSP_SAMPLE x) { return g_pipe.process(x).envelope; }
#elif BIODSP_FOOTPRINT == 3
biodsp::EegPipeline<256, BIODSP_SAMPLE> g_pipe;
biodsp::EegConfig g_cfg;
static BIODSP_SAMPLE step(BIODSP_SAMPLE x) { return g_pipe.process(x).bands.alpha_rel; }
#endif

int main() {
#if BIODSP_FOOTPRINT != 0
  if (!g_pipe.configure(g_cfg)) return 1;
  for (int i = 0; i < 1000; ++i) g_sink = step(g_in);
#endif
  return 0;
}

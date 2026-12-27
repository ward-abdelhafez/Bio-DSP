// Entry header for the Arduino IDE, which only looks in src/. With CMake or
// PlatformIO, #include <biodsp/biodsp.hpp> works too and is the same thing.
#pragma once

#if !defined(__cplusplus) || __cplusplus < 202002L
#error "Bio-DSP needs C++20. On ESP32, use Espressif's Arduino core 3 or later. From a .c file, include <BioDSP_C.h>."
#endif

#include "../include/biodsp/biodsp.hpp"

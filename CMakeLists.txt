cmake_minimum_required(VERSION 3.16)
project(biodsp VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

option(BIODSP_SANITIZE "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(BIODSP_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" ON)
option(BIODSP_BUILD_TESTS "Build unit tests" ON)
option(BIODSP_BUILD_BENCH "Build benchmark harness" ON)
option(BIODSP_BUILD_CLI "Build streaming CLI" ON)

add_library(biodsp_headers INTERFACE)
target_include_directories(biodsp_headers INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>
)
target_compile_features(biodsp_headers INTERFACE cxx_std_20)

function(biodsp_apply_flags target)
  target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
  if(BIODSP_WARNINGS_AS_ERRORS)
    target_compile_options(${target} PRIVATE -Werror)
  endif()
  if(BIODSP_SANITIZE)
    target_compile_options(${target} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(${target} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
  endif()
endfunction()

add_library(biodsp SHARED src/biodsp_c.cpp)
target_link_libraries(biodsp PUBLIC biodsp_headers)
target_compile_definitions(biodsp PRIVATE BIODSP_BUILDING_DLL)
set_target_properties(biodsp PROPERTIES OUTPUT_NAME biodsp)
biodsp_apply_flags(biodsp)

add_library(biodsp_static STATIC src/biodsp_c.cpp)
target_link_libraries(biodsp_static PUBLIC biodsp_headers)
set_target_properties(biodsp_static PROPERTIES OUTPUT_NAME biodsp)
biodsp_apply_flags(biodsp_static)

if(BIODSP_BUILD_CLI)
  add_executable(biodsp_cli apps/biodsp_cli.cpp)
  target_link_libraries(biodsp_cli PRIVATE biodsp_headers)
  biodsp_apply_flags(biodsp_cli)
endif()

if(BIODSP_BUILD_TESTS)
  enable_testing()
  add_executable(biodsp_tests
    tests/test_main.cpp
    tests/test_ring_buffer.cpp
    tests/test_filters.cpp
    tests/test_artifact.cpp
    tests/test_ecg.cpp
    tests/test_ecg_robust.cpp
    tests/test_emg.cpp
    tests/test_eeg.cpp
    tests/test_robustness.cpp
    tests/test_c_api.cpp
  )
  target_include_directories(biodsp_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  target_link_libraries(biodsp_tests PRIVATE biodsp)
  biodsp_apply_flags(biodsp_tests)
  add_test(NAME biodsp_unit_tests COMMAND biodsp_tests)

  add_executable(biodsp_zero_alloc tests/test_zero_alloc.cpp)
  target_include_directories(biodsp_zero_alloc PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  target_link_libraries(biodsp_zero_alloc PRIVATE biodsp_headers)
  biodsp_apply_flags(biodsp_zero_alloc)
  add_test(NAME biodsp_zero_alloc COMMAND biodsp_zero_alloc)

  # The input guard must survive the flag users are most likely to add on an MCU.
  add_executable(biodsp_fast_math tests/test_fast_math.cpp)
  target_include_directories(biodsp_fast_math PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  target_link_libraries(biodsp_fast_math PRIVATE biodsp_headers)
  biodsp_apply_flags(biodsp_fast_math)
  target_compile_options(biodsp_fast_math PRIVATE -O2 -ffast-math)
  add_test(NAME biodsp_fast_math COMMAND biodsp_fast_math)

  # Used by tests/validate_mitbih.py, which needs network access and is not a ctest.
  add_executable(biodsp_ecg_rpeaks tests/ecg_rpeaks.cpp)
  target_link_libraries(biodsp_ecg_rpeaks PRIVATE biodsp_headers)
  biodsp_apply_flags(biodsp_ecg_rpeaks)
endif()

if(BIODSP_BUILD_BENCH)
  add_executable(biodsp_bench bench/bench_streaming.cpp)
  target_link_libraries(biodsp_bench PRIVATE biodsp_headers)
  biodsp_apply_flags(biodsp_bench)
endif()

cmake_minimum_required(VERSION 3.16)
project(biodsp VERSION 1.2.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_CXX_VISIBILITY_PRESET hidden)
set(CMAKE_C_VISIBILITY_PRESET hidden)
set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)

option(BIODSP_SANITIZE "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(BIODSP_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" ON)
option(BIODSP_BUILD_TESTS "Build unit tests" ON)
option(BIODSP_BUILD_BENCH "Build benchmark harness" ON)
option(BIODSP_BUILD_CLI "Build streaming CLI" ON)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

add_library(biodsp_headers INTERFACE)
add_library(biodsp::biodsp_headers ALIAS biodsp_headers)
set_target_properties(biodsp_headers PROPERTIES EXPORT_NAME biodsp_headers)
target_include_directories(biodsp_headers INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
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
add_library(biodsp::biodsp ALIAS biodsp)
target_link_libraries(biodsp PUBLIC biodsp_headers)
target_compile_definitions(biodsp PRIVATE BIODSP_BUILDING_DLL)
target_compile_definitions(biodsp PUBLIC BIODSP_SHARED)
set_target_properties(biodsp PROPERTIES
  OUTPUT_NAME biodsp
  VERSION ${PROJECT_VERSION}
  SOVERSION 1
  CXX_VISIBILITY_PRESET hidden
  C_VISIBILITY_PRESET hidden
  VISIBILITY_INLINES_HIDDEN ON
)
biodsp_apply_flags(biodsp)

add_library(biodsp_static STATIC src/biodsp_c.cpp)
add_library(biodsp::biodsp_static ALIAS biodsp_static)
target_link_libraries(biodsp_static PUBLIC biodsp_headers)
target_compile_definitions(biodsp_static PUBLIC BIODSP_STATIC)
set_target_properties(biodsp_static PROPERTIES OUTPUT_NAME biodsp EXPORT_NAME biodsp_static)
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
    tests/test_pr_c.cpp
    tests/test_float.cpp
    tests/test_max_fs.cpp
    tests/test_multi_eeg.cpp
    tests/test_hrv.cpp
    tests/test_quality.cpp
  )
  target_include_directories(biodsp_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  target_link_libraries(biodsp_tests PRIVATE biodsp)
  biodsp_apply_flags(biodsp_tests)
  add_test(NAME biodsp_unit_tests COMMAND biodsp_tests)

  add_executable(biodsp_c99 tests/test_c99.c)
  target_link_libraries(biodsp_c99 PRIVATE biodsp)
  target_compile_options(biodsp_c99 PRIVATE -Wall -Wextra -Wpedantic)
  if(BIODSP_WARNINGS_AS_ERRORS)
    target_compile_options(biodsp_c99 PRIVATE -Werror)
  endif()
  if(BIODSP_SANITIZE)
    target_compile_options(biodsp_c99 PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(biodsp_c99 PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
  endif()
  add_test(NAME biodsp_c99 COMMAND biodsp_c99)
  add_test(NAME biodsp_versions
    COMMAND ${CMAKE_COMMAND} -DROOT=${CMAKE_CURRENT_SOURCE_DIR} -DVERSION=${PROJECT_VERSION}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_versions.cmake)

  add_executable(biodsp_eeg_nomem tests/test_eeg_nomem.cpp)
  target_link_libraries(biodsp_eeg_nomem PRIVATE biodsp_static)
  biodsp_apply_flags(biodsp_eeg_nomem)
  add_test(NAME biodsp_eeg_nomem COMMAND biodsp_eeg_nomem)

  add_executable(biodsp_zero_alloc tests/test_zero_alloc.cpp)
  target_include_directories(biodsp_zero_alloc PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  target_link_libraries(biodsp_zero_alloc PRIVATE biodsp_static)
  biodsp_apply_flags(biodsp_zero_alloc)
  add_test(NAME biodsp_zero_alloc COMMAND biodsp_zero_alloc)

  # The heap-free C API: library source and application compiled together, as on an MCU.
  # "small" is float with handles cut to the sample rates the test uses.
  foreach(precision double float small)
    set(t biodsp_c_static_${precision})
    add_executable(${t} tests/test_c_static.c src/biodsp_c.cpp)
    target_link_libraries(${t} PRIVATE biodsp_headers)
    target_compile_definitions(${t} PRIVATE BIODSP_STATIC BIODSP_C_NO_HEAP)
    if(NOT precision STREQUAL "double")
      target_compile_definitions(${t} PRIVATE BIODSP_C_SINGLE_PRECISION)
    endif()
    if(precision STREQUAL "small")
      target_compile_definitions(${t} PRIVATE
        BIODSP_C_ECG_MAX_FS=250 BIODSP_C_EMG_MAX_FS=1000 BIODSP_C_EEG_MAX_FS=256)
    endif()
    biodsp_apply_flags(${t})
    add_test(NAME ${t} COMMAND ${t})
  endforeach()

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

  if(BIODSP_BUILD_CLI)
    add_test(NAME biodsp_cli_csv_column
      COMMAND ${CMAKE_COMMAND}
        -DCLI=$<TARGET_FILE:biodsp_cli>
        -DWORKDIR=${CMAKE_CURRENT_BINARY_DIR}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_cli_csv.cmake)
  endif()
endif()

if(BIODSP_BUILD_BENCH)
  add_executable(biodsp_bench bench/bench_streaming.cpp)
  target_link_libraries(biodsp_bench PRIVATE biodsp_headers)
  biodsp_apply_flags(biodsp_bench)
endif()

install(TARGETS biodsp biodsp_static biodsp_headers
  EXPORT biodspTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)
install(DIRECTORY include/biodsp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT biodspTargets
  FILE biodspTargets.cmake
  NAMESPACE biodsp::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/biodsp
)

# C++ runtime that a C-only consumer of the installed static library must link.
if(APPLE OR CMAKE_CXX_FLAGS MATCHES "-stdlib=libc\\+\\+")
  set(BIODSP_CXX_RUNTIME c++)
elseif(UNIX)
  set(BIODSP_CXX_RUNTIME stdc++ m)
else()
  set(BIODSP_CXX_RUNTIME "")
endif()
configure_package_config_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/cmake/biodspConfig.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/biodspConfig.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/biodsp
)
write_basic_package_version_file(
  ${CMAKE_CURRENT_BINARY_DIR}/biodspConfigVersion.cmake
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion
)
install(FILES
  ${CMAKE_CURRENT_BINARY_DIR}/biodspConfig.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/biodspConfigVersion.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/biodsp
)

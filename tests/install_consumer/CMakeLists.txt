# A C-only project that uses an installed Bio-DSP. Configure it with
# -DCMAKE_PREFIX_PATH=<install prefix>; see AGENTS.md.
cmake_minimum_required(VERSION 3.16)
project(biodsp_install_consumer C)

find_package(biodsp REQUIRED)
enable_testing()

foreach(lib biodsp biodsp_static)
  add_executable(use_${lib} ../test_c99.c)
  target_link_libraries(use_${lib} PRIVATE biodsp::${lib})
  add_test(NAME use_${lib} COMMAND use_${lib})
endforeach()

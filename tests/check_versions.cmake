# cmake -DROOT=<repository> -DVERSION=<project version> -P check_versions.cmake
# The version is written in several files. They must agree, and each release needs notes.
function(check file pattern)
  file(READ "${ROOT}/${file}" text)
  string(REGEX MATCH "${pattern}" found "${text}")
  if(NOT CMAKE_MATCH_1 STREQUAL VERSION)
    message(SEND_ERROR "${file}: version '${CMAKE_MATCH_1}', expected '${VERSION}'")
  endif()
endfunction()

check(include/biodsp/types.hpp "kVersion = \"([0-9.]+)\"")
check(library.properties "version=([0-9.]+)")
check(library.json "\"version\": \"([0-9.]+)\"")
check(CHANGELOG.md "\n## ([0-9]+[.][0-9]+[.][0-9]+)")
check(SPEC.md "\nv([0-9.]+[0-9])[.] `biodsp::version")

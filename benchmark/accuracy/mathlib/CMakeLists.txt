# mathlib benchmark (#2164): sqrt, exp and log across the number systems, measured in
# evaluations per second and in decimal digits of accuracy against an efloat reference.
# One executable built from one translation unit per family, so that no single compile
# instantiates every type. A measurement tool: its output is data, not pass/fail, so it is
# not registered as a ctest, and no CI tier builds it (UNIVERSAL_BUILD_BENCHMARK_MATHLIB).
file (GLOB SOURCES "./*.cpp")
compile_multifile_target("false" accuracy_mathlib "Benchmarks/Accuracy/mathlib" ${SOURCES})

# the flags the report states with its results, in a generated header: a compile definition is a
# list item, which a semicolon in the flags would split. Multi-config generators pick the
# configuration at build time, so the header is generated per configuration and its text is chosen
# by generator expression. Repeated arguments are kept (a repeated -include is two arguments). The
# text becomes a C string literal, so backslashes and double quotes are escaped; ">" and ","
# would end or split a generator expression, so they are written as $<ANGLE-R> and $<COMMA>.
set(_mathlib_flags "")
set(_mathlib_cfg_flags "")
foreach(_var CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_DEBUG CMAKE_CXX_FLAGS_RELEASE CMAKE_CXX_FLAGS_RELWITHDEBINFO CMAKE_CXX_FLAGS_MINSIZEREL)
  set(_f "${${_var}}")
  string(REPLACE "\\" "\\\\" _f "${_f}")
  string(REPLACE "\"" "\\\"" _f "${_f}")
  string(REPLACE ">" "$<ANGLE-R>" _f "${_f}")
  string(REPLACE "," "$<COMMA>" _f "${_f}")
  if(_var STREQUAL "CMAKE_CXX_FLAGS")
    set(_mathlib_flags "${_f}")
  else()
    string(REPLACE "CMAKE_CXX_FLAGS_" "" _cfg "${_var}")
    string(APPEND _mathlib_cfg_flags "$<$<CONFIG:${_cfg}>:${_f}>")
  endif()
endforeach()
file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/generated/$<CONFIG>/mathlib_flags.hpp"
     CONTENT "#pragma once\n#define MATHLIB_BENCHMARK_FLAGS \"$<CONFIG>: ${_mathlib_flags} ${_mathlib_cfg_flags}\"\n")
target_include_directories(accuracy_mathlib PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated/$<CONFIG>")

# the width-class benchmark (#2277) shares the harness and the flags header
add_subdirectory(width)

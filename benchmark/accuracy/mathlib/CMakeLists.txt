# mathlib benchmark (#2164): sqrt, exp and log across the number systems, measured in
# evaluations per second and in decimal digits of accuracy against an efloat reference.
# One executable built from one translation unit per family, so that no single compile
# instantiates every type. A measurement tool: its output is data, not pass/fail, so it is
# not registered as a ctest, and no CI tier builds it (UNIVERSAL_BUILD_BENCHMARK_MATHLIB).
file (GLOB SOURCES "./*.cpp")
compile_multifile_target("false" accuracy_mathlib "Benchmarks/Accuracy/mathlib" ${SOURCES})

# the flags the report states with its results. Multi-config generators pick the configuration at
# build time, so it and its flags are chosen by generator expression; the configuration flags are
# reported after the common ones, without dropping repeats (a repeated -include is two arguments).
# The text becomes a C string literal: backslashes, then double quotes, are escaped.
function(_mathlib_escape out text)
  string(REPLACE "\\" "\\\\" text "${text}")
  string(REPLACE "\"" "\\\"" text "${text}")
  set(${out} "${text}" PARENT_SCOPE)
endfunction()
_mathlib_escape(_mathlib_flags "${CMAKE_CXX_FLAGS}")
set(_mathlib_cfg_flags "")
foreach(_cfg DEBUG RELEASE RELWITHDEBINFO MINSIZEREL)
  _mathlib_escape(_f "${CMAKE_CXX_FLAGS_${_cfg}}")
  string(APPEND _mathlib_cfg_flags "$<$<CONFIG:${_cfg}>:${_f}>")
endforeach()
target_compile_definitions(accuracy_mathlib PRIVATE "MATHLIB_BENCHMARK_FLAGS=\"$<CONFIG>: ${_mathlib_flags} ${_mathlib_cfg_flags}\"")

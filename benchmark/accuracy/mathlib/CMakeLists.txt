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
set(_mathlib_cfg_flags "")
foreach(_cfg DEBUG RELEASE RELWITHDEBINFO MINSIZEREL)
  string(APPEND _mathlib_cfg_flags "$<$<CONFIG:${_cfg}>:${CMAKE_CXX_FLAGS_${_cfg}}>")
endforeach()
target_compile_definitions(accuracy_mathlib PRIVATE "MATHLIB_BENCHMARK_FLAGS=\"$<CONFIG>: ${CMAKE_CXX_FLAGS} ${_mathlib_cfg_flags}\"")

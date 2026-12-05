# mathlib benchmark (#2164): sqrt, exp and log across the number systems, measured in
# evaluations per second and in decimal digits of accuracy against an efloat reference.
# One executable built from one translation unit per family, so that no single compile
# instantiates every type. A measurement tool: its output is data, not pass/fail, so it is
# not registered as a ctest, and no CI tier builds it (UNIVERSAL_BUILD_BENCHMARK_MATHLIB).
file (GLOB SOURCES "./*.cpp")
compile_multifile_target("false" accuracy_mathlib "Benchmarks/Accuracy/mathlib" ${SOURCES})

# the flags the report states with its results
string(TOUPPER "${CMAKE_BUILD_TYPE}" _mathlib_config)
separate_arguments(_mathlib_flags UNIX_COMMAND "${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${_mathlib_config}}")
list(REMOVE_DUPLICATES _mathlib_flags)
list(JOIN _mathlib_flags " " _mathlib_flags)
target_compile_definitions(accuracy_mathlib PRIVATE "MATHLIB_BENCHMARK_FLAGS=\"${CMAKE_BUILD_TYPE}: ${_mathlib_flags}\"")

# Baseline check of the width-class mathlib benchmark (#2328): the driver built with the narrow
# classes alone, run on the 4-, 8- and 10-bit classes, and its accuracy columns compared with the
# committed baseline.csv and table4.md. Timing, compiler, flags and machine are left out. The check
# covers the harness itself: the input generator, ulps_of, the correct-rounding rules and the
# exhaustive judge, none of which has a test of its own.
#
# libm differs between platforms, and the baseline is glibc's, so the root CMakeLists.txt enables
# this only on x86_64 Linux and in an optimized build (UNIVERSAL_BUILD_BENCHMARK_MATHLIB_CHECK).
add_executable(mathlib_width_check ../width.cpp ../class_narrow.cpp)
target_compile_definitions(mathlib_width_check PRIVATE MATHLIB_WIDTH_NARROW_ONLY)
set_target_properties(mathlib_width_check PROPERTIES FOLDER "Benchmarks/Accuracy/mathlib")
add_test(NAME mathlib_width_check
         COMMAND ${CMAKE_COMMAND}
                 -DEXE=$<TARGET_FILE:mathlib_width_check>
                 -DBASELINE_CSV=${CMAKE_CURRENT_SOURCE_DIR}/../baseline.csv
                 -DBASELINE_TABLE=${CMAKE_CURRENT_SOURCE_DIR}/../table4.md
                 -DWORKDIR=${CMAKE_CURRENT_BINARY_DIR}
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/check_baseline.cmake)

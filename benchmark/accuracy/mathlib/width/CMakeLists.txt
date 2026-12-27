# width-class mathlib benchmark (#2277): sqrt, exp and log across number systems of equal width,
# in 15 classes from 4 to 256 bits. Built with the mathlib benchmark (UNIVERSAL_BUILD_BENCHMARK_MATHLIB),
# one translation unit per group of classes. A measurement tool, not a ctest; check/ holds the
# ctest that compares its narrow classes with the committed baseline (#2328).
file (GLOB SOURCES "./*.cpp")
compile_multifile_target("false" accuracy_mathlib_width "Benchmarks/Accuracy/mathlib" ${SOURCES})
# the build flags header the parent directory generates
target_include_directories(accuracy_mathlib_width PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/../generated/$<CONFIG>")

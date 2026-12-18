file (GLOB FLOAT_SRCS "./float/*.cpp")
file (GLOB INTEGER_SRCS "./integer/*.cpp")
file (GLOB BEHAVIOR_SRCS "./behavior/*.cpp")

compile_all("true" "native_float" "Number Systems/native/floating-point/IEEE-754" "${FLOAT_SRCS}")
compile_all("true" "native_int" "Number Systems/native/integer/integer" "${INTEGER_SRCS}")
compile_all("true" "native_behavior" "Number Systems/native/behavior" "${BEHAVIOR_SRCS}")

# stdfloat.cpp shows the C++23 <stdfloat> types: raise that one target to C++23 when the compiler
# offers it. Elsewhere it builds at the tree's C++20 and reports a SKIP.
if (TARGET native_float_stdfloat AND "cxx_std_23" IN_LIST CMAKE_CXX_COMPILE_FEATURES)
    set_target_properties(native_float_stdfloat PROPERTIES CXX_STANDARD 23 CXX_STANDARD_REQUIRED ON)
endif()

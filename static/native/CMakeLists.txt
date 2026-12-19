file (GLOB FLOAT_SRCS "./float/*.cpp")
file (GLOB INTEGER_SRCS "./integer/*.cpp")
file (GLOB BEHAVIOR_SRCS "./behavior/*.cpp")

compile_all("true" "native_float" "Number Systems/native/floating-point/IEEE-754" "${FLOAT_SRCS}")
compile_all("true" "native_int" "Number Systems/native/integer/integer" "${INTEGER_SRCS}")
compile_all("true" "native_behavior" "Number Systems/native/behavior" "${BEHAVIOR_SRCS}")

# stdfloat.cpp shows the C++23 <stdfloat> types, and stdfloat_conversion.cpp the Universal types
# constructed from and converted to them (#2266): raise those targets to C++23 when the compiler
# offers it. Elsewhere they build at the tree's C++20 and report a SKIP.
if ("cxx_std_23" IN_LIST CMAKE_CXX_COMPILE_FEATURES)
    foreach (stdfloat_target native_float_stdfloat native_float_stdfloat_conversion)
        if (TARGET ${stdfloat_target})
            set_target_properties(${stdfloat_target} PROPERTIES CXX_STANDARD 23 CXX_STANDARD_REQUIRED ON)
        endif()
    endforeach()
endif()

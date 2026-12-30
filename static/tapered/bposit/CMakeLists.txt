file (GLOB API_SRC "./api/*.cpp")
file (GLOB CONVERSION_SRC "./conversion/*.cpp")
file (GLOB LOGIC_SRC "./logic/*.cpp")
file (GLOB ARITHMETIC_SRC "./arithmetic/*.cpp")
file (GLOB MATH_SRC "./math/*.cpp")

compile_all("true" "bpst" "Number Systems/static/floating-point/tapered/bposit/api" "${API_SRC}")
compile_all("true" "bpst" "Number Systems/static/floating-point/tapered/bposit/conversion" "${CONVERSION_SRC}")
compile_all("true" "bpst" "Number Systems/static/floating-point/tapered/bposit/logic" "${LOGIC_SRC}")
compile_all("true" "bpst" "Number Systems/static/floating-point/tapered/bposit/arithmetic" "${ARITHMETIC_SRC}")
# fdp.cpp runs its quire test on a pthread with a 1 MB stack (#2360): glibc before 2.34 needs the library
find_package(Threads REQUIRED)
target_link_libraries(bpst_fdp Threads::Threads)
compile_all("true" "bpst" "Number Systems/static/floating-point/tapered/bposit/math" "${MATH_SRC}")

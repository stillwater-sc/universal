file (GLOB API_SRC "./api/*.cpp")
file (GLOB CONVERSION_SRC "./conversion/*.cpp")
file (GLOB LOGIC_SRC "./logic/*.cpp")
file (GLOB ARITHMETIC_SRC "./arithmetic/*.cpp")

compile_all("true" "bpxl" "Number Systems/static/floating-point/tapered/bpoxel/api" "${API_SRC}")
compile_all("true" "bpxl" "Number Systems/static/floating-point/tapered/bpoxel/conversion" "${CONVERSION_SRC}")
compile_all("true" "bpxl" "Number Systems/static/floating-point/tapered/bpoxel/logic" "${LOGIC_SRC}")
compile_all("true" "bpxl" "Number Systems/static/floating-point/tapered/bpoxel/arithmetic" "${ARITHMETIC_SRC}")

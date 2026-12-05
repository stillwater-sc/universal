# CMake toolchain file for ARM 64-bit (AArch64) cross-compilation
# Uses aarch64-linux-gnu GCC cross-compiler and QEMU user-mode emulation
#
# Usage:
#   cmake -DCMAKE_TOOLCHAIN_FILE=cmake/toolchains/aarch64-linux-gnu.cmake ..
#
# Prerequisites (Ubuntu/Debian):
#   sudo apt-get install g++-aarch64-linux-gnu qemu-user
#   (Ubuntu 26.04 / QEMU 9.1 and later: qemu-user ships static emulators named
#   qemu-aarch64; older releases install qemu-user-static, which names it
#   qemu-aarch64-static. Either is found.)

set(CMAKE_SYSTEM_NAME Linux)
set(CMAKE_SYSTEM_PROCESSOR aarch64)

set(CMAKE_C_COMPILER aarch64-linux-gnu-gcc)
set(CMAKE_CXX_COMPILER aarch64-linux-gnu-g++)

# Search paths for cross-compiled libraries
set(CMAKE_FIND_ROOT_PATH /usr/aarch64-linux-gnu)
set(CMAKE_FIND_ROOT_PATH_MODE_PROGRAM NEVER)
set(CMAKE_FIND_ROOT_PATH_MODE_LIBRARY ONLY)
set(CMAKE_FIND_ROOT_PATH_MODE_INCLUDE ONLY)

# QEMU user-mode emulation for running cross-compiled test binaries, with -L
# pointing at the sysroot for the dynamic linker and libraries. NAMES is
# required: without it find_program reads the second name as a search path.
find_program(QEMU_AARCH64 NAMES qemu-aarch64-static qemu-aarch64)
if(QEMU_AARCH64)
  set(CMAKE_CROSSCOMPILING_EMULATOR "${QEMU_AARCH64};-L;/usr/aarch64-linux-gnu")
else()
  message(WARNING "qemu-aarch64-static / qemu-aarch64 not found: cross-compiled tests cannot run")
endif()

# CMake toolchain file for IBM POWER 64-bit little-endian cross-compilation
# Uses powerpc64le-linux-gnu GCC cross-compiler and QEMU user-mode emulation
#
# Usage:
#   cmake -DCMAKE_TOOLCHAIN_FILE=cmake/toolchains/ppc64le-linux-gnu.cmake ..
#
# Prerequisites (Ubuntu/Debian):
#   sudo apt-get install g++-powerpc64le-linux-gnu qemu-user
#   (Ubuntu 26.04 / QEMU 9.1 and later: qemu-user ships static emulators named
#   qemu-ppc64le; older releases install qemu-user-static, which names it
#   qemu-ppc64le-static. Either is found.)
#
# Known QEMU bug (#2161): QEMU 7.2 and later emulate the POWER9 instruction xststdcsp
# wrongly, so a float subnormal tests as NaN, infinity and zero at once. A POWER9 build
# (GCC 15's default on Ubuntu 26.04) and Ubuntu 26.04's own glibc, which targets POWER9,
# both use it, and float-subnormal tests fail under emulation although the code is
# right. Build and test with a POWER8 toolchain and sysroot (Ubuntu 24.04), as CI does,
# or run on POWER9 hardware.

set(CMAKE_SYSTEM_NAME Linux)
set(CMAKE_SYSTEM_PROCESSOR ppc64le)

set(CMAKE_C_COMPILER powerpc64le-linux-gnu-gcc)
set(CMAKE_CXX_COMPILER powerpc64le-linux-gnu-g++)

# Search paths for cross-compiled libraries
set(CMAKE_FIND_ROOT_PATH /usr/powerpc64le-linux-gnu)
set(CMAKE_FIND_ROOT_PATH_MODE_PROGRAM NEVER)
set(CMAKE_FIND_ROOT_PATH_MODE_LIBRARY ONLY)
set(CMAKE_FIND_ROOT_PATH_MODE_INCLUDE ONLY)

# QEMU user-mode emulation for running cross-compiled test binaries, with -L
# pointing at the sysroot for the dynamic linker and libraries. NAMES is
# required: without it find_program reads the second name as a search path.
find_program(QEMU_PPC64LE NAMES qemu-ppc64le-static qemu-ppc64le)
if(QEMU_PPC64LE)
  set(CMAKE_CROSSCOMPILING_EMULATOR "${QEMU_PPC64LE};-L;/usr/powerpc64le-linux-gnu")
else()
  message(WARNING "qemu-ppc64le-static / qemu-ppc64le not found: cross-compiled tests cannot run")
endif()

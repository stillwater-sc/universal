# Cross-compilation on Ubuntu

Setting up a cross-compilation environment for ARM and PowerPC on an x86 Ubuntu system is typically done by installing pre-built cross-compiler toolchains from the Ubuntu repositories. This is the recommended approach for standard Linux targets.

-----

## Installing Cross-Compilers for ARM and PowerPC

You can install the necessary GCC cross-compilers and their associated binary utilities (binutils) directly using the `apt` package manager.

### 1. Update Package List

First, ensure your package list is up-to-date:

```bash
sudo apt update
```

### 2. Install ARM Cross-Compilers

For **ARM** (32-bit and 64-bit Linux targets), you'll install the following packages:

| Architecture | Target Triple | Compiler Package | Command |
| :--- | :--- | :--- | :--- |
| **ARM 32-bit (Hard-Float)** | `arm-linux-gnueabihf` | `gcc-arm-linux-gnueabihf` | `sudo apt install gcc-arm-linux-gnueabihf` |
| **ARM 64-bit (AArch64)** | `aarch64-linux-gnu` | `gcc-aarch64-linux-gnu` | `sudo apt install gcc-aarch64-linux-gnu` |

You can install both with one command:

```bash
sudo apt install gcc-arm-linux-gnueabihf gcc-aarch64-linux-gnu
```

### 3. Install PowerPC Cross-Compilers

For **PowerPC** (32-bit and 64-bit Linux targets):

| Architecture | Target Triple | Compiler Package | Command |
| :--- | :--- | :--- | :--- |
| **PowerPC 32-bit** | `powerpc-linux-gnu` | `gcc-powerpc-linux-gnu` | `sudo apt install gcc-powerpc-linux-gnu` |
| **PowerPC 64-bit (Little-Endian)**| `powerpc64le-linux-gnu` | `gcc-powerpc64le-linux-gnu`| `sudo apt install gcc-powerpc64le-linux-gnu`|

Install them using:

```bash
sudo apt install gcc-powerpc-linux-gnu gcc-powerpc64le-linux-gnu
```

-----

## Using the Cross-Compilers

Once installed, the cross-compilers and tools will have a **prefix** corresponding to their target triple. You'll use these specific compiler names instead of the default `gcc` or `g++`.

### Compiling a Simple C File

For a source file named `hello.c`:

| Target Architecture | Compiler Command |
| :--- | :--- |
| **ARM 32-bit** | `arm-linux-gnueabihf-gcc hello.c -o hello_arm32` |
| **ARM 64-bit** | `aarch64-linux-gnu-gcc hello.c -o hello_arm64` |
| **PowerPC 32-bit**| `powerpc-linux-gnu-gcc hello.c -o hello_ppc32` |
| **PowerPC 64-bit**| `powerpc64le-linux-gnu-gcc hello.c -o hello_ppc64` |

You can verify the output file type using the `file` command:

```bash
file hello_arm64
# Expected output: ...ELF 64-bit LSB executable, **ARM aarch64**, version 1 (SYSV)...
```

### Compiling Universal (Cross-Platform Library)

When compiling a project like your **Universal** library, you'll need to pass the appropriate compiler and configuration options to its build system (e.g., Make, CMake, Autotools).

#### **Autotools (`./configure` and `make`)**

Set the cross-compiler for C, C++, and specify the host architecture using the `--host` flag:

```bash
# Example for ARM 64-bit
export CC=aarch64-linux-gnu-gcc
export CXX=aarch64-linux-gnu-g++
./configure --host=aarch64-linux-gnu
make
```

#### **CMake**

The recommended way for CMake is to use a **Toolchain File**. This file, often named `Toolchain-<ARCH>.cmake`, tells CMake about the compilers and system roots for the target.

**Example `Toolchain-arm64.cmake`:**

```cmake
set(CMAKE_SYSTEM_NAME Linux)
set(CMAKE_SYSTEM_PROCESSOR aarch64)

# Specify the cross compilers
set(CMAKE_C_COMPILER aarch64-linux-gnu-gcc)
set(CMAKE_CXX_COMPILER aarch64-linux-gnu-g++)

# Specify the sysroot (where target headers/libraries are)
# On Ubuntu, this is often the default path for the installed toolchain
# set(CMAKE_FIND_ROOT_PATH /usr/aarch64-linux-gnu) 
# set(CMAKE_FIND_ROOT_PATH_MODE_PROGRAM NEVER)
# set(CMAKE_FIND_ROOT_PATH_MODE_LIBRARY ONLY)
# set(CMAKE_FIND_ROOT_PATH_MODE_INCLUDE ONLY)
```

Then, configure your build:

```bash
mkdir build_arm64
cd build_arm64
cmake -DCMAKE_TOOLCHAIN_FILE=../Toolchain-arm64.cmake ..
make
```

## The cross-compilation jobs in CI

The RISC-V 64, POWER 64 LE and MinGW-w64 jobs in `.github/workflows/cmake.yml` build with the toolchain files in `cmake/toolchains/` and run the tests under QEMU user mode or Wine. They run inside prebuilt images that already contain the toolchains, so a job makes no `apt` calls. Installing the toolchains from the Ubuntu mirrors on every run used to be the most common reason these jobs failed: a slow mirror ran out the install's time limit before anything was built (#1817).

| Job | Image | Toolchain packages |
|-----|-------|--------------------|
| Linux RISC-V 64 (GCC cross) | `ghcr.io/stillwater-sc/universal-ci-cross:riscv64-<n>` | `g++-riscv64-linux-gnu`, `qemu-user` |
| Linux POWER 64 LE (GCC cross) | `ghcr.io/stillwater-sc/universal-ci-cross:ppc64le-<n>` | `g++-powerpc64le-linux-gnu`, `qemu-user-static` |
| Windows x64 (MinGW GCC cross) | `ghcr.io/stillwater-sc/universal-ci-cross:mingw-<n>` | `g++-mingw-w64-x86-64`, `wine`, `wine64` |

The RISC-V and MinGW images are Ubuntu 26.04, the same release as the `ubuntu-latest` runners. All three images also carry `git`, `ccache`, `cmake`, `make`, `zstd` and `gh`, which the job's steps need. On 26.04 the RISC-V image's QEMU comes from `qemu-user`: since QEMU 9.1 it ships the emulators statically linked under their plain names (`qemu-riscv64`), and `qemu-user-static` no longer exists. The toolchain files find either name, so they also work on older hosts that install `qemu-user-static`. The MinGW job's runner stays on `ubuntu-24.04`: on an `ubuntu-26.04` runner Wine could not start inside the container (`wine: socket : Function not implemented`).

The POWER image stays on Ubuntu 24.04 because of a QEMU bug (#2161, #2165). QEMU 7.2 and later emulate POWER9's `xststdcsp` (VSX Scalar Test Data Class Single-Precision) wrongly: a float subnormal matches every class the instruction tests, so `isinf(2^-133)` is true and glibc's `ldexpf` of it returns the wrong value. Both releases' cross compilers default to `-mcpu=power9`; what differs is whether the instruction appears. Ubuntu 26.04's GCC 15 emits it for float classification (`std::isinf(float)`), and its glibc's `libm` uses it 134 times, so no compiler flag avoids it, and ten CI_LITE tests fail on their float-subnormal paths under emulation. Ubuntu 24.04's GCC 13 does not use it for float classification (it still emits it for an explicit `scalar_test_data_class` builtin, which Universal does not call), and glibc 2.39's `libm` contains none, so the same code runs correctly under QEMU there. Universal and GCC 15 are right: GCC 15's IEEE binary128 `long double` is not the cause. The stage moves to the base release once the QEMU in Ubuntu's `qemu-user` carries a fix; until then, build and test with Ubuntu 24.04's toolchain and sysroot, as CI does, or run on POWER9 hardware.

**Where they come from.** `docker/ci-cross/Dockerfile` has one stage per target. The `CI images` workflow (`.github/workflows/ci-images.yml`) builds them and pushes them to GHCR:

- every Monday, on main, so security fixes and point releases still arrive;
- on any push that changes the Dockerfile or the workflow;
- by hand, with `workflow_dispatch`.

**Changing an image:**

1. Edit `docker/ci-cross/Dockerfile`.
2. Bump the number `<n>` in that target's `container:` tag in `cmake.yml`.

The image workflow reads its tags from `cmake.yml`, so the two cannot drift apart. A branch never overwrites a tag that main uses. If the Dockerfile changed and the number did not, the image workflow fails and asks for the bump. A branch also cannot take over a tag that another branch published: each image records its branch in a label.

Pushing the branch starts the `CI images` run that publishes the image. The CMake workflow does not wait for it. A cross job that starts before the new tag exists fails at container setup, before any step runs; re-run it once `CI images` has finished. Marking a draft pull request ready after its push has been built avoids this.

A pull request from a fork cannot publish images. If it changes the Dockerfile, a maintainer has to push the branch to this repository first.

**Reproducing a CI failure locally:**

```bash
# use the tag cmake.yml names for the job, e.g. universal-ci-cross:ppc64le-4
docker run --rm -it -v "$PWD":/src -w /src ghcr.io/stillwater-sc/universal-ci-cross:ppc64le-4 bash
# inside the container
cmake -B build -DUNIVERSAL_BUILD_CI_LITE=ON -DCMAKE_TOOLCHAIN_FILE=cmake/toolchains/ppc64le-linux-gnu.cmake
cmake --build build -j4 && cd build && ctest -j4 --output-on-failure
```

For the MinGW image, run `wineboot --init && wineserver -w && wineserver -p && wineboot` before a parallel `ctest`. Otherwise the first tests race to start Wine and can fail with `chdir to /tmp/wine-...` (#1838).

You can also build the image yourself with `docker build --target ppc64le -t universal-ci-cross:ppc64le docker/ci-cross`.

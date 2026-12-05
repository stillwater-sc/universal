# Universal Numbers Library -- toolchain images for the cross-compilation CI jobs (#1817).
#
# The RISC-V, POWER and MinGW jobs in .github/workflows/cmake.yml used to install their
# toolchains from the Ubuntu mirrors on every run, and a slow mirror failed the job before
# anything was built. These images carry the toolchains preinstalled, so the jobs make no
# apt calls at all. .github/workflows/ci-images.yml rebuilds them weekly and on a change to
# this file, and pushes them to ghcr.io/stillwater-sc/universal-ci-cross:<target>-<version>.
#
# One stage per target:
#   docker build --target ppc64le -t universal-ci-cross:ppc64le docker/ci-cross
#
# The toolchain packages are the ones the jobs installed before, with apt's default
# recommends. The stages build on Ubuntu 26.04, except POWER (see its stage). On 26.04
# the QEMU emulators come from qemu-user: since QEMU 9.1 it ships them statically
# linked as qemu-<arch> (no -static names), and qemu-user-static is gone. The
# toolchain files in cmake/toolchains find either name.

# -- base: what every CI job step needs inside the container -----------------
# git: actions/checkout makes a real clone (CMake embeds the commit hash)
# ccache: found on PATH, so ccache-action does not apt-install it
# zstd: the cache actions compress with it; without it they fall back to gzip and miss
# gh: tools/scripts/ci-drop-ccache-generation.sh calls the GitHub API
FROM ubuntu:26.04 AS base
LABEL org.opencontainers.image.source="https://github.com/stillwater-sc/universal"
LABEL org.opencontainers.image.description="Universal cross-compilation CI toolchains"
ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get -o Acquire::Retries=5 update \
 && apt-get -o Acquire::Retries=5 install -y --no-install-recommends \
        ca-certificates ccache cmake gh git make zstd \
 && rm -rf /var/lib/apt/lists/*

# -- base-24.04: the same packages on Ubuntu 24.04, for the POWER stage -------
FROM ubuntu:24.04 AS base-24.04
LABEL org.opencontainers.image.source="https://github.com/stillwater-sc/universal"
LABEL org.opencontainers.image.description="Universal cross-compilation CI toolchains"
ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get -o Acquire::Retries=5 update \
 && apt-get -o Acquire::Retries=5 install -y --no-install-recommends \
        ca-certificates ccache cmake gh git make zstd \
 && rm -rf /var/lib/apt/lists/*

# -- RISC-V 64: GCC cross + QEMU user mode -----------------------------------
FROM base AS riscv64
ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get -o Acquire::Retries=5 update \
 && apt-get -o Acquire::Retries=5 install -y g++-riscv64-linux-gnu qemu-user \
 && rm -rf /var/lib/apt/lists/*
# the sysroot for the dynamic linker and libraries, for QEMU invoked without -L
ENV QEMU_LD_PREFIX=/usr/riscv64-linux-gnu

# -- POWER 64 LE: GCC cross + QEMU user mode ---------------------------------
# Stays on Ubuntu 24.04 (GCC 13, qemu-user-static 8.2). Ubuntu 26.04's
# powerpc64le-linux-gnu GCC 15 makes long double IEEE binary128 instead of IBM
# double-double, and ten CI_LITE tests fail with it (float subnormal and long double
# limb paths). The same failures occur under QEMU 8.2 and 10.2, so they come from
# the toolchain, not the emulator. Move this stage to base once they are fixed.
FROM base-24.04 AS ppc64le
ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get -o Acquire::Retries=5 update \
 && apt-get -o Acquire::Retries=5 install -y g++-powerpc64le-linux-gnu qemu-user-static \
 && rm -rf /var/lib/apt/lists/*
ENV QEMU_LD_PREFIX=/usr/powerpc64le-linux-gnu

# -- Windows x64: MinGW-w64 GCC cross + Wine ---------------------------------
FROM base AS mingw
ARG DEBIAN_FRONTEND=noninteractive
RUN dpkg --add-architecture i386 \
 && apt-get -o Acquire::Retries=5 update \
 && apt-get -o Acquire::Retries=5 install -y g++-mingw-w64-x86-64 wine wine64 \
 && rm -rf /var/lib/apt/lists/* \
 && ln -s /usr/lib/x86_64-linux-gnu/wine/wineserver /usr/local/bin/wineserver
# Ubuntu 26.04's Wine (10.0) installs wineserver only under /usr/lib, not on PATH, and
# cmake.yml's "Start Wine" step runs it by name.
# No Wine prefix is made here: wineboot copies its DLLs into the prefix (1.3 GB, more than
# a quarter of the image), and making it once per job at the first test costs less than
# pulling it. Wine makes the prefix under HOME, as it did on the runner.

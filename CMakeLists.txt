cmake_minimum_required(VERSION 4.0)
project(SelfCovering LANGUAGES CXX)

# Intended Ubuntu/WSL project directory: /home/dmin/CLionProjects/SelfCovering.
# Source paths are relative to this file, so the project can be moved.
# CACHE allows a profile or -Dcapd_DIR=... to override your CAPD location.
set(capd_DIR "/usr/local/bin" CACHE PATH
    "Directory containing capd-config.cmake")

find_package(capd CONFIG REQUIRED)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_executable(SelfCovering
    #[[hastings_powell_covering_cones.cpp]]
	hp2.cpp
)

# The imported target supplies the CAPD includes, interval backend, and library.
target_link_libraries(SelfCovering PRIVATE capd::capd)

# Use your Ubuntu/WSL GNU or Clang toolchain.
# -frounding-math: respect changes of floating-point rounding direction.
# -ffp-contract=off: do not fuse operations behind the interval code.
# -fno-fast-math: disable unsafe algebraic floating-point transformations.
target_compile_options(SelfCovering PRIVATE
    -O3
    -frounding-math
    -ffp-contract=off
    -fno-fast-math
)

cmake_minimum_required(VERSION 4.0)
project(SelfCovering LANGUAGES CXX)

set(capd_DIR "/usr/local/bin" CACHE PATH
    "Directory containing capd-config.cmake")

find_package(capd CONFIG REQUIRED)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_executable(SelfCovering
  main.cpp hSet.cpp
)

target_link_libraries(SelfCovering PRIVATE capd::capd)
target_link_libraries(SelfCovering PRIVATE mpfr gmp)

target_compile_options(SelfCovering PRIVATE
        -frounding-math
        -ffp-contract=off
        -fno-fast-math

        -g
        -O3
        #[[-fsanitize=address,undefined
        -fno-omit-frame-pointer]]
)
#[[
target_link_options(SelfCovering PRIVATE
        -fsanitize=address,undefined
)]]

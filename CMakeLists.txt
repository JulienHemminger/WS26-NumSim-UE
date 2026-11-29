cmake_minimum_required(VERSION 3.8)
project(numsim_root)

enable_testing()

option(NUMSIM_FAST_MATH "Enable aggressive floating-point optimizations (-Ofast)" ON)

# Use optimized release settings by default for single-config generators.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Explicitly request speed optimizations in Release builds.
if(NUMSIM_FAST_MATH)
  add_compile_options($<$<CONFIG:Release>:-Ofast>)
else()
  add_compile_options($<$<CONFIG:Release>:-O3>)
endif()

add_subdirectory(src)
add_subdirectory(test)
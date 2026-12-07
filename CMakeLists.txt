cmake_minimum_required(VERSION 3.20)
project(FluidEngine LANGUAGES CXX)

option(SPH_USE_OPENMP "Parallelize the solver with OpenMP" ON)
option(SPH_BUILD_TESTS "Build the core test suite" ON)
option(SPH_BUILD_GODOT "Build the Godot GDExtension (renderer front-end)" ON)
option(SPH_NATIVE "Optimize for this machine's CPU (-march=native); turn on for HPC builds on the compute node" OFF)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)  # IntelliSense via compile_commands.json

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

if(SPH_BUILD_TESTS)
  enable_testing()
endif()

add_subdirectory(core)

if(SPH_BUILD_GODOT)
  add_subdirectory(extension)
endif()

# Godot GDExtension: the C++ SPH core as a Godot node (FluidSim).
#
# godot-cpp (Godot's C++ bindings) is NOT stored in this repo. CMake looks for it in:
#   1. -DGODOT_CPP_DIR=...  or the GODOT_CPP_DIR environment variable (set in .vscode/settings.json)
#   2. otherwise it downloads tag godot-4.3-stable into the build folder.
# The branch must match the Godot version (4.3).

set(GODOT_CPP_DIR "$ENV{GODOT_CPP_DIR}" CACHE PATH "Local godot-cpp checkout (tag godot-4.3-stable)")

if(GODOT_CPP_DIR AND EXISTS "${GODOT_CPP_DIR}/CMakeLists.txt")
  message(STATUS "godot-cpp: using ${GODOT_CPP_DIR}")
  add_subdirectory("${GODOT_CPP_DIR}" "${CMAKE_BINARY_DIR}/godot-cpp" EXCLUDE_FROM_ALL)
else()
  message(STATUS "godot-cpp: GODOT_CPP_DIR not set, downloading godot-4.3-stable")
  include(FetchContent)
  FetchContent_Declare(godot-cpp
    GIT_REPOSITORY https://github.com/godotengine/godot-cpp.git
    GIT_TAG godot-4.3-stable
    GIT_SHALLOW TRUE)
  FetchContent_GetProperties(godot-cpp)
  if(NOT godot-cpp_POPULATED)
    FetchContent_Populate(godot-cpp)
    add_subdirectory(${godot-cpp_SOURCE_DIR} ${godot-cpp_BINARY_DIR} EXCLUDE_FROM_ALL)
  endif()
endif()

add_library(fluid_engine SHARED
  src/register_types.cpp
  src/fluid_sim.cpp
)
target_link_libraries(fluid_engine PRIVATE sph_core_obj godot::cpp)

if(MINGW)
  # Self-contained DLL: link libstdc++, libgcc, libgomp and winpthread statically
  # so Godot can load it without MSYS2 on the PATH.
  target_link_options(fluid_engine PRIVATE -static $<$<BOOL:${SPH_HAVE_OPENMP}>:-fopenmp>)
elseif(SPH_HAVE_OPENMP)
  target_link_libraries(fluid_engine PRIVATE OpenMP::OpenMP_CXX)
endif()

# Output straight into the Godot project (gitignored), named per .gdextension.
set_target_properties(fluid_engine PROPERTIES
  PREFIX ""
  OUTPUT_NAME "fluid_engine"
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/godot/bin"
  LIBRARY_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/godot/bin"
  RUNTIME_OUTPUT_DIRECTORY_DEBUG "${CMAKE_SOURCE_DIR}/godot/bin"
  RUNTIME_OUTPUT_DIRECTORY_RELEASE "${CMAKE_SOURCE_DIR}/godot/bin"
)

add_library(sph_core
  src/fluid_spec.cpp
  src/interaction.cpp
  src/io.cpp
  src/neighbors.cpp
  src/params.cpp
  src/solver.cpp
)
target_include_directories(sph_core PUBLIC include)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(sph_core PRIVATE -Wall -Wextra -Wpedantic)
  if(SPH_NATIVE)
    target_compile_options(sph_core PUBLIC -march=native)
  endif()
elseif(MSVC)
  target_compile_options(sph_core PRIVATE /W4 /permissive-)
endif()

if(SPH_USE_OPENMP)
  find_package(OpenMP)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(sph_core PUBLIC OpenMP::OpenMP_CXX)
  else()
    message(WARNING "OpenMP not found; building single-threaded")
  endif()
endif()

add_executable(sph_run apps/sph_run.cpp)
target_link_libraries(sph_run PRIVATE sph_core)

if(SPH_BUILD_TESTS)
  add_executable(sph_tests tests/test_main.cpp)
  target_link_libraries(sph_tests PRIVATE sph_core)
  foreach(t
      kernel_poly6_normalized kernel_spiky_gradient kernel_viscosity_laplacian
      fluid_spec_matches_godot lattice_fill_whole_particles rest_density_calibrated
      viscosity_matches_formula hydrostatic_pressure
      neighbors_match_bruteforce isolated_particle_density
      density_uses_per_particle_mass velocity_clamped_by_magnitude
      interaction_queue_coalesces_updates attract_pulls_toward_target params_roundtrip
      default_scene_stable deterministic_across_threads)
    add_test(NAME ${t} COMMAND sph_tests ${t})
  endforeach()
endif()

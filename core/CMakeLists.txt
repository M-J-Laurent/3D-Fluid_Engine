# The solver is compiled once, as an object library, and then used both by
# the static library (CLI, tests, HPC) and by the Godot extension DLL.
add_library(sph_core_obj OBJECT
  src/accuracy.cpp
  src/bodies.cpp
  src/calibration.cpp
  src/fluid_spec.cpp
  src/interaction.cpp
  src/io.cpp
  src/mesh.cpp
  src/neighbors.cpp
  src/params.cpp
  src/probes.cpp
  src/runtime.cpp
  src/spatial_hash.cpp
  src/solver.cpp
  src/thrusters.cpp
  src/vehicle.cpp
  src/water.cpp
)
target_include_directories(sph_core_obj PUBLIC include)
set_target_properties(sph_core_obj PROPERTIES POSITION_INDEPENDENT_CODE ON)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(sph_core_obj PRIVATE -Wall -Wextra -Wpedantic)
  if(SPH_NATIVE)
    target_compile_options(sph_core_obj PUBLIC -march=native)
  endif()
elseif(MSVC)
  target_compile_options(sph_core_obj PRIVATE /W4 /permissive-)
endif()

set(SPH_HAVE_OPENMP OFF)
if(SPH_USE_OPENMP)
  find_package(OpenMP)
  if(OpenMP_CXX_FOUND)
    set(SPH_HAVE_OPENMP ON)
    target_compile_options(sph_core_obj PUBLIC ${OpenMP_CXX_FLAGS})
  else()
    message(WARNING "OpenMP not found; building single-threaded")
  endif()
endif()
set(SPH_HAVE_OPENMP ${SPH_HAVE_OPENMP} PARENT_SCOPE)

add_library(sph_core STATIC $<TARGET_OBJECTS:sph_core_obj>)
target_link_libraries(sph_core PUBLIC sph_core_obj)
if(SPH_HAVE_OPENMP)
  target_link_libraries(sph_core PUBLIC OpenMP::OpenMP_CXX)
endif()

add_executable(sph_run apps/sph_run.cpp)
target_link_libraries(sph_run PRIVATE sph_core)

add_executable(sph_study apps/sph_study.cpp)
target_link_libraries(sph_study PRIVATE sph_core)

add_executable(sph_vehicle apps/sph_vehicle.cpp)
target_link_libraries(sph_vehicle PRIVATE sph_core)

add_executable(sph_replay apps/sph_replay.cpp)
target_link_libraries(sph_replay PRIVATE sph_core)

if(SPH_BUILD_TESTS)
  add_executable(sph_tests tests/test_main.cpp)
  target_link_libraries(sph_tests PRIVATE sph_core)
  target_compile_definitions(sph_tests PRIVATE SPH_SOURCE_DIR="${CMAKE_SOURCE_DIR}")  # tests that load configs/
  foreach(t
      kernel_poly6_normalized kernel_spiky_gradient kernel_viscosity_laplacian
      fluid_spec_matches_godot accuracy_dial_continuous accuracy_auto_knobs accuracy_budget_balanced
      integrators_agree_and_converge surface_tension_laplace wall_backstop_idle integrator_orders time_error_measurement planner_meets_goals
      periodic_translation_invariance periodic_still_water periodic_channel_flow contact_angle_droplet taylor_green_dissipation
      thruster_momentum_exact thruster_bollard_momentum_theory thruster_drives_free_body propeller_curve_parsing propeller_open_water vehicle_propeller_rpm sph_vehicle_rpm_reaches_disk water_presets stratified_still_water neutral_buoyancy_at_interface
      body_guard_contract body_guard_idle_at_rest body_rests_on_floor bodies_stack
      prescribed_oscillation wave_flume_linear_theory wave_absorber
      variable_h_neighbors split_merge_conservation
      lattice_fill_whole_particles rest_density_calibrated
      viscosity_matches_formula hydrostatic_pressure
      neighbors_match_bruteforce spatial_hash_unbounded_and_collisions spatial_hash_aabb_query
      particle_sort_keeps_identity isolated_particle_density
      density_uses_per_particle_mass velocity_clamped_by_magnitude
      interaction_queue_coalesces_updates attract_pulls_toward_target params_roundtrip
      probe_spec_roundtrip running_stat point_probe_interpolation probe_sampling_rate_and_reference
      default_scene_stable deterministic_across_threads)
    add_test(NAME ${t} COMMAND sph_tests ${t})
  endforeach()
endif()

#pragma once
// All tunables of the simulation. Defaults reproduce Fluid3D.gd exactly.
// Field names intentionally match the GDScript names (typos included) so a
// value can be carried between the two engines without translation.

#include <cstdint>
#include <string>

#include "sph/vec3.hpp"

namespace sph {

enum class SubstepMode { PERFORMANCE, QUALITY };

struct SimParams {
    // --- Particle resolution (Fluid3D "inaccuracy" derivation, see FluidSpec) ---
    int order_of_inacuracy = 27;
    real smoothing_rad_mult = 4;

    // --- Domain: box of size boundary_dim centred on boundary_pos. No ceiling. ---
    Vec3 boundary_dim{4.6, 1.8, 4.6};
    Vec3 boundary_pos{0, 0.1, 0};
    // Fluid3D: volume:int = (l*w*h)/6 -- fraction of the box worth of particles.
    real fill_volume_divisor = 6;

    // --- Fluid model ---
    real dampMultiplier = 0.9;      // wall restitution
    real target_density = 11;
    real pressureMultiplier = 450;
    real viscocityStrength = 0.1;
    real xsph_epsilon = 0.3;
    real particle_mass = 1.0;       // initial per-particle mass (masses[] is per particle)
    real gravConstant = 9.81;

    // --- Time stepping (RealtimeDriver / CFL) ---
    int physics_hz = 60;
    SubstepMode substep_mode = SubstepMode::PERFORMANCE;
    real velocity_limit = 10.0;
    real cfl_safety = 0.4;
    int max_substeps = 32;
    real min_fps = 30.0;                  // QUALITY mode
    real quality_budget_fraction = 0.8;   // QUALITY mode

    // --- Interaction (attract / repulse field) ---
    real interact_force = 80;          // Fluid3D interactData[4]
    real interact_radius_mult = 1.5;   // Fluid3D interactData[5]

    // --- Misc ---
    uint64_t seed = 1;
    bool debug = false;
};

// Sets one field by its GDScript-style name from a string value.
// Vec3 values are "x, y, z". Returns false if the key is unknown or the
// value fails to parse (message in *err).
bool set_param(SimParams& p, const std::string& key, const std::string& value, std::string* err);

// Loads "key = value" lines ('#' comments) into p. Returns false on error.
bool load_params_file(SimParams& p, const std::string& path, std::string* err);

// Human-readable dump of every parameter, in loadable "key = value" form.
std::string dump_params(const SimParams& p);

}  // namespace sph

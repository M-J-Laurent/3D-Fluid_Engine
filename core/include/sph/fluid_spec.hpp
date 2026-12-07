#pragma once
// Particle-resolution derivation, ported from the constant block at the top
// of Fluid3D.gd. Real water has ~3.34e28 molecules/m^3; `order_of_inacuracy`
// coarsens that so one SPH particle stands for 10^(order-18) "accurate parts".
// The particle radius comes from the volume per particle via the cube root,
// which preserves particles per cubic metre.

#include "sph/vec3.hpp"

namespace sph {

struct FluidSpec {
    real inacuracy_multiplier = 0;
    long long inacurate_molecules_per_CubicMeter = 0;  // particles per m^3, truncated (informational)
    real inacurate_CubicMeter_per_molecule = 0;          // V: m^3 of fluid per particle
    real particle_spacing = 0;                           // cbrt(V): lattice spacing giving exactly 1/V per m^3
    real inacurate_radius = 0;                           // radius of a sphere of volume V
    real smoothing_radius = 0;                           // = inacurate_radius * smoothing_rad_mult

    // resolution_scale multiplies spacing, radius and h (volume by scale^3).
    static FluidSpec water(int order_of_inacuracy, real smoothing_rad_mult, real resolution_scale = 1);
};

}  // namespace sph

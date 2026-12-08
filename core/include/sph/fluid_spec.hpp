#pragma once
// Particle-resolution derivation, ported from the constant block at the top
// of Fluid3D.gd. Real water has ~3.34e28 molecules/m^3; `order_of_inacuracy`
// coarsens that so one SPH particle stands for 10^(order-18) "accurate parts"
// (= 10^(order-27) * 0.02989 m^3 of water).
//
// order_of_inacuracy is THE accuracy dial ("how inaccurate vs real life").
// It is continuous: each +1 makes particles 10x bigger in volume
// (2.15x in spacing), each -1 makes them 10x smaller. 27 = 0.03 m^3 (31 cm),
// 25 = 6.7 cm, 22 = 3.1 cm, 31 = 300 m^3 (6.7 m) for lake-scale runs.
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

    static FluidSpec water(real order_of_inacuracy, real smoothing_rad_mult);
};

}  // namespace sph

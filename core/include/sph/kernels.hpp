#pragma once
// Normalized Müller et al. (2003) kernels. Same formulas as Fluid3D.gd.
//   Poly6            -> density (and XSPH weights)
//   Spiky gradient   -> pressure
//   Viscosity Laplacian -> viscosity

#include "sph/vec3.hpp"

namespace sph {

inline constexpr real PI = 3.14159265358979323846;

// Precomputed normalization constants for a fixed smoothing radius h.
struct KernelSet {
    real h = 1;
    real h2 = 1;
    real poly6_norm = 0;       //  315 / (64 pi h^9)
    real spiky_grad_norm = 0;  // -45 / (pi h^6)
    real visc_lap_norm = 0;    //  45 / (pi h^6)

    explicit KernelSet(real radius = 1) { set_radius(radius); }

    void set_radius(real radius) {
        h = radius;
        h2 = h * h;
        real h6 = h2 * h2 * h2;
        real h9 = h6 * h2 * h;
        poly6_norm = 315.0 / (64.0 * PI * h9);
        spiky_grad_norm = -45.0 / (PI * h6);
        visc_lap_norm = 45.0 / (PI * h6);
    }

    // Fluid3D._smoothing_function
    real poly6(real r) const {
        if (r >= h) return 0;
        real d = h2 - r * r;
        return poly6_norm * d * d * d;
    }

    // Fluid3D._smoothing_function_derivative (dW/dr of the spiky kernel; <= 0)
    real spiky_grad(real r) const {
        if (r >= h) return 0;
        real d = h - r;
        return spiky_grad_norm * d * d;
    }

    // Fluid3D.viscosity_smoothing_function
    real visc_laplacian(real r) const {
        if (r >= h) return 0;
        return visc_lap_norm * (h - r);
    }
};

}  // namespace sph

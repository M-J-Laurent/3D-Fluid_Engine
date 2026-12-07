#include "sph/fluid_spec.hpp"

#include <algorithm>
#include <cmath>

#include "sph/kernels.hpp"

namespace sph {

namespace {
// Constants exactly as written in Fluid3D.gd (same arithmetic, same results).
const real Water_grams_per_mole = 18.02;
const real grams_per_liter_Water = 1000.0;
const real mole_per_liter_Water = grams_per_liter_Water / Water_grams_per_mole;
const real CubicMeter_per_liter_Water = 0.001;
const real mole_per_CubicMeter_Water = mole_per_liter_Water / CubicMeter_per_liter_Water;
// Avogadro's number split into 6.02e5 * 1e18 to stay inside float range in GDScript.
const long long Avagadros_Number_accuratepart = static_cast<long long>(6.02 * std::pow(10.0, 5));
const real molecules_per_CubicMeter_accuratepart = mole_per_CubicMeter_Water * Avagadros_Number_accuratepart;
const real CubicCentimeter_per_molecule_accuratepart = 2.989 * std::pow(10.0, -5);
const real CubicMeter_per_centimeter = std::pow(10.0, -6);
const real CubicMeter_per_molecule_accuratepart = CubicMeter_per_centimeter * CubicCentimeter_per_molecule_accuratepart;

// Godot's snapped(): round to the nearest multiple of step.
real snapped(real v, real step) { return std::floor(v / step + 0.5) * step; }
}  // namespace

FluidSpec FluidSpec::water(int order_of_inacuracy, real smoothing_rad_mult, real resolution_scale) {
    FluidSpec s;
    s.inacuracy_multiplier =
        std::max(std::pow(10.0, 25 - 18), std::pow(10.0, std::min(order_of_inacuracy - 18, 18)));
    s.inacurate_molecules_per_CubicMeter =
        static_cast<long long>((1.0 / s.inacuracy_multiplier) * molecules_per_CubicMeter_accuratepart);
    s.inacurate_CubicMeter_per_molecule = s.inacuracy_multiplier * CubicMeter_per_molecule_accuratepart;
    s.inacurate_radius =
        snapped(std::cbrt(s.inacurate_CubicMeter_per_molecule * (3.0 / (4.0 * PI))), 0.0001);
    if (resolution_scale > 0 && resolution_scale != 1) {
        const real k3 = resolution_scale * resolution_scale * resolution_scale;
        s.inacurate_CubicMeter_per_molecule *= k3;
        s.inacurate_molecules_per_CubicMeter =
            static_cast<long long>(s.inacurate_molecules_per_CubicMeter / k3);
        s.inacurate_radius *= resolution_scale;
    }
    s.particle_spacing = std::cbrt(s.inacurate_CubicMeter_per_molecule);
    s.smoothing_radius = s.inacurate_radius * smoothing_rad_mult;
    return s;
}

}  // namespace sph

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
}  // namespace

FluidSpec FluidSpec::water(real order_of_inacuracy, real smoothing_rad_mult) {
    FluidSpec s;
    // Fluid3D.gd had max(10^7, ...) here, a hidden floor that made every order
    // below 25 identical. Removed so the dial can go finer for accuracy runs;
    // the upper cap (order 36) is kept.
    s.inacuracy_multiplier = std::pow(10.0, std::min(order_of_inacuracy - 18, real(18)));
    s.inacurate_molecules_per_CubicMeter =
        static_cast<long long>((1.0 / s.inacuracy_multiplier) * molecules_per_CubicMeter_accuratepart);
    s.inacurate_CubicMeter_per_molecule = s.inacuracy_multiplier * CubicMeter_per_molecule_accuratepart;
    // Not snapped to 0.1 mm (Fluid3D.gd did): snapping makes the continuous dial jump.
    s.inacurate_radius = std::cbrt(s.inacurate_CubicMeter_per_molecule * (3.0 / (4.0 * PI)));
    s.particle_spacing = std::cbrt(s.inacurate_CubicMeter_per_molecule);
    s.smoothing_radius = s.inacurate_radius * smoothing_rad_mult;
    return s;
}

}  // namespace sph

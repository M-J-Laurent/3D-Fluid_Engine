#pragma once
// Water property presets: rest density and dynamic viscosity of fresh water
// and seawater as functions of temperature and salinity, at atmospheric
// pressure.
//
// Data: tabulated values, SECONDARY SOURCE (The Engineering ToolBox: "Seawater -
// Properties" for S = 35 g/kg, "Water - Density..." and "Water - Dynamic and
// Kinematic Viscosity..." for fresh water; fetched 2026-12-10; rounded to 3-4
// digits, primary source not named there). Good to ~0.1% in density and ~1-3%
// in viscosity; replace with ITTC 7.5-02-01-03 / IAPWS values for calibrated
// (HPC) work.
//  - Temperature: linear interpolation in density, log-linear in viscosity
//    (viscosity is close to exponential in temperature), 0..30 C (clamped).
//  - Salinity: linear blend between fresh (0) and seawater (35 g/kg), 0..40
//    g/kg. Density is close to linear in salinity; viscosity approximately so.

namespace sph {

struct SimParams;

enum class WaterPreset { CUSTOM, FRESH, SEA };
const char* to_string(WaterPreset w);

struct WaterProperties {
    double density = 1000;    // kg/m^3
    double viscosity = 1e-3;  // Pa s (dynamic)
};

// Properties at temperature t [C] and salinity s [g/kg].
WaterProperties water_properties(double temperature_c, double salinity_g_per_kg);

// Sets target_density and dynamic_viscosity from params.water (FRESH: salinity
// 0; SEA: params.salinity) and params.water_temperature. CUSTOM leaves them.
void apply_water_preset(SimParams& p);

}  // namespace sph

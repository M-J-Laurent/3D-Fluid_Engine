#include "sph/water.hpp"

#include <algorithm>
#include <cmath>

#include "sph/params.hpp"

namespace sph {

namespace {

struct Row {
    double t, v;
};

// Fresh water density [kg/m^3] (Engineering ToolBox, 1 atm). 0.1 and 4 C are
// the tabulated rows nearest 0 and 5 C.
const Row kFreshDensity[] = {{0.1, 999.85}, {4, 999.97}, {10, 999.70}, {15, 999.10},
                             {20, 998.21},  {25, 997.05}, {30, 995.65}};
// Fresh water dynamic viscosity [Pa s] (Engineering ToolBox; 0.01 C row for 0 C).
const Row kFreshViscosity[] = {{0.01, 1.7914e-3}, {10, 1.3060e-3}, {20, 1.0016e-3}, {25, 0.8900e-3}, {30, 0.7972e-3}};
// Seawater, S = 35 g/kg (Engineering ToolBox).
const Row kSeaDensity[] = {{0, 1028}, {5, 1028}, {10, 1027}, {15, 1026}, {20, 1025}, {25, 1023}, {30, 1022}};
const Row kSeaViscosity[] = {{0, 1.89e-3},  {5, 1.61e-3},  {10, 1.41e-3}, {15, 1.22e-3},
                             {20, 1.09e-3}, {25, 0.97e-3}, {30, 0.87e-3}};

template <size_t N>
double interp(const Row (&r)[N], double t, bool log_linear) {
    if (t <= r[0].t) return r[0].v;
    if (t >= r[N - 1].t) return r[N - 1].v;
    size_t k = 1;
    while (r[k].t < t) ++k;
    const double u = (t - r[k - 1].t) / (r[k].t - r[k - 1].t);
    if (log_linear) return std::exp(std::log(r[k - 1].v) + u * (std::log(r[k].v) - std::log(r[k - 1].v)));
    return r[k - 1].v + u * (r[k].v - r[k - 1].v);
}

}  // namespace

const char* to_string(WaterPreset w) {
    switch (w) {
        case WaterPreset::CUSTOM: return "CUSTOM";
        case WaterPreset::FRESH: return "FRESH";
        case WaterPreset::SEA: return "SEA";
    }
    return "?";
}

WaterProperties water_properties(double temperature_c, double salinity) {
    const double t = std::clamp(temperature_c, 0.0, 30.0);
    const double f = std::clamp(salinity, 0.0, 40.0) / 35.0;  // 0 = fresh, 1 = standard seawater
    WaterProperties w;
    const double rf = interp(kFreshDensity, t, false), rs = interp(kSeaDensity, t, false);
    const double mf = interp(kFreshViscosity, t, true), ms = interp(kSeaViscosity, t, true);
    w.density = rf + f * (rs - rf);
    w.viscosity = mf + f * (ms - mf);
    return w;
}

void apply_water_preset(SimParams& p) {
    if (p.water == WaterPreset::CUSTOM) return;
    const WaterProperties w = water_properties(p.water_temperature, p.water == WaterPreset::FRESH ? 0.0 : p.salinity);
    p.target_density = w.density;
    p.dynamic_viscosity = w.viscosity;
}

}  // namespace sph

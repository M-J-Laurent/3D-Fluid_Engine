#include "sph/accuracy.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace sph {

namespace {

constexpr real kRealWaterSoundSpeed = 1480;  // [m/s] no point going stiffer than real water
constexpr real kMaxMachForWCSPH = 0.1;       // standard weakly-compressible limit (density error ~1%)
constexpr real kMaxCfl = 0.4;                // acoustic stability limit used so far
constexpr real kMinCfl = 0.05;
// Smallest Monaghan alpha that kept still water in the tank (measured 2026-12-07:
// 0.01 let particles escape, 0.05 did not).
constexpr real kStableArtificialViscosity = 0.05;

std::string fmt(const char* f, real v) {
    char b[96];
    std::snprintf(b, sizeof b, f, v);
    return b;
}

}  // namespace

const char* to_string(ErrorBasis b) {
    switch (b) {
        case ErrorBasis::THEORY: return "theory";
        case ErrorBasis::PROVISIONAL: return "provisional";
        case ErrorBasis::BOUND: return "upper bound";
        case ErrorBasis::UNQUANTIFIED: return "unquantified";
    }
    return "?";
}

AccuracyBudget balance_accuracy(SimParams& p, const FluidSpec& spec) {
    AccuracyBudget b;
    b.dial = p.order_of_inacuracy;
    b.spacing = spec.particle_spacing;
    b.smoothing_radius = spec.smoothing_radius;
    b.balance_fraction = p.balance_fraction;

    // Characteristic scales: L = water depth, U = fastest flow that matters.
    real L = std::min(p.fluid_dim.y, p.boundary_dim.y);
    if (!(L > 0)) L = p.boundary_dim.y > 0 ? p.boundary_dim.y : 10 * spec.particle_spacing;
    real U = p.characteristic_speed;
    if (!(U > 0)) U = p.gravConstant > 0 ? std::sqrt(2 * p.gravConstant * L) : 0.5 * p.velocity_limit;
    b.length_scale = L;
    b.speed_scale = U;
    const real s = spec.particle_spacing, h = spec.smoothing_radius;
    const real f = p.balance_fraction;
    const auto& m = p.error_model;

    // 1. Spatial discretization: set directly by the dial.
    const real e_spatial = m.spatial_coeff * std::pow(s / L, m.spatial_order);
    {
        ErrorSource e;
        e.name = "spatial discretization (particle size)";
        e.knob = "order_of_inacuracy";
        e.setting = fmt("%.3g", p.order_of_inacuracy) + " -> spacing " + fmt("%.3g m", s) + ", h " + fmt("%.3g m", h) +
                    ", " + fmt("%.3g", L / s) + " particles across L";
        e.automatic = false;  // this IS the dial
        e.estimate = e_spatial;
        e.basis = ErrorBasis::PROVISIONAL;
        e.note = "C*(spacing/L)^p, C=" + fmt("%.3g", m.spatial_coeff) + " p=" + fmt("%.3g", m.spatial_order) +
                 " fitted to 1 benchmark (hydrostatic column)";
        b.sources.push_back(e);
    }

    // 2. Compressibility (weakly-compressible SPH stands in for nearly
    //    incompressible water): density error ~ Mach^2 = (U/c)^2.
    {
        std::string why;
        if (p.auto_knobs.speed_of_sound) {
            real mach = std::sqrt(f * e_spatial);
            why = "balanced";
            if (mach > kMaxMachForWCSPH) {
                mach = kMaxMachForWCSPH;
                why = "WCSPH limit Mach 0.1";
            }
            p.speed_of_sound = U / mach;
            if (p.speed_of_sound > kRealWaterSoundSpeed) {
                p.speed_of_sound = kRealWaterSoundSpeed;
                why = "capped at real water";
            }
        }
        const real mach = U / p.speed_of_sound;
        ErrorSource e;
        e.name = "compressibility";
        e.knob = "speed_of_sound";
        e.setting = fmt("%.4g m/s", p.speed_of_sound) + " (Mach " + fmt("%.3g", mach) + ")" +
                    (p.auto_knobs.speed_of_sound ? ", " + why : "");
        e.automatic = p.auto_knobs.speed_of_sound;
        e.estimate = mach * mach;
        e.basis = ErrorBasis::THEORY;
        e.note = "density error ~ (U/c)^2; real water c = 1480 m/s";
        b.sources.push_back(e);
    }

    // 3. Time integration (symplectic Euler, first order): e ~ C (U dt / s)^p.
    {
        const real vmax = p.speed_of_sound + p.velocity_limit;
        std::string why;
        if (p.auto_knobs.cfl_safety) {
            if (!m.time_calibrated) {
                p.cfl_safety = kMaxCfl;
                why = "stability limit (time model uncalibrated: not tightened)";
            } else {
                const real x = std::pow(f * e_spatial / std::max(m.time_coeff, real(1e-12)), 1 / m.time_order);
                const real dt_target = x * s / std::max(U, real(1e-9));
                p.cfl_safety = dt_target * vmax / h;
                why = "balanced";
                if (p.cfl_safety > kMaxCfl) { p.cfl_safety = kMaxCfl; why = "stability limit"; }
                if (p.cfl_safety < kMinCfl) { p.cfl_safety = kMinCfl; why = "floor"; }
            }
        }
        const real dt = p.cfl_safety * h / vmax;
        ErrorSource e;
        e.name = "time integration";
        e.knob = "cfl_safety";
        e.setting = fmt("%.3g", p.cfl_safety) + " -> dt " + fmt("%.3g s", dt) + ", symplectic Euler (1st order)" +
                    (p.auto_knobs.cfl_safety ? ", " + why : "");
        e.automatic = p.auto_knobs.cfl_safety;
        e.estimate = m.time_coeff * std::pow(U * dt / s, m.time_order);
        e.basis = m.time_calibrated ? ErrorBasis::PROVISIONAL : ErrorBasis::BOUND;
        e.note = "C*(U dt/spacing)^p; dt study (cfl 0.4->0.1) was below noise. Verlet/RK4 planned";
        b.sources.push_back(e);
    }

    // 4. Artificial viscosity: needed for stability, but acts like extra viscosity.
    {
        if (p.auto_knobs.artificial_viscosity) p.artificial_viscosity = kStableArtificialViscosity;
        const real nu_art = p.artificial_viscosity * p.speed_of_sound * h / 10;  // 3D: alpha c h / (2(d+2))
        const real nu_water = p.dynamic_viscosity / p.target_density;
        ErrorSource e;
        e.name = "numerical dissipation";
        e.knob = "artificial_viscosity";
        e.setting = fmt("alpha %.3g", p.artificial_viscosity) + " -> acts like " +
                    fmt("%.3g", nu_water > 0 ? nu_art / nu_water : 0) + "x water's viscosity" +
                    (p.auto_knobs.artificial_viscosity ? ", stability minimum" : "");
        e.automatic = p.auto_knobs.artificial_viscosity;
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.note = "lowers the effective Reynolds number; needs a viscous benchmark (Poiseuille) to quantify";
        b.sources.push_back(e);
    }

    // 5. Floating point.
    {
        ErrorSource e;
        e.name = "floating point";
        e.knob = "";
        e.setting = "double (64-bit)";
        e.estimate = 1e-15;
        e.basis = ErrorBasis::THEORY;
        e.note = "negligible next to everything else";
        b.sources.push_back(e);
    }

    // Known error sources with no knob yet. Listed so the budget never looks
    // better than it is.
    {
        ErrorSource e;
        e.controlled = false;
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.name = "free surface (kernel deficiency + p>=0 clamp)";
        e.note = "measured: still-water surface rises ~0.6 spacing, energy +4%; fix: continuity density + delta-SPH";
        b.sources.push_back(e);
        e.name = "wall pressure (mirrored, not extrapolated)";
        e.note = "measured: ~17% high in channels <= 5 particles wide; fix: Adami et al. 2012";
        b.sources.push_back(e);
    }

    for (const auto& e : b.sources)
        if (e.estimate > 0) b.total_estimate += e.estimate;
    return b;
}

std::string AccuracyBudget::report() const {
    std::string o;
    char line[512];
    std::snprintf(line, sizeof line,
                  "accuracy dial order_of_inacuracy = %.3g  (L = %.3g m, U = %.3g m/s, balance %.2f)\n", dial,
                  length_scale, speed_scale, balance_fraction);
    o += line;
    for (const auto& e : sources) {
        std::string est = e.estimate < 0 ? "    ?    " : fmt("%8.3g%%", 100 * e.estimate);
        std::snprintf(line, sizeof line, "  %-44s %s  [%s]%s\n", e.name.c_str(), est.c_str(), to_string(e.basis),
                      e.controlled ? (e.automatic ? " auto" : (e.knob.empty() ? "" : " manual")) : " NO KNOB YET");
        o += line;
        if (!e.setting.empty()) o += "      " + (e.knob.empty() ? std::string() : e.knob + ": ") + e.setting + "\n";
        if (!e.note.empty()) o += "      " + e.note + "\n";
    }
    std::snprintf(line, sizeof line,
                  "  estimated total vs reality: >= %.3g%% (quantified sources only; provisional until calibrated)\n",
                  100 * total_estimate);
    o += line;
    o += "  planned knobs: Verlet/RK4 integrator, delta-SPH + Adami walls, adaptive resolution, surface cohesion\n";
    return o;
}

}  // namespace sph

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
    apply_water_preset(p);  // rho0 and mu first: the speed of sound and viscous rules depend on them
    AccuracyBudget b;
    b.dial = p.order_of_inacuracy;
    b.spacing = spec.particle_spacing;
    b.smoothing_radius = spec.smoothing_radius;
    b.balance_fraction = p.balance_fraction;

    // Characteristic scales: L = water depth, U = fastest flow that matters.
    real L = std::min(p.fluid_dim.y, p.boundary_dim.y);
    if (!(L > 0)) L = p.boundary_dim.y > 0 ? p.boundary_dim.y : 10 * spec.particle_spacing;
    real U = p.characteristic_speed;
    if (!(U > 0)) {
        U = p.gravConstant > 0 ? std::sqrt(2 * p.gravConstant * L) : 0.5 * p.velocity_limit;
        // Interactive (Godot): the interact tool is a forcing too. Accelerating
        // across its radius it reaches sqrt(2 a R); with c sized for gravity alone
        // it drove Mach ~0.3 flows that punched into the walls, got trapped there
        // and blew up after ~35 s of stirring (2026-12-09).
        if (p.interactive && p.interact_force > 0) {
            const real R = p.interact_radius_mult * spec.smoothing_radius;
            U = std::max(U, std::min(std::sqrt(2 * p.interact_force * R), p.velocity_limit));
        }
    }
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

    // 3. Time integration: e ~ C (U dt / s)^p, p = integrator order (theory).
    //    Calibrated: pick the integrator + time step with the least work
    //    (evaluations per step / cfl) that meets f * e_spatial.
    //    Uncalibrated: an unproven bound must not cost compute, so keep the
    //    cheapest integrator at its stability limit and only report.
    {
        const real vmax = p.speed_of_sound + p.velocity_limit;
        auto cfl_for = [&](Integrator it, std::string& why) {
            const TimeModel& tm = m.time[static_cast<int>(it)];
            const real x = std::pow(f * e_spatial / std::max(tm.coeff, real(1e-12)), real(1) / tm.order);
            const real dt_target = x * s / std::max(U, real(1e-9));
            real cfl = dt_target * vmax / h;
            why = "balanced";
            if (cfl > kMaxCfl) { cfl = kMaxCfl; why = "stability limit"; }
            if (cfl < kMinCfl) { cfl = kMinCfl; why = "floor"; }
            return cfl;
        };
        std::string why;
        if (!m.time_calibrated) {
            if (p.auto_knobs.integrator) p.integrator = Integrator::SYMPLECTIC_EULER;
            if (p.auto_knobs.cfl_safety) {
                p.cfl_safety = kMaxCfl;
                why = "stability limit (time model uncalibrated: not tightened)";
            }
        } else if (p.auto_knobs.integrator) {
            real best_cost = 1e300;
            for (Integrator it : {Integrator::SYMPLECTIC_EULER, Integrator::VERLET, Integrator::RK4}) {
                std::string w;
                const real cfl = p.auto_knobs.cfl_safety ? cfl_for(it, w) : p.cfl_safety;
                const real cost = integrator_evaluations(it) / cfl;
                if (cost < best_cost) {
                    best_cost = cost;
                    p.integrator = it;
                    if (p.auto_knobs.cfl_safety) { p.cfl_safety = cfl; why = w + ", cheapest integrator"; }
                }
            }
        } else if (p.auto_knobs.cfl_safety) {
            p.cfl_safety = cfl_for(p.integrator, why);
        }
        const real dt = p.cfl_safety * h / vmax;
        ErrorSource e;
        e.name = "time integration";
        e.knob = "cfl_safety + integrator";
        e.setting = fmt("%.3g", p.cfl_safety) + " -> dt " + fmt("%.3g s", dt) + ", " + to_string(p.integrator) +
                    " (order " + std::to_string(integrator_order(p.integrator)) + ", " +
                    std::to_string(integrator_evaluations(p.integrator)) + " evaluations/step)" +
                    (why.empty() ? "" : ", " + why);
        e.automatic = p.auto_knobs.cfl_safety && p.auto_knobs.integrator;
        const TimeModel& tm = m.time[static_cast<int>(p.integrator)];
        e.estimate = tm.coeff * std::pow(U * dt / s, tm.order);
        e.basis = m.time_calibrated ? ErrorBasis::PROVISIONAL : ErrorBasis::BOUND;
        e.note = "C*(U dt/spacing)^order; dt study (cfl 0.4->0.1) was below noise";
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
        // Measured 2026-12-09 (configs/body_tow.cfg, sphere at Re = 50): with
        // gravity's c = 52 m/s, nu_art = 18 nu and Cd = 11.5 = the standard
        // curve at Re_eff = Re nu / (nu + nu_art) = 2.6, which confirms
        // nu_art = alpha c h / 10. With g = 0 and c from the flow speed (5 m/s):
        // Cd = 1.63 vs 1.54 (10% blockage).
        e.note = fmt("effective Re = Re x %.3g (nu_art = alpha c h / 10, confirmed by towed-sphere drag); ",
                     nu_water > 0 ? nu_water / (nu_water + nu_art) : 0) +
                 "for drag/viscous flows lower c (g = 0 or characteristic_speed) or refine";
        b.sources.push_back(e);
    }

    // 5. Density treatment + free surface.
    //    PROVISIONAL: CONTINUITY everywhere. The earlier "SUMMATION when well
    //    resolved" rule rested on data contaminated by the wall backstop firing
    //    on 10-24% of particles every step (fixed 2026-12-07). Clean data, ADAMI
    //    walls: 19-deep column, CONTINUITY +0.7/+2.0/+3.4% with ~12 Pa noise vs
    //    SUMMATION -3.3/-2.2/-0.7% with ~1-2 kPa noise; 4-deep pool, CONTINUITY
    //    calm and dissipative. The dam-break benchmark should confirm it.
    {
        std::string why;
        if (p.auto_knobs.density_mode) {
            p.density_mode = DensityMode::CONTINUITY;
            why = " (auto, provisional)";
        }
        const bool cont = p.density_mode == DensityMode::CONTINUITY;
        if (p.auto_knobs.delta_sph) p.delta_sph = cont ? 0.1 : 0.0;
        ErrorSource e;
        e.name = "density / free surface";
        e.knob = "density_mode + delta_sph";
        e.setting = std::string(cont ? "CONTINUITY" : "SUMMATION") + why + fmt(", delta %.3g", p.delta_sph) +
                    (cont ? ", negative pressure allowed" : ", pressure clamped >= 0");
        e.automatic = p.auto_knobs.delta_sph && p.auto_knobs.density_mode;
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.note = cont ? "measured (ADAMI): 19-deep column +0.7/+2.0/+3.4% (over-pressure grows with depth: Spiky "
                        "gradient ~6% short on a lattice), noise ~12 Pa, surface -0.2 cm; dissipative"
                      : "measured (ADAMI): 19-deep column -3.3/-2.2/-0.7%, noise ~1-2 kPa; p>=0 clamp caps RK4 at ~1.7-2.5";
        b.sources.push_back(e);
    }

    // 6. Walls.
    {
        const bool adami = p.wall_pressure == WallPressureMode::ADAMI;
        ErrorSource e;
        e.name = "wall pressure";
        e.knob = "wall_pressure";
        e.setting = adami ? "ADAMI (extrapolated from fluid + hydrostatic term)" : "MIRROR (copies the fluid particle)";
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.note = adami ? "measured: removes the +11-16% still-water bias and ~90% of the energy injection of MIRROR"
                       : "measured: +11-16% in still water, ~17% high in channels <= 5 particles wide";
        b.sources.push_back(e);
    }
    {
        // Auto: 1% of rho0 with CONTINUITY. Above the hydrostatic compression
        // of any auto-c scene (g L / c^2 <= 0.5% at Mach 0.1) and lattice
        // disorder, so still water never feels it; far below the drift it
        // stops (10-20% in seconds of stirring at coarse dials).
        const bool cont = p.density_mode == DensityMode::CONTINUITY;
        if (p.auto_knobs.volume_anchor) p.volume_anchor = cont ? 0.01 : 0.0;
        if (!cont) p.volume_anchor = 0;
        ErrorSource e;
        e.name = "volume drift (violent flows)";
        e.knob = "density_mode + volume_anchor";
        e.setting = !cont ? std::string("SUMMATION: density is computed from spacing, cannot drift")
                    : p.volume_anchor > 0
                        ? fmt("CONTINUITY + truncation-aware anchor beyond %.3g%% of rho0", 100 * p.volume_anchor)
                        : std::string("CONTINUITY, no anchor: density is accumulated, not tied to particle spacing");
        e.automatic = p.auto_knobs.volume_anchor && p.auto_knobs.density_mode;
        e.estimate = -1;  // not fed to the planner until calibrated
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.note = !cont ? "pressure noise ~1-2 kPa instead"
                 : p.volume_anchor > 0
                     ? "free-surface offsets mixed into the bulk; anchored to the tolerance (bound on the residual swelling)"
                     : "measured (replayed Godot session, dial 27): +10% volume in 4 s of interaction, density still reads rho0";
        b.sources.push_back(e);
    }
    {
        ErrorSource e;
        e.name = "wall penetration guard";
        e.knob = "wall_repulsion";
        e.setting = p.wall_repulsion ? "on (acts only closer than 0.3 spacing to the container walls)"
                                     : "off (splashes can lodge inside the wall layers)";
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.note = p.wall_repulsion
                     ? "zero in still water and calm flow (0 contacts); dam-break surge: <= 2 particles; count = wall_contacts"
                     : "measured: violent interaction trapped particles in the walls and blew up after ~35 s";
        b.sources.push_back(e);
    }

    if (p.periodic_x || p.periodic_y || p.periodic_z) {
        ErrorSource e;
        e.name = "periodic boundaries";
        e.knob = "periodic_x / periodic_y / periodic_z";
        e.setting = std::string("periodic along") + (p.periodic_x ? " x" : "") + (p.periodic_y ? " y" : "") + (p.periodic_z ? " z" : "") +
                    (p.max_refine_level > 0 ? " (IGNORED: not with adaptive resolution)" : "");
        e.estimate = 0;
        e.basis = ErrorBasis::THEORY;
        e.note = "exact (minimum-image pairs) while the period exceeds 2 h; it models an infinitely repeating "
                 "domain, so disturbances that wrap around (wakes) re-enter: make the period long enough";
        b.sources.push_back(e);
    }

    for (const BodySpec& bs : p.bodies) {
        // Wave makers (oscillating bodies): artificial viscosity damps the waves
        // they make, amplitude ~ exp(-2 nu_art k^2 t) (linear viscous decay),
        // nu_art = alpha c h / 10. Estimate: amplitude lost per wavelength of
        // travel (at the group speed), for the wave of the paddle period in
        // water of the fluid depth. Flume (configs/wave_flume.cfg, c = 20):
        // predicted 10% over 0.5 m, measured 8%.
        if (!(bs.oscillation.length() > 0 && bs.oscillation_period > 0)) continue;
        const real depth = p.fluid_dim.y, g = p.gravConstant > 0 ? p.gravConstant : 9.81;
        const real w = 2 * 3.14159265358979323846 / bs.oscillation_period;
        real k = w * w / g;  // deep water start; Newton on w^2 = g k tanh(k d)
        for (int it = 0; it < 50; ++it) {
            const real t = std::tanh(k * depth);
            const real f = g * k * t - w * w, df = g * t + g * k * depth * (1 - t * t);
            k -= f / df;
        }
        const real kd = k * depth, lambda = 2 * 3.14159265358979323846 / k;
        const real cg = 0.5 * (w / k) * (1 + 2 * kd / std::sinh(2 * kd));
        const real nu_art = p.artificial_viscosity * p.speed_of_sound * spec.smoothing_radius / 10;
        const real loss = 1 - std::exp(-2 * nu_art * k * k * lambda / cg);
        ErrorSource e;
        e.name = "wave damping (" + bs.name + ")";
        e.knob = "artificial_viscosity / speed_of_sound / order_of_inacuracy";
        e.setting = fmt("period %.3g s", bs.oscillation_period) + fmt(", wavelength %.3g m", lambda) +
                    fmt(", %.3g particles per wavelength", lambda / spec.particle_spacing) +
                    fmt(", nu_art %.3g m^2/s", nu_art);
        e.estimate = loss;
        e.basis = ErrorBasis::THEORY;
        e.note = "wave amplitude lost per wavelength travelled to artificial viscosity (exp(-2 nu_art k^2 t)); lower c "
                 "(characteristic_speed ~ phase speed) or refine. Flume: predicted 10% over 0.5 m, measured 8%";
        b.sources.push_back(e);
    }
    if (!p.sponges.empty()) {
        ErrorSource e;
        e.name = "wave absorber (sponge)";
        e.knob = "sponge length / strength";
        real lmin = 1e300;
        for (const auto& s : p.sponges) lmin = std::min(lmin, s.hi[s.axis] - s.lo[s.axis]);
        e.setting = fmt("%.0f sponge(s)", static_cast<real>(p.sponges.size())) + fmt(", shortest %.3g m", lmin);
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.note = "numerical beach a = -S xi^2 v; flume (2 m ~ 1 wavelength, S 5): wave height after the reflection "
                 "time within 2% of the incident wave (without: -19% / +14%); keep it >= ~1 wavelength";
        b.sources.push_back(e);
    }
    if (!p.thrusters.empty()) {
        // Actuator disks: resolution = particles across the disk radius.
        real rmin = 1e300;
        for (const ThrusterSpec& t : p.thrusters) rmin = std::min(rmin, t.radius);
        const real per_radius = rmin / spec.particle_spacing;
        ErrorSource e;
        e.name = "thrusters (actuator disks)";
        e.knob = "thruster radius vs order_of_inacuracy";
        e.setting = fmt("%.0f disk(s), smallest radius = ", static_cast<real>(p.thrusters.size())) + fmt("%.2g spacings", per_radius) +
                    (per_radius < 2 ? " (UNDER-RESOLVED: refine the dial or enlarge the disk)" : "");
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.note = "momentum exact by construction; bollard induced velocity +12% vs momentum theory at 3 spacings "
                 "per radius (9% blockage); blades not resolved (no tip vortices, cavitation); thrust is the "
                 "command, the propeller curve T(J) belongs to the vehicle/controller";
        b.sources.push_back(e);
    }
    {
        // Vorticity confinement: a manual, numerical knob (no auto: it adds
        // energy the real fluid doesn't have). Measured on the Taylor-Green
        // vortex (test taylor_green_dissipation).
        ErrorSource e;
        e.name = "vorticity confinement";
        e.knob = "vorticity_confinement";
        e.setting = p.vorticity_confinement > 0 ? fmt("eps %.3g (energy injection, not physics)", p.vorticity_confinement)
                                                : std::string("off");
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.note = "Taylor-Green, dial 25: effective nu/real 1.33 at 0 (artificial viscosity), 1.14 at 0.05, 0.88 at "
                 "0.1 (less dissipative than water), spins the flow up at 0.5; case-dependent, scales with h";
        b.sources.push_back(e);
    }

    {
        ErrorSource e;
        e.name = "water properties";
        e.knob = "water / water_temperature / salinity";
        e.setting = p.water == WaterPreset::CUSTOM
                        ? fmt("CUSTOM: rho0 %.6g kg/m^3", p.target_density) + fmt(", mu %.4g Pa s", p.dynamic_viscosity)
                        : std::string(to_string(p.water)) + fmt(" %.3g C", p.water_temperature) +
                              (p.water == WaterPreset::SEA ? fmt(", %.3g g/kg", p.salinity) : std::string()) +
                              fmt(": rho0 %.6g kg/m^3", p.target_density) + fmt(", mu %.4g Pa s", p.dynamic_viscosity);
        e.estimate = p.water == WaterPreset::CUSTOM ? -1 : 0.001;
        e.basis = p.water == WaterPreset::CUSTOM ? ErrorBasis::UNQUANTIFIED : ErrorBasis::PROVISIONAL;
        e.note = p.water == WaterPreset::CUSTOM
                     ? "values as given in the config"
                     : "secondary-source tables (Engineering ToolBox, 3-4 digits): ~0.1% density, ~1-3% viscosity; "
                       "salinity blended linearly; use ITTC/IAPWS values for calibrated work";
        b.sources.push_back(e);
    }

    if (!p.density_profile.empty() || !p.temperature_profile.empty()) {
        ErrorSource e;
        e.name = "stratification";
        e.knob = p.density_profile.empty() ? "temperature_profile" : "density_profile";
        e.setting = std::string("per-particle rest density from the initial height") +
                    (p.density_mode == DensityMode::SUMMATION ? " (SUMMATION: smears interfaces, use CONTINUITY)" : "");
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.note = "delta-SPH diffuses compression only; walls/bodies take the local rest density and mass; viscosity "
                 "uniform. Measured: two-layer still water, 0 particles crossed in 3 s, deep pressure -0.0% vs the "
                 "integrated profile; a 1050 kg/m^3 body settles at a 1000/1100 interface";
        b.sources.push_back(e);
    }
    if (!p.bodies.empty()) {
        // Boundary particles keep fluid out only if a body is at least about
        // one and a half kernel supports thick (measured 2026-12-10: a box 0.8 h
        // thick leaked and fell through the water; 1.6-1.7 h held).
        real thinnest = 1e300;
        std::string which;
        for (const BodySpec& bs : p.bodies) {
            real t = 1e300;
            if (bs.shape == BodyShape::SPHERE || bs.shape == BodyShape::CYLINDER) t = 2 * bs.radius;
            if (bs.shape == BodyShape::BOX) t = 2 * std::min({bs.half.x, bs.half.y, bs.half.z});
            if (bs.shape == BodyShape::CYLINDER) t = std::min(t, 2 * bs.half_length);
            if (t < thinnest) { thinnest = t; which = bs.name; }
        }
        if (thinnest < 1e299) {
            const real ratio = thinnest / spec.smoothing_radius;
            ErrorSource e;
            e.name = "body resolution";
            e.knob = "body size vs order_of_inacuracy";
            e.setting = "thinnest body '" + which + "': " + fmt("%.2g kernel supports thick", ratio) +
                        (ratio < 1.5 ? " (TOO THIN: fluid can leak through it; refine the dial)" : "");
            e.estimate = -1;
            e.basis = ErrorBasis::UNQUANTIFIED;
            e.note = "thin bodies resolve pressure poorly (a 0.8 h box leaked once; body_repulsion now guards "
                     "penetration); buoyant volume is quantized to lattice cells (~2% at 4-5 particles across)";
            b.sources.push_back(e);
        }
        ErrorSource g;
        g.name = "body guard and contact";
        g.knob = "body_repulsion / contact_friction";
        g.setting = std::string(p.body_repulsion ? "guard on" : "guard OFF") + fmt(", contact friction %.2g", p.contact_friction);
        g.estimate = -1;
        g.basis = ErrorBasis::UNQUANTIFIED;
        g.note = "guard idle at rest (0 particles), exact reaction; contact: penalty springs between boundary particles, "
                 "period 20 substeps (sub-mm sag), damping 0.7, Coulomb friction; resting box on the floor feels the "
                 "top pressure only (no water film under it)";
        b.sources.push_back(g);
    }

    // 6b. Kernel-gradient consistency.
    {
        if (p.auto_knobs.kernel_correction) p.kernel_correction = true;
        ErrorSource e;
        e.name = "kernel gradient consistency";
        e.knob = "kernel_correction";
        e.setting = p.kernel_correction ? "on (Bonet-Lok, fades out at free surfaces)" : "off";
        e.automatic = p.auto_knobs.kernel_correction;
        e.estimate = p.kernel_correction ? -1 : 0.06;
        e.basis = p.kernel_correction ? ErrorBasis::UNQUANTIFIED : ErrorBasis::PROVISIONAL;
        e.note = p.kernel_correction ? "pressure gradient exact for linear fields inside the fluid"
                                     : "measured: Spiky gradient ~6% short on a lattice (+3.4% over-pressure at 1 m)";
        b.sources.push_back(e);
    }

    // 6c. Particle disorder: shifting keeps the distribution near-uniform, the
    //     condition every SPH consistency estimate above assumes.
    {
        // Auto: on with CONTINUITY (the delta+-SPH pairing), A = 2, LOCAL speed.
        // Measured 2026-12-09 (adaptive_tank, CONSISTENT interfaces): GLOBAL
        // speed shifted still water (KE 0.11 -> 2.9 J); LOCAL at A = 2 kept the
        // refined block at -0.9% with KE 0.25 J; uniform still water unchanged
        // (hydrostatic column -2.9/-1.7/-0.9%, same as off).
        if (p.auto_knobs.particle_shifting)
            p.particle_shifting = p.density_mode == DensityMode::CONTINUITY ? 2.0 : 0.0;
        ErrorSource e;
        e.name = "particle disorder";
        e.knob = "particle_shifting";
        e.setting = p.particle_shifting > 0 ? fmt("on, A = %.3g, ", p.particle_shifting) + (p.shifting_speed == ShiftingSpeed::LOCAL ? "local speed (Lind)" : "global speed (delta+-SPH)")
                                            : std::string("off");
        e.automatic = p.auto_knobs.particle_shifting;
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
        e.note = "needed for the consistent pressure gradient at resolution interfaces";
        b.sources.push_back(e);
    }

    // 7. Surface tension: matters when the Weber number We = rho U^2 L / sigma
    //    is small. Leaving it out costs ~1/We. Auto turns the CSF model on only
    //    when that exceeds the balanced share of the spatial error.
    {
        constexpr real kWaterSigma = 0.0728;  // N/m, water-air at 20 C
        const real sigma_phys = p.auto_knobs.surface_tension ? kWaterSigma : std::max(p.surface_tension, real(0));
        const real we = sigma_phys > 0 ? p.target_density * U * U * L / sigma_phys : 1e300;
        std::string why;
        if (p.auto_knobs.surface_tension) {
            const bool needed = 1 / we > f * e_spatial;
            p.surface_tension = needed ? kWaterSigma : 0;
            why = needed ? ", on (Weber number small enough to matter)" : ", off (negligible at this scale)";
        }
        ErrorSource e;
        e.name = "surface tension";
        e.knob = "surface_tension";
        e.setting = fmt("sigma %.4g N/m", p.surface_tension) + fmt(", Weber %.3g", we) + why;
        e.automatic = p.auto_knobs.surface_tension;
        if (p.surface_tension > 0) {
            e.estimate = -1;
            e.basis = ErrorBasis::UNQUANTIFIED;
            e.note = "CSF (Morris 2000); measured +8% vs Laplace on a 12-spacing droplet, noisy below ~10 per radius";
        } else {
            e.estimate = 1 / we;
            e.basis = ErrorBasis::THEORY;
            e.note = "error of leaving it out ~ 1/Weber";
        }
        b.sources.push_back(e);
        if (p.surface_tension > 0) {
            // Wetting is a material property (no auto): it matters exactly when
            // surface tension does (same Weber criterion), near solids.
            ErrorSource w;
            w.name = "wetting (contact angle)";
            w.knob = "contact_angle";
            w.setting = p.contact_angle >= 0 ? fmt("%.0f deg (Brackbill wall adhesion)", p.contact_angle)
                                             : std::string("off: walls act as liquid in the colour field");
            w.estimate = -1;
            w.basis = ErrorBasis::UNQUANTIFIED;
            w.note = p.contact_angle >= 0
                         ? "measured on a 6-particle-high cap: faithful 30-90 deg (60 -> 60), 120 -> 100, saturates ~100 "
                           "above 120; films thinner than a particle unresolved"
                         : "wetting undefined; set the material's static contact angle";
            b.sources.push_back(w);
        }
    }

    // 8. Floating point.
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

    // 9. Adaptive resolution: finer particles where wanted; the resolution
    //    interfaces have their own error (see note).
    {
        ErrorSource e;
        e.name = "adaptive resolution";
        e.knob = "max_refine_level + refine regions / refine_activity";
        if (p.max_refine_level > 0) {
            e.setting = "up to level " + std::to_string(p.max_refine_level) + fmt(" (finest spacing %.3g m)", s / (1 << p.max_refine_level)) +
                        ", " + std::to_string(p.refine_regions.size()) + " region(s)" +
                        (p.refine_activity > 0 ? fmt(", activity split > %.3g", p.refine_activity) : std::string());
            e.note = "EXPERIMENTAL. Spatial error above is for the BASE particles. Measured: resolution interfaces "
                     "drive a slow circulation in still water (pressure in a refined block -9%); fix pending: "
                     "particle shifting + consistent interface gradient";
        } else {
            e.setting = "off (uniform particles)";
            e.note = "large domains pay full resolution everywhere";
        }
        e.estimate = -1;
        e.basis = ErrorBasis::UNQUANTIFIED;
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
    o += "  all planned error-changing knobs exist; next: the calibration study\n";
    return o;
}

}  // namespace sph

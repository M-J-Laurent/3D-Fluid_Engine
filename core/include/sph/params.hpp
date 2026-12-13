#pragma once
// All tunables of the simulation, in SI units (m, s, kg, Pa).
// Names shared with Fluid3D.gd keep the GDScript spelling (typos included).
// The physics now uses real units (see docs in solver.hpp). The old tuned
// unitless constants (pressureMultiplier, viscocityStrength, mass = 1,
// target_density = 11) no longer exist.

#include <cstdint>
#include <string>
#include <vector>

#include "sph/bodies.hpp"
#include "sph/probes.hpp"
#include "sph/thrusters.hpp"
#include "sph/water.hpp"
#include "sph/vec3.hpp"

namespace sph {

enum class SubstepMode { PERFORMANCE, QUALITY };

// How particle density is obtained.
//   SUMMATION:  rho_i = sum_j m_j W  (Fluid3D's method). Under-reads at a free
//               surface (truncated kernel), so pressure must be clamped >= 0,
//               which biases pressure upward and makes still water rise.
//   CONTINUITY: rho evolves by d(rho)/dt = sum_j m_j v_ij . grad W (+ delta-SPH
//               diffusion). No surface deficiency, so negative pressure is
//               allowed. Standard in weakly-compressible SPH (e.g. DualSPHysics).
enum class DensityMode { SUMMATION, CONTINUITY };

// Pressure assigned to wall (boundary) particles.
//   MIRROR: p_wall = p of the fluid particle being pushed (simple, biased in narrow gaps).
//   ADAMI:  extrapolated from nearby fluid incl. the hydrostatic term (Adami et al. 2012).
enum class WallPressureMode { MIRROR, ADAMI };

// Neighbour search with adaptive resolution (results are identical; speed differs).
//   BASE_GRID: one grid sized by the base h, queried with radius (h_i+h0)/2
//              (default: measured as fast or faster, 2026-12-07).
//   LEVELED:   level-keyed hash, each level gridded by its own h. Scans fewer
//              candidates but does one cell walk per level; measured 3% slower
//              at level 1 and 11% at level 2. Kept for deeper levels / GPU.
enum class AdaptiveSearch { LEVELED, BASE_GRID };

// Pressure gradient where particle sizes change (adaptive resolution).
//   SYMMETRIC:  the Monaghan form everywhere. Conserves momentum, but a uniform
//               pressure gives a force wherever the particle concentration
//               gradient isn't zero: across resolution interfaces it is not.
//   CONSISTENT: blends in the difference form -(1/rho_i) sum V_j (p_j - p_i) L_i grad W
//               (exact for constant and linear p) where neighbour sizes differ.
//               Not momentum-conserving there. Needs particle shifting.
enum class InterfacePressure { SYMMETRIC, CONSISTENT };

// Speed that scales particle shifting.
//   GLOBAL: the accuracy budget's flow speed U (delta+-SPH: Ma c). Shifts
//           even still water (measured: still tank KE 0.11 -> 2.9 J at A = 2).
//   LOCAL:  each particle's own speed |v_i| (Lind et al. 2012): zero in calm
//           water, grows where the flow (or a developing instability) moves.
enum class ShiftingSpeed { GLOBAL, LOCAL };

// Time integrator. Order = how fast the time-step error shrinks with dt.
//   SYMPLECTIC_EULER: 1st order, 1 force evaluation per step.
//   VERLET:           2nd order kick-drift-kick, 2 evaluations per step.
//   RK4:              4th order Runge-Kutta, 4 evaluations per step.
enum class Integrator { SYMPLECTIC_EULER, VERLET, RK4 };

enum class BalanceMode { DIAL, TARGET_ERROR, TARGET_FPS, TARGET_COMPUTE };

// Adaptive resolution: a box where particles are refined to at least `level`
// (each level = half the spacing, 1/8 the mass). Config: "refine = x0 y0 z0 x1 y1 z1 level=1".
struct RefinementRegion {
    Vec3 lo{}, hi{};
    int level = 1;
};
inline constexpr int kMaxRefineLevel = 3;

// Which accuracy knobs are derived from the dial (`auto`, the default) rather
// than set by hand. In a config: "speed_of_sound = auto" or a number (manual).
struct AutoKnobs {
    bool speed_of_sound = true;
    bool cfl_safety = true;
    bool artificial_viscosity = true;
    bool delta_sph = true;
    bool integrator = true;
    bool density_mode = true;
    bool kernel_correction = true;
    bool surface_tension = true;
    bool particle_shifting = true;
    bool volume_anchor = true;
};

// Calibration constants of the error models (see accuracy.hpp). The default
// spatial model is PROVISIONAL: fitted to one benchmark (hydrostatic column,
// 2026-12-07, ~13% at spacing/depth = 0.051). Replace with sph_study results.
// Time-integration error of one integrator: e_time = coeff * (U dt / spacing)^order,
// the RMS trajectory error over one flow time (L/U) as a fraction of L.
struct TimeModel {
    real coeff = 0.5;  // BOUND until measured
    real order = 1;    // theory until measured (1, 2, 4)
};

struct ErrorModelParams {
    real spatial_coeff = 2.5;   // e_spatial = C * (spacing / L)^p
    real spatial_order = 1.0;
    // Indexed by Integrator (SYMPLECTIC_EULER, VERLET, RK4).
    TimeModel time[3] = {{0.5, 1}, {0.5, 2}, {0.5, 4}};
    // Only a calibrated model may tighten the time step below its stability
    // value. An unproven bound would cost compute for an error never observed.
    // Set by calibrate_time_model() (trajectory Richardson on the actual scene)
    // or by hand after sph_study.
    bool time_calibrated = false;
};

struct SimParams {
    // --- Particle resolution (Fluid3D "inaccuracy" derivation, see FluidSpec) ---
    // The accuracy dial (continuous; see FluidSpec). 27 = 31 cm particles,
    // 25 = 6.7 cm, 31 = 6.7 m. -1 = 10x more particles per m^3.
    real order_of_inacuracy = 27;
    real smoothing_rad_mult = 4;

    // --- Domain: box of size boundary_dim centred on boundary_pos. No ceiling. ---
    Vec3 boundary_dim{4.6, 1.8, 4.6};
    Vec3 boundary_pos{0, 0.1, 0};

    // --- Initial fluid: a block of size fluid_dim centred on fluid_pos, filled
    // on a cubic lattice at the particle spacing (so particles per m^3 is
    // exact). Only whole particles fit, so the block is rounded down to a whole
    // number of lattice cells. Default: 1.3 m of water over the whole floor. ---
    Vec3 fluid_dim{4.6, 1.3, 4.6};
    Vec3 fluid_pos{0, -0.15, 0};

    // --- Fluid model (defaults: fresh water at ~20 C) ---
    real target_density = 1000;        // rest density rho0 [kg/m^3]
    real dynamic_viscosity = 1.0e-3;   // mu [Pa*s]
    // Water preset (water.hpp): FRESH or SEA set target_density and
    // dynamic_viscosity from water_temperature [C] and salinity [g/kg, SEA];
    // CUSTOM (default) uses the two values above as given.
    WaterPreset water = WaterPreset::CUSTOM;
    real water_temperature = 15;
    real salinity = 35;
    // Stratification (thermocline / halocline): each fluid particle gets its
    // own rest density from its initial height, from either
    //   density_profile     = y1 rho1  y2 rho2 ...   (world y [m], kg/m^3), or
    //   temperature_profile = y1 T1    y2 T2 ...     (world y [m], C; with the
    //                         water preset's salinity: FRESH 0, SEA `salinity`)
    // piecewise linear in y, flat beyond the ends. Empty = uniform water.
    // Viscosity stays uniform (target values). Use CONTINUITY density.
    std::vector<std::pair<real, real>> density_profile;
    std::vector<std::pair<real, real>> temperature_profile;
    // Weakly-compressible equation of state (Tait): p = B((rho/rho0)^gamma - 1),
    // B = rho0 c^2 / gamma. Real water has c ~ 1480 m/s. A lower c keeps the
    // time step large; density error is roughly (v_max/c)^2, so c >= 10*v_max
    // keeps it under ~1%. Raise c for accuracy runs (HPC), lower it for realtime.
    real speed_of_sound = 60;          // c [m/s]; `auto` by default (balanced from the dial)
    real tait_gamma = 7;
    // Monaghan artificial viscosity alpha (dimensionless). A numerical
    // stabilizer for weakly-compressible SPH, separate from the physical mu
    // above. Typical 0.01-0.1. Lower is closer to inviscid real water.
    real artificial_viscosity = 0.05;
    // Density treatment and its numerical diffusion (delta-SPH, Molteni & Colagrossi
    // 2009, with the hydrostatic correction of Antuono 2012 / Fourtakas 2019).
    // `auto` by default: the dial picks it (see balance_accuracy). Measured
    // 2026-12-07 with ADAMI walls: SUMMATION is best in a well-resolved column
    // (19 particles deep: -1.3..-0.2% pressure); CONTINUITY is best when coarse
    // (4 particles deep: SUMMATION injects ~5% energy, CONTINUITY dissipates).
    DensityMode density_mode = DensityMode::SUMMATION;
    real delta_sph = 0.1;              // dimensionless; standard 0.1; 0 = off (`auto`)
    WallPressureMode wall_pressure = WallPressureMode::ADAMI;
    // Surface tension coefficient sigma [N/m] (water/air 0.0728), CSF model
    // (Morris 2000). `auto` turns it on only when the Weber number says it matters.
    real surface_tension = 0.0728;
    // Wetting: static contact angle [degrees] between the water surface and
    // solids (walls and bodies), measured through the water: 0 = spreads into a
    // film, 90 = neutral, > 90 = beads up (water on clean glass ~20, acrylic
    // ~70, PLA ~75, PTFE ~110). Brackbill (1992) wall adhesion: near a solid a
    // surface particle's CSF normal is turned to n_w cos(theta) + t_w sin(theta).
    // Only acts with surface tension on. Negative = off (walls count as liquid
    // in the colour field: wetting undefined, the pre-2026-12-10 behaviour).
    real contact_angle = -1;
    // Vorticity confinement (Steinhoff 1994; Fedkiw 2001; SPH: Macklin & Mueller
    // 2013): a = eps h |w| (N x w), N = grad|w| / |grad|w||, w = curl v. NOT
    // physics: it puts back rotational energy that numerical dissipation
    // (mostly artificial viscosity) removed, so vortices live longer at coarse
    // resolution. It scales with h, so it vanishes as particles shrink, but it
    // adds energy the real fluid doesn't have: keep it 0 for accuracy work.
    // Dimensionless; 0 = off.
    real vorticity_confinement = 0;
    // Kernel-gradient correction (Bonet & Lok 1999): makes pressure gradients
    // and velocity divergences exact for linear fields. Without it the Spiky
    // gradient falls ~6% short on a lattice (+3.4% over-pressure at 1 m depth).
    // `auto` = on. Fades out smoothly at free surfaces (kernel coverage < 1).
    bool kernel_correction = true;
    // Particle shifting (Lind et al. 2012; Sun et al. 2017 delta+-SPH): a small
    // drift velocity  du_i = -A U h_i sum_j V_j [1 + R (W_ij/W(dx))^4] grad W_ij
    // moves particles away from crowding toward a uniform distribution, so
    // tensile clumping and voids can't build up. Tangential only at free
    // surfaces. Continuity density follows the shifted motion (fixed masses,
    // no mass flux). A = 0 is off; `auto` decides (see balance_accuracy).
    real particle_shifting = 0;
    ShiftingSpeed shifting_speed = ShiftingSpeed::LOCAL;
    Integrator integrator = Integrator::SYMPLECTIC_EULER;  // `auto` by default
    real dampMultiplier = 0.9;         // wall restitution
    real xsph_epsilon = 0.3;           // XSPH velocity smoothing (dimensionless)
    real gravConstant = 9.81;          // [m/s^2]

    // --- Time stepping (RealtimeDriver / CFL) ---
    int physics_hz = 60;
    SubstepMode substep_mode = SubstepMode::PERFORMANCE;
    real velocity_limit = 10.0;        // [m/s] safety clamp on particle speed
    real cfl_safety = 0.4;             // dt <= cfl_safety * h / (c + velocity_limit)
    int max_substeps = 32;
    real min_fps = 30.0;                  // QUALITY mode
    real quality_budget_fraction = 0.8;   // QUALITY mode

    // --- Interaction (attract / repulse field) ---
    real interact_force = 80;          // Fluid3D interactData[4], acceleration [m/s^2]
    real interact_radius_mult = 1.5;   // Fluid3D interactData[5]

    // --- Accuracy balancing (see accuracy.hpp, calibration.hpp) ---
    // DIAL:           you set order_of_inacuracy; auto knobs are balanced around it.
    // TARGET_ERROR:   reach target_error (fraction, e.g. 0.05) as cheaply as possible.
    // TARGET_FPS:     best accuracy whose physics keeps up in real time at target_fps
    //                 (using quality_budget_fraction of each frame).
    // TARGET_COMPUTE: best accuracy that simulates sim_duration seconds within
    //                 target_compute_time seconds of wall time (render mode).
    BalanceMode balance_mode = BalanceMode::DIAL;
    real target_error = 0.05;
    real target_fps = 60;
    real target_compute_time = 3600;  // [s] wall time budget (TARGET_COMPUTE)
    real sim_duration = 10;           // [s] simulated time the run needs (TARGET_COMPUTE, estimates)
    real seconds_per_particle_eval = 0;  // machine speed for the cost model; 0 = measure (benchmark)
    real seconds_per_evaluation_fixed = 0;  // fixed overhead per force evaluation (measured with the above)
    // Measure the time-integration error on this scene at startup (trajectory
    // Richardson, see calibration.hpp) so dt/integrator are balanced on data.
    bool calibrate_time_error = true;
    real time_calibration_horizon = 0.05;  // [s] simulated per calibration run
    AutoKnobs auto_knobs;
    // Each auto knob's error is kept <= balance_fraction * the spatial error.
    real balance_fraction = 0.25;
    // U, the fastest flow you care about [m/s]. 0 = auto: sqrt(2 g L), the
    // speed water reaches falling its own depth. Set it for driven flows
    // (e.g. a submarine at 3 m/s).
    real characteristic_speed = 0;
    // Set by FluidSim (Godot): the user can drive the flow with the interact
    // tool, so auto U also covers the speed it reaches, sqrt(2 interact_force R)
    // with R = interact_radius_mult * h. Otherwise c is sized for gravity alone
    // and the tool drives Mach ~0.3 flows that punch into the walls.
    bool interactive = false;
    // Short-range repulsion from the container walls (Monaghan 1994 style), a
    // guard against penetration: zero for any particle at least 0.3 of its own
    // spacing from the wall surface (its rest layer sits at 0.5), so still water
    // and the calibrations are untouched. Smooth and position-only (conservative).
    bool wall_repulsion = true;
    // Body penetration guard: the same smooth repulsion from every body
    // boundary particle, a = K (1 - r/r0)^2 along the pair for r < r0 = 0.8 of
    // the fluid particle's spacing (idle at rest, where the nearest body
    // particle is a full spacing away; it covers the 0.71-spacing gaps a fluid
    // particle can slip through between face particles). The body gets the
    // exact reaction. Without it bodies thinner than ~1.5 h leaked.
    bool body_repulsion = true;
    // Rigid contact of FREE bodies with the container walls and other bodies:
    // penalty springs between boundary particles closer than one lattice
    // spacing, stiffness set per body so the contact period is 20 substeps,
    // near-critical damping, Coulomb friction with this coefficient.
    real contact_friction = 0.3;
    // Periodic boundaries (currents past a fixed hull, channel flows): the
    // container has no walls on these faces; a particle leaving one face re-enters
    // at the other, and pairs use the minimum image. The period is the fluid
    // lattice length along the axis (whole lattice cells). Not with adaptive
    // resolution yet. Bodies must not cross a periodic face.
    bool periodic_x = false;
    bool periodic_z = false;
    // Periodic along y as well (no floor): only meaningful with gravConstant = 0,
    // e.g. the fully periodic Taylor-Green vortex benchmark.
    bool periodic_y = false;
    // Extra uniform body force per unit mass [m/s^2] on the fluid, added to
    // gravity (drives periodic flows: a channel current, Poiseuille).
    Vec3 body_force{0, 0, 0};
    // Truncation-aware volume anchor (CONTINUITY only). Continuity density is
    // the time integral of the kernel sum, so every particle carries a fixed
    // offset rho - sum_j m_j W_ij: zero inside the fluid, the kernel deficit at
    // the free surface. Stirring buries surface particles and their offset
    // becomes over-pressure: the water swells while its density reads rho0
    // (measured 2026-12-10: +10% in 4 s of interaction at dial 27). The anchor
    // relaxes rho toward the geometric density sum_j m_j W_ij / F(R_i), where
    // F is the kernel fill expected at the free surface for the particle's
    // normalized first moment R_i (tabulated from a half-space lattice), but
    // only by the part of the mismatch beyond this tolerance (fraction of rho0),
    // so still water (hydrostatic compression, lattice disorder) is untouched.
    // 0 = off; `auto` decides (see balance_accuracy).
    real volume_anchor = 0;
    ErrorModelParams error_model;

    // --- Adaptive particle resolution (Adams et al. 2007; Vacondio et al. 2013/2016) ---
    // order_of_inacuracy sets the BASE (coarsest) particle size. Particles
    // split 1 -> 8 where finer resolution is wanted and merge 8 -> 1 where it no
    // longer is. Mass and momentum are conserved exactly.
    //  - refine regions: boxes with a minimum level (e.g. around a hull);
    //  - activity: refine where the velocity changes a lot across a particle,
    //    a = |grad v| h / U > refine_activity, coarsen where a < coarsen_activity
    //    ("merge particles with low action"); 0 = off.
    // max_refine_level caps both (0 = adaptive resolution off).
    std::vector<RefinementRegion> refine_regions;
    int max_refine_level = 0;
    real refine_activity = 0;
    real coarsen_activity = 0;
    // Resource bound for adaptive refinement: splits stop once the fluid has
    // this many particles (0 = no limit; raise it for HPC runs).
    int max_particles = 1000000;
    // Inside a refine region, h blends from the base h at the edge to the
    // level's h over refine_blend_width * h0 (smooth size change); 0 = no blend.
    // Measured 2026-12-09 (adaptive_tank, 6 s): width 1 -> refined block -1.1%,
    // 121 neighbours; width 0 -> -6.5%, 56 neighbours, 32% faster.
    real refine_blend_width = 1;
    // Multirate time stepping for adaptive resolution (SYMPLECTIC_EULER +
    // CONTINUITY): block time step; coarse particles away from finer ones and
    // from bodies step at 2 dt (evaluated every other substep). EXPERIMENTAL.
    bool multirate = false;
    // Children start with this fraction of the parent's h, then relax to the level's h.
    real split_h_factor = 0.9;
    AdaptiveSearch adaptive_search = AdaptiveSearch::BASE_GRID;
    InterfacePressure interface_pressure = InterfacePressure::CONSISTENT;

    // --- Sensor probes (config: one "probe = ..." line each, repeatable) ---
    std::vector<ProbeSpec> probes;

    // --- Solid bodies (config: one "body = ..." line each, see bodies.hpp) ---
    std::vector<BodySpec> bodies;
    // --- Thrusters (config: one "thruster = ..." line each, see thrusters.hpp) ---
    std::vector<ThrusterSpec> thrusters;
    // --- Sponge layers / numerical beaches (config: one "sponge = ..." line each) ---
    //   sponge = x0 y0 z0 x1 y1 z1 [strength=S] [direction=+x|-x|+y|-y|+z|-z]
    // Inside the box the fluid velocity is damped, a = -S xi^2 v, xi = 0 -> 1
    // across the box along `direction` (default +x: strongest at x1). The
    // quadratic ramp keeps the sponge itself from reflecting. Make it at least
    // one wavelength long; S ~ a few times the wave frequency (default 5 1/s).
    struct SpongeSpec {
        Vec3 lo{}, hi{};
        real strength = 5;
        int axis = 0;     // 0 x, 1 y, 2 z
        int sign = 1;     // +1: damping grows toward hi, -1: toward lo
    };
    std::vector<SpongeSpec> sponges;
    real body_stats_start = 0.5;  // s: body force averages start here (skip the start-up transient)

    // --- Misc ---
    uint64_t seed = 1;
    bool debug = false;
};

const char* to_string(Integrator it);
const char* to_string(BalanceMode m);
int integrator_order(Integrator it);        // 1, 2, 4
int integrator_evaluations(Integrator it);  // force evaluations per step: 1, 2, 4

// Sets one field by its GDScript-style name from a string value.
// Vec3 values are "x, y, z". Returns false if the key is unknown or the
// value fails to parse (message in *err).
bool set_param(SimParams& p, const std::string& key, const std::string& value, std::string* err);

// Loads "key = value" lines ('#' comments) into p. Returns false on error.
bool load_params_file(SimParams& p, const std::string& path, std::string* err);

// Human-readable dump of every parameter, in loadable "key = value" form.
std::string dump_params(const SimParams& p);

}  // namespace sph

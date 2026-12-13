#pragma once
// SPH solver: started as a C++ port of the simulation half of Fluid3D.gd,
// now in real SI units. Weakly-compressible SPH with Müller et al. (2003) kernels:
//
//   density    rho_i = sum_j m_j W_poly6(r_ij)               (j includes i itself)
//   pressure   p_i   = B((rho_i/rho0)^gamma - 1), B = rho0 c^2/gamma, clamped >= 0
//   a_pressure = -(1/rho_i) sum_j m_j (p_i + p_j)/(2 rho_j) grad W_spiky
//   a_viscous  =  (mu/rho_i) sum_j m_j (v_j - v_i)/rho_j  lap W_visc
//   + gravity, XSPH velocity smoothing, velocity clamp.
//
// Density: SUMMATION (above) or CONTINUITY, d(rho)/dt = sum_j m_j v_ij . grad W
// + delta-SPH diffusion (hydrostatic-corrected). Optional CSF surface tension.
//
// Walls are boundary particles: static particles with mass m_b that count
// toward fluid density and push back with a wall pressure p_b:
//   ADAMI (default): p_b extrapolated from nearby fluid + hydrostatic term (Adami 2012)
//   MIRROR:          p_b = p_i (the fluid particle's own pressure; biased)
//   a_pressure += -sum_b m_b (p_i/rho_i^2 + p_b/rho_b^2) grad W(r_ib)
//   a_viscous  +=  (mu/rho_i) sum_b m_b (0 - v_i)/rho_i lap W   (no-slip walls)
// handle_bounds() reflection stays as a last-resort backstop only.
//
// Time integration: evaluate() computes every derivative at the current
// state; SYMPLECTIC_EULER / VERLET / RK4 combine evaluations. In CONTINUITY
// mode density must be advanced with the NEW (kicked) velocity: updating
// rho and v from the same old state is forward Euler on the sound-wave
// oscillator and always blows up.
//
// Units: m, s, kg, Pa. Particle mass is set so the rest lattice reproduces
// rho0 exactly (see Solver::particle_mass()).
//
// simulation_step(dt) is the timing-agnostic kernel (Fluid3D._simulation_step).
// RealtimeDriver wraps it with CFL substepping (Fluid3D._physics_process).
// It runs equally well from a render loop, a headless CLI, or an HPC batch job.

#include <cstdint>
#include <vector>

#include "sph/accuracy.hpp"
#include "sph/fluid_spec.hpp"
#include "sph/interaction.hpp"
#include "sph/kernels.hpp"
#include "sph/neighbors.hpp"
#include "sph/params.hpp"
#include "sph/probes.hpp"

namespace sph {

struct SimStats {
    int num_particles = 0;
    real avg_density = 0;
    real min_density = 0;
    real max_density = 0;
    real avg_pressure = 0;   // [Pa], gauge (0 at the free surface)
    real max_pressure = 0;   // [Pa]
    real max_speed = 0;
    int min_neighbors = 0;
    real avg_neighbors = 0;
    int max_neighbors = 0;
    int above_domain = 0;  // particles above the box top (no ceiling, so they can escape)
    int non_finite = 0;    // particles with NaN/Inf position or velocity

    // --- Model-error indicators ---
    real kinetic_energy = 0;    // [J]
    real potential_energy = 0;  // [J], m g y (relative to y = 0)
    // Elastic energy stored by compression, sum m e(rho) with e = integral p/rho^2 drho
    // (Tait, clamped p >= 0). KE + PE + internal should never increase: friction and
    // artificial viscosity only remove energy. A rise means the numerics add energy.
    real internal_energy = 0;   // [J]
    real top_y = 0;             // highest finite fluid particle [m] (free-surface height indicator)
    real front_x = 0;           // largest x of any fluid particle [m] (dam-break surge front)
    // Largest compression max(rho/rho0 - 1). Weakly-compressible SPH stands
    // in for incompressible water, so this is the compressibility error (~Mach^2).
    real max_compression = 0;
    real mach_number = 0;       // max_speed / speed_of_sound; keep < ~0.1
};

class Solver {
public:
    explicit Solver(const SimParams& params);

    // Builds the container walls (boundary particles) and fills the fluid block
    // (fluid_dim / fluid_pos). Fluid and walls share one cubic lattice at the
    // particle spacing, anchored at the box's lowest allowed particle position,
    // so a resting particle next to a wall sees exactly rest density.
    // Only whole lattice cells are filled. Replaces any particles.
    void generate_water();
    // Just the container: floor + 4 side walls (no ceiling), `layers` thick
    // (default: enough to cover the kernel support).
    void build_container_walls(int layers = 0);
    void clear_boundary();
    // Appends a single particle (for adding volume and for tests).
    int add_particle(const Vec3& position, const Vec3& velocity, real mass);
    void clear_particles();

    // One timing-agnostic step of length dt.
    void simulation_step(real dt);

    void queue_interaction(const Interaction& it) { interaction_queue_.push(it); }

    SimStats compute_stats() const;

    int num_of_particles() const { return static_cast<int>(positions.size()); }
    // Effective parameters: `auto` accuracy knobs resolved from the dial.
    const SimParams& params() const { return params_; }
    // Error budget of these settings (see accuracy.hpp).
    const AccuracyBudget& accuracy_budget() const { return accuracy_; }
    // Runtime knobs that don't touch the particles (tools/calibration):
    void set_time_integration(Integrator it, real cfl_safety) {
        params_.integrator = it;
        params_.auto_knobs.integrator = false;
        params_.cfl_safety = cfl_safety;
        params_.auto_knobs.cfl_safety = false;
    }
    // New calibration constants: re-balance the auto time knobs (cfl,
    // integrator) and the budget. Stiffness, density mode and mass don't depend
    // on the time model, so the particles stay valid.
    void apply_error_model(const ErrorModelParams& m) {
        params_.error_model = m;
        accuracy_ = balance_accuracy(params_, spec_);
    }
    const FluidSpec& spec() const { return spec_; }
    const KernelSet& kernels() const { return kernels_; }
    real smoothing_radius() const { return spec_.smoothing_radius; }
    const InteractionState& interaction() const { return interact_; }

    // Mass of one particle of this fluid [kg].
    //   CONTINUITY: the physical rho0 * V.
    //   SUMMATION:  rho0 / (kernel sum over the rest lattice), so a resting
    //               particle reads exactly rho0 (differs from rho0*V by ~0.4%;
    //               without it Tait turns that into a spurious pressure as
    //               large as the hydrostatic one).
    real particle_mass() const { return particle_mass_; }
    // Tait equation of state [Pa]. Clamped at 0 only in SUMMATION mode (where
    // the free surface under-reads density); CONTINUITY allows negative pressure.
    real pressure_from_density(real density) const;
    real pressure_from_density(real density, real rest_density) const;  // stratified: per-particle rho0
    real density_from_pressure(real p, real rest_density) const;
    // Rest density of the water at world height y (the stratification profile;
    // target_density when the water is uniform).
    real rest_density_at(real y) const;
    // Hydrostatic gauge pressure at y of the initial still water (integrates the profile).
    real hydrostatic_pressure_at(real y) const;
    bool stratified() const { return !rest_profile_.empty(); }
    // Inverse Tait: the density that has pressure p.
    real density_from_pressure(real p) const;
    // Tait stiffness B = rho0 c^2 / gamma [Pa].
    real tait_B() const { return tait_B_; }

    // --- State: structure-of-arrays, indexed by particle id ---
    std::vector<Vec3> positions;
    std::vector<Vec3> velocities;
    std::vector<real> densities;   // [kg/m^3]; a state variable in CONTINUITY mode
    std::vector<real> pressures;   // [Pa], from the last evaluation
    std::vector<real> masses;
    std::vector<real> rest_densities;  // per-particle rho0 [kg/m^3] (stratification; else all target_density)  // per particle, to leave room for multi-fluid
    std::vector<Vec3> prev_positions;  // snapshot for render interpolation
    std::vector<Vec3> xsph_velocity_correction;
    NeighborList neighbors;  // neighbor_indices / neighbor_offsets
    // Stable identity of each particle. Particle data is physically reordered
    // into spatial-hash order every substep (the packed list), so an INDEX is
    // only valid until the next step; an ID never changes.
    std::vector<uint32_t> particle_ids;
    // Adaptive resolution: refinement level per particle (0 = base size; each
    // level halves the spacing and h, divides the mass by 8) and its h.
    std::vector<uint8_t> levels;
    std::vector<real> smoothing_lengths;
    real smoothing_length_of_level(int k) const { return spec_.smoothing_radius / (1 << k); }
    // Target h of particle i: its level's h, blended toward the base h within
    // one base h of a refinement region's edge (smooth in space).
    real target_smoothing_length(int i) const;
    real spacing_of_level(int k) const { return spec_.particle_spacing / (1 << k); }
    const Periodicity& periodicity() const { return periodic_; }
    // Finest h among the particles (sets the CFL time step).
    real min_smoothing_length() const;
    // Split/merge + smoothing-length relaxation (start of each step when
    // max_refine_level > 0). dt sets how far h relaxes toward its target.
    void apply_refinement(real dt);
    // Split one particle into 8 / merge 8 into 1 (public for tests).
    void split_particle(int i);
    long long total_splits = 0, total_merges = 0;
    long long total_capped_splits = 0;  // splits refused by params.max_particles
    long long total_absorbed = 0;       // orphan fine particles absorbed by a coarser neighbour
    int last_inactive_ = 0;             // multirate: particles skipped on the last odd substep
    real merge_kinetic_energy_loss = 0;  // [J] KE removed by merging (momentum is conserved, KE can't be)
    // Velocity-gradient activity |grad v| h / U per particle, from the last evaluate().
    const std::vector<real>& activity() const { return activity_; }
    int index_of_id(uint32_t id) const {
        return id < index_of_id_.size() ? index_of_id_[id] : -1;
    }
    // The packed-list spatial hash of the fluid / boundary particles. Use it for
    // queries such as "fluid particles inside this collider's box".
    const SpatialHash& fluid_hash() const { return fluid_hash_; }
    const SpatialHash& boundary_hash() const { return boundary_hash_; }
    // Hash + reorder all fluid particle data into cell order (runs at the
    // start of every simulation_step; public for tests/tools).
    void sort_particles();

    // --- Boundary (wall) particles: static ---
    std::vector<Vec3> boundary_positions;
    std::vector<real> boundary_masses;      // effective mass m_b [kg]
    // Stratified water: the boundary masses above follow the rest density of the
    // fluid next to each boundary particle; these are their uniform-water values.
    std::vector<real> boundary_base_masses;
    // Rest volume of boundary particle b (its uniform-water mass / target_density).
    real boundary_volume(size_t b) const {
        return (boundary_base_masses.size() == boundary_masses.size() ? boundary_base_masses[b] : boundary_masses[b]) /
               params_.target_density;
    }
    std::vector<real> boundary_pressures;   // [Pa] (ADAMI: extrapolated from the fluid; future hull loads)
    std::vector<real> boundary_densities;   // [kg/m^3], from boundary_pressures
    NeighborList boundary_neighbors;        // per fluid particle: nearby boundary ids
    NeighborList wall_fluid_neighbors;      // per boundary particle: nearby fluid ids (ADAMI)

    // --- Derivatives from the last evaluate() (used by the integrators) ---
    std::vector<Vec3> accelerations;   // dv/dt [m/s^2]
    std::vector<real> density_rates;   // d(rho)/dt [kg/m^3/s] (CONTINUITY)

    // --- Sensor probes (sampled during simulation_step at each probe's rate) ---
    ProbeSet probes;
    bool add_probe(const ProbeSpec& spec) { return probes.add(spec); }
    // Samples one probe right now from the current fields (needs a density pass).
    ProbeSample sample_probe(const ProbeSpec& spec) const;
    // Free-surface height of the initial still water (used by HYDROSTATIC references).
    real initial_surface_y() const { return initial_surface_y_; }

    // Safety-net activity (non-smooth corrections outside the integrator).
    // Healthy runs keep these at 0.
    int last_clamp_hits = 0, last_backstop_hits = 0;
    // Particles the wall-repulsion guard acted on in the last evaluation (0 in
    // calm flow; > 0 means splashes reached into the wall's half-spacing).
    int last_wall_contacts = 0;
    // Fluid particles the body penetration guard pushed in the last evaluation (0 in calm flow).
    int last_body_guard = 0;
    // Particles whose density the volume anchor corrected in the last evaluation
    // (mismatch beyond params.volume_anchor). 0 in still water.
    int last_anchor_active = 0;
    // Diagnostics: kernel-sum (geometric) density of fluid particle i from the
    // last evaluation's neighbour lists (walls included), and the smooth
    // near-free-surface weight (1 within one support of the surface, 0 deep).
    real kernel_density(int i) const;
    const std::vector<real>& near_surface() const { return near_surface_; }
    long long total_clamp_hits = 0, total_backstop_hits = 0;

    real avDens = 0;
    real density_EWMA = 0;
    real time = 0;  // simulated seconds
    uint64_t step_count = 0;

    // Computes every time derivative at the CURRENT state (positions,
    // velocities, densities): neighbours, pressures, wall pressures,
    // accelerations, density rates, XSPH. Changes no state, so the
    // integrators can call it at any intermediate stage.
    void evaluate();

    // Individual passes, public for testing and instrumentation.
    void rebuild_neighbors();
    void compute_densities();        // summation density (and pressures)
    void compute_pressures();        // pressures from the current densities
    void compute_wall_pressures();   // boundary_pressures/densities per wall_pressure mode
    void clear_derivatives();
    void add_pressure_acceleration();
    void add_viscous_acceleration();  // physical mu + artificial viscosity
    void add_surface_tension_acceleration();
    void add_vorticity_confinement();  // params.vorticity_confinement (numerical, off by default)
    void add_body_acceleration();     // gravity
    void setup_thrusters();           // thrusters_ from params (after the bodies exist)
    void apply_thrusters();           // actuator-disk forces on the fluid, reactions on bodies
    void apply_sponges();             // numerical beaches (params.sponges)
    void update_thruster_inflow(real dt);  // propellers: filtered advance speed, once per step
    void attract_repulse_particles();  // interaction force field (adds acceleration)
    Vec3 interaction_acceleration(int i) const;  // that field at fluid particle i (a body force)
    void add_body_repulsion();  // penetration guard at bodies (params.body_repulsion)
    void compute_body_contacts(real dt);  // rigid contact of FREE bodies (walls, other bodies)
    void add_wall_repulsion();  // penetration guard at the container walls (params.wall_repulsion)
    void compute_density_rates();     // continuity + delta-SPH (+ volume anchor)
    void build_volume_anchor_table();  // kernel fill F(R) of a half-space lattice (volume anchor)
    void configure_periodicity();      // periodic_ from params.periodic_x/z and the fluid lattice
    void compute_kernel_correction();  // L_i matrices (Bonet & Lok); identity when off
    // Per-particle correction matrix from the last evaluate() (identity = none).
    const std::vector<Mat3>& kernel_correction() const { return kernel_correction_; }
    void compute_xsph();               // drift correction = XSPH + shifting_velocity_
    void compute_particle_shifting();  // shifting_velocity_ at the current positions
    const std::vector<Vec3>& shifting_velocity() const { return shifting_velocity_; }
    // Free-surface weight per fluid particle from the last evaluation: 1 on the
    // surface, 0 inside (kernel coverage smoothstep). Empty when neither
    // shifting nor the consistent interface pressure computed it.
    const std::vector<real>& surface_weight() const { return surface_weight_; }
    const std::vector<Body>& bodies() const { return bodies_; }
    // Per boundary particle: body index (-1 = container wall) and resolution level.
    const std::vector<int16_t>& boundary_body() const { return boundary_body_; }
    const std::vector<uint8_t>& boundary_levels() const { return boundary_levels_; }
    int body_index(const std::string& name) const;
    // External load on a FREE body (world frame; force at the CoM, torque about it).
    void set_body_load(int k, const Vec3& force, const Vec3& torque);
    // Thrusters (actuator disks, thrusters.hpp): commands and last-evaluation state.
    const std::vector<ActuatorDisk>& thrusters() const { return thrusters_; }
    int thruster_index(const std::string& name) const;
    void set_thruster(int k, real thrust, real torque);
    void set_thruster_rpm(int k, real rpm);  // propeller thrusters: shaft speed command
    // Mass, CoM (body frame, relative to the body's reference point) and inertia
    // about the CoM. Later calls move the CoM internally (trim weight).
    void set_body_mass_properties(int k, real mass, const Vec3& com_local, const Mat3& inertia_about_com);
    void clamp_velocities();

    int find_closest_particle_to_ray(const Vec3& origin, const Vec3& dir) const;

private:
    void sample_due_probes();
    void process_interaction_queue();
    void step_symplectic_euler(real dt);
    void step_verlet(real dt);
    void step_rk4(real dt);
    void finish_step();  // velocity clamp + wall backstop after any integrator
    bool handle_bounds(int i);  // true if the backstop had to act
    void resize_state(size_t n);
    real rand_range(real lo, real hi);

    SimParams params_;
    FluidSpec spec_;
    AccuracyBudget accuracy_;
    KernelSet kernels_;
    // Lattice shared by fluid and walls: point (i,j,k) = lattice_origin_ + s*(i,j,k).
    Vec3 lattice_origin() const;
    void lattice_extent(long long n[3]) const;  // max interior index per axis

    SpatialHash fluid_hash_;
    SpatialHash boundary_hash_;  // walls are static: built once in build_container_walls
    // Adaptive resolution only: (level, cell)-keyed hash of the fluid, rebuilt
    // with the neighbour lists (fluid_hash_ stays the base grid for sorting,
    // probes and merges).
    SpatialHash level_hash_;
    bool use_level_hash() const {
        return params_.max_refine_level > 0 && params_.adaptive_search == AdaptiveSearch::LEVELED;
    }
    std::vector<int32_t> index_of_id_;
    uint32_t next_id_ = 0;
    void rebuild_id_index();
    InteractionQueue interaction_queue_;
    InteractionState interact_;
    // Integrator scratch (saved state and stage derivatives).
    std::vector<Vec3> x0_, v0_, kx_, kv_;
    std::vector<real> rho0_, krho_;
    std::vector<Vec3> surface_normals_;  // CSF colour gradient
    std::vector<Vec3> vorticity_;        // curl v per particle (vorticity confinement)
    std::vector<Vec3> contact_wall_;     // wall adhesion: solid normal into the fluid x blend weight (per evaluation)
    std::vector<Mat3> kernel_correction_;
    std::vector<Vec3> shifting_velocity_;  // per fluid particle, from the last evaluate()
    // Multirate (params.multirate): active_ is empty on full substeps; on odd
    // substeps it marks the particles that are re-evaluated (see simulation_step).
    std::vector<char> active_, next_active_;  // next_active_: 1 = steps every substep, 0 = coarse
    std::vector<char> wall_needed_;           // multirate mid substep: walls touched by active fluid
    int mr_mode_ = 0;              // 0 = plain, 1 = multirate sync substep, 2 = mid substep
    bool mr_pending_mid_ = false;
    void mark_multirate_active();
    bool act(int i) const { return active_.empty() || active_[i]; }
    std::vector<Vec3> shifting_normal_;    // concentration gradient (scratch)
    std::vector<real> surface_weight_;     // 1 on the free surface, 0 inside (scratch)
    std::vector<real> near_surface_;       // 1 within one support of the free surface, 0 deep inside
    std::vector<real> activity_;
    std::vector<char> merge_wanted_;
    std::vector<real> boundary_h_;  // smoothing length per wall particle (finer near refine regions)
    std::vector<uint8_t> boundary_levels_;  // refinement level per wall particle
    // Solid bodies (bodies.hpp). Their particles follow the container walls in
    // the boundary arrays; boundary_body_[b] = body index or -1 for walls.
    std::vector<Body> bodies_;
    std::vector<ActuatorDisk> thrusters_;
    std::vector<int16_t> boundary_body_;
    std::vector<Vec3> boundary_velocities_;  // wall 0; body: rigid velocity
    std::vector<Vec3> boundary_noslip_velocities_;  // 2 v_w - Shepard fluid velocity (Adami no-slip), per evaluation
    std::vector<Vec3> boundary_accels_;      // wall 0; body: rigid acceleration (ADAMI)
    std::vector<Vec3> body_tls_;             // per thread x body x {F_pressure, F_viscous, torque}
    bool boundary_moved_ = false;
    void add_bodies_to_boundary(int layers);
    void update_bodies(real dt);         // rigid motion after each step (outside the fluid integrator)
    void place_body_particles(Body& b);  // boundary arrays from the body's pose
    void collect_body_forces();          // reduce body_tls_ after an evaluation
    int body_threads_ = 1;
    // Pair kernel with the symmetric h_ij = (h_i + h_j) / 2 (built on the fly:
    // a few multiplications). Without adaptive resolution every h is the base h.
    KernelSet K(int i, int j) const {
        return adaptive_ ? KernelSet(0.5 * (smoothing_lengths[i] + smoothing_lengths[j])) : kernels_;
    }
    // Fluid i - wall particle b: the FLUID particle's h. A wall is a sampled
    // surface, not a particle with its own resolution, so its contributions
    // must use the same kernel as i's fluid sums (fluid-wall averages with a
    // fine wall's h made relaxing children see a lopsided wall: 25 m/s^2 at
    // rest, measured 2026-12-09). Walls are static, so no symmetry is lost.
    // boundary_h_[b] still bounds the search radius.
    KernelSet KW(int i, int b) const {
        (void)b;
        return adaptive_ ? KernelSet(smoothing_lengths[i]) : kernels_;
    }
    bool adaptive_ = false;
    int wall_level_at(const Vec3& x, real margin) const;
    real wall_refine_margin(int layers) const;
    int wall_view_level(const Vec3& x, int level) const;
    std::vector<uint8_t> wall_view_;  // per fluid particle: the wall level it sees (rebuild_neighbors)
    void merge_particles();
    void compute_activity();
    uint64_t rng_state_;
    real particle_mass_ = 0;
    // Volume anchor table: normalized first moment R (ascending) -> kernel fill
    // F = Gamma / Gamma_full, from a lattice cut by a flat free surface.
    // Periodic boundaries (params.periodic_x / periodic_z): domain and minimum image.
    Periodicity periodic_;
    // Pair vector a - b with the minimum-image convention (plain a - b when not periodic).
    Vec3 pv(const Vec3& a, const Vec3& b) const { return periodic_.min_image(a - b); }
    std::vector<real> anchor_R_, anchor_F_;
    std::vector<std::pair<real, real>> rest_profile_;  // (y, rho0) sorted by y; empty = uniform
    void build_rest_profile();
    real anchor_full_ = 0;  // Gamma of a full lattice support (Poly6, V = m / rho0)
    real tait_B_ = 0;
    real initial_surface_y_ = 0;
};

// Fluid3D._physics_process: fixed-delta driver with CFL substepping and
// pause/step controls.
class RealtimeDriver {
public:
    enum class PlayState { PLAYING, PAUSED };

    explicit RealtimeDriver(Solver& solver) : solver_(solver) {}

    // Advance one fixed frame of length delta (normally 1/physics_hz).
    // Snapshots prev_positions first. Returns the substeps taken (0 if idle).
    int tick(real delta);

    // Substeps the CFL rule asks for when advancing delta while playing.
    int compute_substeps(real delta) const;
    // Largest stable substep: min of the acoustic CFL limit
    // cfl_safety*h/(c + velocity_limit) and the viscous limit 0.125 h^2 rho0/mu.
    real stability_dt() const;

    void pause() { play_state = PlayState::PAUSED; }
    void resume() { play_state = PlayState::PLAYING; }
    void toggle_pause() { play_state = play_state == PlayState::PLAYING ? PlayState::PAUSED : PlayState::PLAYING; }
    void step(int count = 1) { queued_step_count += count; }

    PlayState play_state = PlayState::PLAYING;
    int queued_step_count = 0;
    real avg_step_time_sec = 0.001;  // EWMA of wall time per substep (QUALITY mode)
    real last_substep_dt = 0;
    // last_substep_dt / stability_dt(). > 1 means max_substeps capped the step
    // and the CFL limit was violated: results are then unreliable.
    real cfl_ratio = 0;

private:
    Solver& solver_;
};

}  // namespace sph

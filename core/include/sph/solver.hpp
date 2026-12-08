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
// Walls are boundary particles (Akinci et al. 2012 style): static particles
// with effective mass m_b that count toward fluid density, and push back with
// the fluid particle's own pressure:
//   rho_i      += sum_b m_b W(r_ib)
//   a_pressure += -sum_b m_b p_i/rho_i^2 grad W(r_ib)
//   a_viscous  +=  (mu/rho_i) sum_b m_b (0 - v_i)/rho_i lap W   (no-slip walls)
// handle_bounds() reflection stays as a last-resort backstop only.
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
    const FluidSpec& spec() const { return spec_; }
    const KernelSet& kernels() const { return kernels_; }
    real smoothing_radius() const { return spec_.smoothing_radius; }
    const InteractionState& interaction() const { return interact_; }

    // Mass of one particle of this fluid [kg]: rho0 / (kernel sum over the
    // rest lattice), so a particle inside resting fluid has density exactly rho0.
    // Differs from rho0*V by the kernel's discretization error (~0.4% at the
    // default resolution). Without this, Tait would turn that error into a
    // spurious pressure about as large as the hydrostatic pressure.
    real particle_mass() const { return particle_mass_; }
    // Tait equation of state, clamped at 0 (no tension) [Pa].
    real pressure_from_density(real density) const;
    // Tait stiffness B = rho0 c^2 / gamma [Pa].
    real tait_B() const { return tait_B_; }

    // --- State: structure-of-arrays, indexed by particle id ---
    std::vector<Vec3> positions;
    std::vector<Vec3> velocities;
    std::vector<real> densities;   // [kg/m^3]
    std::vector<real> pressures;   // [Pa], from the last density pass
    std::vector<real> masses;  // per particle, to leave room for multi-fluid
    std::vector<Vec3> prev_positions;  // snapshot for render interpolation
    std::vector<Vec3> xsph_velocity_correction;
    NeighborList neighbors;  // neighbor_indices / neighbor_offsets

    // --- Boundary (wall) particles: static ---
    std::vector<Vec3> boundary_positions;
    std::vector<real> boundary_masses;      // effective mass m_b [kg]
    NeighborList boundary_neighbors;        // per fluid particle: nearby boundary ids

    // --- Sensor probes (sampled during simulation_step at each probe's rate) ---
    ProbeSet probes;
    bool add_probe(const ProbeSpec& spec) { return probes.add(spec); }
    // Samples one probe right now from the current fields (needs a density pass).
    ProbeSample sample_probe(const ProbeSpec& spec) const;
    // Free-surface height of the initial still water (used by HYDROSTATIC references).
    real initial_surface_y() const { return initial_surface_y_; }

    real avDens = 0;
    real density_EWMA = 0;
    real time = 0;  // simulated seconds
    uint64_t step_count = 0;

    // Individual passes, public for testing and instrumentation.
    void rebuild_neighbors();
    void compute_densities();
    void apply_pressure(real dt);
    void apply_viscosity(real dt);
    void compute_xsph();
    void clamp_velocities();
    void attract_repulse_particles(real dt);
    void integrate(real dt);

    int find_closest_particle_to_ray(const Vec3& origin, const Vec3& dir) const;

private:
    void sample_due_probes();
    void process_interaction_queue();
    void handle_bounds(int i);
    void resize_state(size_t n);
    real rand_range(real lo, real hi);

    SimParams params_;
    FluidSpec spec_;
    AccuracyBudget accuracy_;
    KernelSet kernels_;
    // Lattice shared by fluid and walls: point (i,j,k) = lattice_origin_ + s*(i,j,k).
    Vec3 lattice_origin() const;
    void lattice_extent(long long n[3]) const;  // max interior index per axis

    NeighborGrid grid_;
    NeighborGrid boundary_grid_;
    bool boundary_grid_dirty_ = true;
    InteractionQueue interaction_queue_;
    InteractionState interact_;
    std::vector<Vec3> force_scratch_;
    uint64_t rng_state_;
    real particle_mass_ = 0;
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

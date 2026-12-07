#pragma once
// SPH solver: a C++ port of the simulation half of Fluid3D.gd.
//
// simulation_step(dt) is the timing-agnostic kernel (Fluid3D._simulation_step).
// RealtimeDriver wraps it with the CFL substep logic of
// Fluid3D._physics_process. It runs equally well from a render loop, a
// headless CLI, or an HPC batch job.

#include <cstdint>
#include <vector>

#include "sph/fluid_spec.hpp"
#include "sph/interaction.hpp"
#include "sph/kernels.hpp"
#include "sph/neighbors.hpp"
#include "sph/params.hpp"

namespace sph {

struct SimStats {
    int num_particles = 0;
    real avg_density = 0;
    real min_density = 0;
    real max_density = 0;
    real max_speed = 0;
    int min_neighbors = 0;
    real avg_neighbors = 0;
    int max_neighbors = 0;
    int above_domain = 0;  // particles above the box top (no ceiling, so they can escape)
    int non_finite = 0;    // particles with NaN/Inf position or velocity
};

class Solver {
public:
    explicit Solver(const SimParams& params);

    // Fluid3D._generate_water: fills the configured box. Replaces any particles.
    void generate_water();
    // Appends a single particle (for adding volume and for tests).
    int add_particle(const Vec3& position, const Vec3& velocity, real mass);
    void clear_particles();

    // One timing-agnostic step of length dt.
    void simulation_step(real dt);

    void queue_interaction(const Interaction& it) { interaction_queue_.push(it); }

    SimStats compute_stats() const;

    int num_of_particles() const { return static_cast<int>(positions.size()); }
    const SimParams& params() const { return params_; }
    const FluidSpec& spec() const { return spec_; }
    const KernelSet& kernels() const { return kernels_; }
    real smoothing_radius() const { return spec_.smoothing_radius; }
    const InteractionState& interaction() const { return interact_; }

    // --- State: structure-of-arrays, indexed by particle id ---
    std::vector<Vec3> positions;
    std::vector<Vec3> velocities;
    std::vector<real> densities;
    std::vector<real> masses;  // per particle, to leave room for multi-fluid
    std::vector<Vec3> prev_positions;  // snapshot for render interpolation
    std::vector<Vec3> xsph_velocity_correction;
    NeighborList neighbors;  // neighbor_indices / neighbor_offsets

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
    void process_interaction_queue();
    void handle_bounds(int i);
    void resize_state(size_t n);
    real rand_range(real lo, real hi);

    SimParams params_;
    FluidSpec spec_;
    KernelSet kernels_;
    NeighborGrid grid_;
    InteractionQueue interaction_queue_;
    InteractionState interact_;
    std::vector<Vec3> force_scratch_;
    uint64_t rng_state_;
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
    real stability_dt() const;

    void pause() { play_state = PlayState::PAUSED; }
    void resume() { play_state = PlayState::PLAYING; }
    void toggle_pause() { play_state = play_state == PlayState::PLAYING ? PlayState::PAUSED : PlayState::PLAYING; }
    void step(int count = 1) { queued_step_count += count; }

    PlayState play_state = PlayState::PLAYING;
    int queued_step_count = 0;
    real avg_step_time_sec = 0.001;  // EWMA of wall time per substep (QUALITY mode)

private:
    Solver& solver_;
};

}  // namespace sph

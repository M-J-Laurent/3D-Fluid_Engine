#include "sph/solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace sph {

namespace {

uint64_t splitmix64(uint64_t& state) {
    uint64_t z = (state += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

// Uniform [0,1) from 53 random bits. Unlike std::uniform_real_distribution
// this is the same on every compiler, so seeds reproduce on any platform.
real unit_real(uint64_t& state) { return (splitmix64(state) >> 11) * (1.0 / 9007199254740992.0); }

// Deterministic "random" unit vector for two exactly-coincident particles
// (Fluid3D.gd used randf() here, which is neither reproducible nor thread-safe).
Vec3 coincident_direction(int i, int j, uint64_t step) {
    uint64_t s = (static_cast<uint64_t>(i) << 32) ^ static_cast<uint64_t>(j) ^ (step * 0x9E3779B97F4A7C15ull);
    Vec3 d{unit_real(s) - 0.5, unit_real(s) - 0.5, unit_real(s) - 0.5};
    real l = d.length();
    return l > 0 ? d / l : Vec3{1, 0, 0};
}

// Godot smoothstep(from, to, x).
real smoothstep(real from, real to, real x) {
    real t = std::clamp((x - from) / (to - from), real(0), real(1));
    return t * t * (3 - 2 * t);
}

}  // namespace

// ---------------------------------------------------------------------------
// Setup

Solver::Solver(const SimParams& params)
    : params_(params),
      spec_(FluidSpec::water(params.order_of_inacuracy, params.smoothing_rad_mult)),
      kernels_(spec_.smoothing_radius),
      rng_state_(params.seed) {}

real Solver::rand_range(real lo, real hi) { return lo + (hi - lo) * unit_real(rng_state_); }

void Solver::resize_state(size_t n) {
    positions.resize(n);
    velocities.resize(n);
    densities.resize(n);
    masses.resize(n);
    prev_positions.resize(n);
    xsph_velocity_correction.resize(n);
    force_scratch_.resize(n);
}

void Solver::clear_particles() {
    resize_state(0);
    neighbors = {};
}

int Solver::add_particle(const Vec3& position, const Vec3& velocity, real mass) {
    size_t i = positions.size();
    resize_state(i + 1);
    positions[i] = position;
    prev_positions[i] = position;
    velocities[i] = velocity;
    masses[i] = mass;
    densities[i] = 0;
    xsph_velocity_correction[i] = {};
    return static_cast<int>(i);
}

void Solver::generate_water() {
    const real l = params_.boundary_dim.x;  // x
    const real h = params_.boundary_dim.y;  // y (height)
    const real w = params_.boundary_dim.z;  // z
    const Vec3 pos = params_.boundary_pos;
    const real r = spec_.inacurate_radius;

    // Fluid3D: var volume: int = (l * w * h) / 6  (truncated to int)
    const long long volume = static_cast<long long>((l * w * h) / params_.fill_volume_divisor);
    const long long num = volume * spec_.inacurate_molecules_per_CubicMeter;

    clear_particles();
    if (num <= 0) return;

    // Uniform spacing from volume via the cube root (preserves particles per m^3).
    const real total_volume = l * w * h;
    const real spacing = std::cbrt(total_volume / static_cast<real>(num));
    const long long count_x = static_cast<long long>(l / spacing);
    const long long count_y = static_cast<long long>(h / spacing);
    const long long count_z = static_cast<long long>(w / spacing);
    const long long grid_count = std::min(count_x * count_y * count_z, num);
    const long long remainder = num - grid_count;

    resize_state(static_cast<size_t>(num));

    const Vec3 dims{l, h, w};
    const Vec3 start_corner = pos - dims * 0.5 + Vec3{r, r, r};
    const Vec3 usable = dims - Vec3{2 * r, 2 * r, 2 * r};
    const Vec3 actual_spacing{usable.x / std::max<long long>(count_x - 1, 1),
                              usable.y / std::max<long long>(count_y - 1, 1),
                              usable.z / std::max<long long>(count_z - 1, 1)};
    const real jitter = r * 0.05;  // tiny jitter to break symmetry

    long long idx = 0;
    for (long long ix = 0; ix < count_x && idx < grid_count; ++ix)
        for (long long iy = 0; iy < count_y && idx < grid_count; ++iy)
            for (long long iz = 0; iz < count_z && idx < grid_count; ++iz) {
                Vec3 p = start_corner + Vec3{ix * actual_spacing.x, iy * actual_spacing.y, iz * actual_spacing.z};
                p += Vec3{rand_range(-jitter, jitter), rand_range(-jitter, jitter), rand_range(-jitter, jitter)};
                positions[idx++] = p;
            }

    // Remainder goes randomly into the top layer of the box.
    const Vec3 top_edge = pos + Vec3{0, h * 0.5, 0};
    for (long long k = 0; k < remainder; ++k) {
        positions[idx++] = Vec3{top_edge.x + rand_range(-l * 0.5 + r, l * 0.5 - r),
                                top_edge.y - rand_range(r, actual_spacing.y),
                                top_edge.z + rand_range(-w * 0.5 + r, w * 0.5 - r)};
    }

    for (size_t i = 0; i < positions.size(); ++i) {
        velocities[i] = {};
        masses[i] = params_.particle_mass;
        densities[i] = 0;
        prev_positions[i] = positions[i];
        xsph_velocity_correction[i] = {};
    }
}

// ---------------------------------------------------------------------------
// The step kernel (Fluid3D._simulation_step)

void Solver::simulation_step(real dt) {
    process_interaction_queue();
    rebuild_neighbors();
    compute_densities();
    apply_pressure(dt);
    apply_viscosity(dt);
    compute_xsph();
    clamp_velocities();
    attract_repulse_particles(dt);
    integrate(dt);
    time += dt;
    ++step_count;
}

void Solver::rebuild_neighbors() {
    grid_.build(positions, spec_.smoothing_radius);
    build_neighbor_lists(grid_, positions, spec_.smoothing_radius, neighbors);
}

void Solver::compute_densities() {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const real w0 = kernels_.poly6(0);
    real sum = 0;

#pragma omp parallel for schedule(static) reduction(+ : sum)
    for (int i = 0; i < n; ++i) {
        // Own contribution included: an isolated particle must not hit ~0 density.
        real rho = masses[i] * w0;
        const Vec3 pi = positions[i];
        for (int k = off[i]; k < off[i + 1]; ++k) {
            int j = idx[k];
            rho += masses[j] * kernels_.poly6(distance(pi, positions[j]));
        }
        densities[i] = rho;
        sum += rho;
    }
    avDens = n > 0 ? sum / n : 0;
    const real alpha_EWMA = 0.7, beta_EWMA = 1 - alpha_EWMA;
    density_EWMA = beta_EWMA * avDens + alpha_EWMA * density_EWMA;
}

namespace {
inline real density_to_pressure(real density, real target_density, real pressureMultiplier) {
    // Fluid3D._Desnity_to_Pressure: clamped at 0 (no tension).
    real err = (density - target_density) / target_density;
    return std::max(err * pressureMultiplier, real(0));
}
}  // namespace

void Solver::apply_pressure(real dt) {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const real h = spec_.smoothing_radius;
    const real rho0 = params_.target_density;
    const real k = params_.pressureMultiplier;
    const real density_floor = rho0 * 0.1;
    const uint64_t step = step_count;

    // Pressure does not read velocities, so updating in place is order-independent.
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const real di = densities[i];
        if (!(di > 0)) continue;
        const Vec3 pi = positions[i];
        const real pres_i = density_to_pressure(di, rho0, k);
        Vec3 force{};
        for (int kk = off[i]; kk < off[i + 1]; ++kk) {
            const int j = idx[kk];
            const Vec3 diff = positions[j] - pi;
            const real d = diff.length();
            const real d_safe = std::max(d, h * 0.01);
            const Vec3 direction = d > 0.0001 ? diff / d : coincident_direction(i, j, step);
            const real slope = kernels_.spiky_grad(d_safe);
            const real dj = std::max(densities[j], real(0.0001));
            const real shared = 0.5 * (density_to_pressure(dj, rho0, k) + pres_i);  // _Shared_Pressure
            force += direction * (shared * slope * masses[j] / dj);
        }
        const real safe_density = std::max(di, density_floor);
        velocities[i] += force / safe_density * dt;
    }
}

void Solver::apply_viscosity(real dt) {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const real density_floor = params_.target_density * 0.1;

    // Jacobi update: every force uses the same velocity field, then all are
    // applied together. (Fluid3D.gd updated in place, so a particle's result
    // depended on loop order. This version is order-independent and parallel.)
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const Vec3 pi = positions[i];
        const Vec3 vi = velocities[i];
        Vec3 force{};
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            force += (velocities[j] - vi) * (masses[j] * kernels_.visc_laplacian(distance(pi, positions[j])));
        }
        force_scratch_[i] = force * params_.viscocityStrength;
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        if (!(densities[i] > 0)) continue;
        velocities[i] += force_scratch_[i] / std::max(densities[i], density_floor) * dt;
    }
}

void Solver::compute_xsph() {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const real density_floor = params_.target_density * 0.1;
    const real max_correction = params_.velocity_limit * 0.5;
    const real eps = params_.xsph_epsilon;

#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const Vec3 pi = positions[i];
        const Vec3 vi = velocities[i];
        Vec3 c{};
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const real w = kernels_.poly6(distance(pi, positions[j]));
            c += (velocities[j] - vi) * (masses[j] * w / std::max(densities[j], density_floor));
        }
        c *= eps;
        const real mag2 = c.length_squared();
        if (mag2 > max_correction * max_correction) c *= max_correction / std::sqrt(mag2);
        xsph_velocity_correction[i] = c;
    }
}

void Solver::clamp_velocities() {
    const int n = num_of_particles();
    const real lim = params_.velocity_limit;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const real s2 = velocities[i].length_squared();
        if (s2 > lim * lim) velocities[i] *= lim / std::sqrt(s2);  // by magnitude, not per axis
    }
}

void Solver::attract_repulse_particles(real dt) {
    if (!interact_.active) return;
    const int n = num_of_particles();
    const Vec3 target = interact_.target;
    const real radius = spec_.smoothing_radius * params_.interact_radius_mult;
    const real radius_sq = radius * radius;
    const real force_magnitude = interact_.attract ? params_.interact_force : -params_.interact_force;
    const bool is_attract = interact_.attract;
    const real rho0 = params_.target_density;

#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const Vec3 diff = target - positions[i];
        const real d_sq = diff.length_squared();
        if (d_sq >= radius_sq || d_sq < 1e-8) continue;
        const real d = std::sqrt(d_sq);
        const real t = d / radius;
        real falloff = t < 0.7 ? 1.0 : 1.0 - smoothstep(0.7, 1.0, t);  // sharp plateau
        if (is_attract) falloff *= std::clamp(2.0 - densities[i] / rho0, 0.0, 1.0);  // weaker when dense
        velocities[i] += diff / d * (force_magnitude * falloff * dt);
    }
}

void Solver::handle_bounds(int i) {
    Vec3 pos = positions[i];
    Vec3 vel = velocities[i];
    const Vec3 origin = params_.boundary_pos;
    const Vec3 rel = pos - origin;
    const real r = spec_.inacurate_radius;
    const Vec3 limits = params_.boundary_dim * 0.5 - Vec3{r, r, r};
    const real damp = params_.dampMultiplier;

    for (int axis = 0; axis < 3; ++axis) {
        if (axis != 1 && rel[axis] > limits[axis]) {  // no ceiling on y
            const real pen = rel[axis] - limits[axis];
            pos[axis] = origin[axis] + limits[axis] - pen;
            vel[axis] *= -damp;
        } else if (rel[axis] < -limits[axis]) {
            const real pen = -limits[axis] - rel[axis];
            pos[axis] = origin[axis] - limits[axis] + pen;
            vel[axis] *= -damp;
        }
    }
    positions[i] = pos;
    velocities[i] = vel;
}

void Solver::integrate(real dt) {
    const int n = num_of_particles();
    const Vec3 grav_step{0, -params_.gravConstant * dt, 0};
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        handle_bounds(i);
        velocities[i] += grav_step;
        positions[i] += (velocities[i] + xsph_velocity_correction[i]) * dt;
    }
}

// ---------------------------------------------------------------------------
// Interactions

int Solver::find_closest_particle_to_ray(const Vec3& origin, const Vec3& dir) const {
    int closest = -1;
    real closest_dist = std::numeric_limits<real>::infinity();
    for (int i = 0; i < num_of_particles(); ++i) {
        const Vec3 to_origin = origin - positions[i];
        const real dist = to_origin.length();
        if (!(dist > 0)) continue;
        const Vec3 dir_from = to_origin / dist;
        const real error = 0.3 / dist;
        if ((dir_from - dir).length() < error && dist < closest_dist) {
            closest = i;
            closest_dist = dist;
        }
    }
    return closest;
}

void Solver::process_interaction_queue() {
    for (const Interaction& it : interaction_queue_.drain()) {
        switch (it.type) {
            case InteractionType::SELECT_AT_RAY:
                interact_.selectedParticleIDX = find_closest_particle_to_ray(it.ray_origin, it.ray_dir);
                break;
            case InteractionType::CLEAR_SELECTION:
                interact_.selectedParticleIDX = -1;
                break;
            case InteractionType::ATTRACT_REPULSE_START: {
                const int idx = find_closest_particle_to_ray(it.ray_origin, it.ray_dir);
                interact_.attract_repulse_distance =
                    idx != -1 ? distance(positions[idx], it.ray_origin) : 5.0;  // fallback when ray misses
                interact_.active = true;
                interact_.attract = it.attract;
                interact_.target = it.ray_origin - it.ray_dir * interact_.attract_repulse_distance;
                break;
            }
            case InteractionType::ATTRACT_REPULSE_UPDATE:
                if (interact_.active)
                    interact_.target = it.ray_origin - it.ray_dir * interact_.attract_repulse_distance;
                break;
            case InteractionType::ATTRACT_REPULSE_STOP:
                interact_.active = false;
                break;
        }
    }
    // Note: the force itself is applied once, in attract_repulse_particles(),
    // after the velocity clamp. Fluid3D.gd applied it twice per step (here
    // and after the clamp).
}

// ---------------------------------------------------------------------------
// Diagnostics

SimStats Solver::compute_stats() const {
    SimStats s;
    const int n = num_of_particles();
    s.num_particles = n;
    if (n == 0) return s;
    const real top = params_.boundary_pos.y + params_.boundary_dim.y * 0.5;
    real dsum = 0;
    s.min_density = std::numeric_limits<real>::infinity();
    s.max_density = -std::numeric_limits<real>::infinity();
    for (int i = 0; i < n; ++i) {
        const Vec3& p = positions[i];
        const Vec3& v = velocities[i];
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z) || !std::isfinite(v.x) ||
            !std::isfinite(v.y) || !std::isfinite(v.z)) {
            ++s.non_finite;
            continue;
        }
        s.max_speed = std::max(s.max_speed, v.length());
        if (p.y > top) ++s.above_domain;
        dsum += densities[i];
        s.min_density = std::min(s.min_density, densities[i]);
        s.max_density = std::max(s.max_density, densities[i]);
    }
    s.avg_density = dsum / n;
    if (neighbors.neighbor_offsets.size() == static_cast<size_t>(n) + 1) {
        s.min_neighbors = std::numeric_limits<int>::max();
        for (int i = 0; i < n; ++i) {
            const int c = neighbors.count(i);
            s.min_neighbors = std::min(s.min_neighbors, c);
            s.max_neighbors = std::max(s.max_neighbors, c);
        }
        s.avg_neighbors = static_cast<real>(neighbors.neighbor_offsets[n]) / n;
    }
    return s;
}

// ---------------------------------------------------------------------------
// RealtimeDriver (Fluid3D._physics_process)

real RealtimeDriver::stability_dt() const {
    const auto& p = solver_.params();
    return p.cfl_safety * solver_.smoothing_radius() / std::max(p.velocity_limit, real(0.001));
}

int RealtimeDriver::compute_substeps(real delta) const {
    const auto& p = solver_.params();
    int substeps = static_cast<int>(std::ceil(delta / stability_dt()));
    if (p.substep_mode == SubstepMode::QUALITY) {
        const real frame_budget = p.quality_budget_fraction / p.min_fps;
        const int for_fps = static_cast<int>(std::floor(frame_budget / std::max(avg_step_time_sec, real(0.0001))));
        substeps = std::max(substeps, for_fps);
    }
    return std::clamp(substeps, 1, std::max(p.max_substeps, 1));
}

int RealtimeDriver::tick(real delta) {
    int substeps;
    real sub_delta;
    if (play_state == PlayState::PLAYING) {
        substeps = compute_substeps(delta);
        sub_delta = delta / substeps;
    } else {
        if (queued_step_count == 0) return 0;
        substeps = queued_step_count;
        queued_step_count = 0;
        sub_delta = stability_dt();
    }

    solver_.prev_positions = solver_.positions;  // snapshot for interpolation

    for (int s = 0; s < substeps; ++s) {
        const auto t0 = std::chrono::steady_clock::now();
        solver_.simulation_step(sub_delta);
        const real elapsed = std::chrono::duration<real>(std::chrono::steady_clock::now() - t0).count();
        avg_step_time_sec = 0.1 * elapsed + 0.9 * avg_step_time_sec;
    }
    return substeps;
}

}  // namespace sph

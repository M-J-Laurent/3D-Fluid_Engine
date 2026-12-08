#include "sph/solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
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
      rng_state_(params.seed) {
    // Resolve every `auto` accuracy knob from the dial first: the stiffness,
    // time step and damping below depend on it.
    accuracy_ = balance_accuracy(params_, spec_);
    for (const auto& ps : params_.probes) probes.add(ps);
    // Kernel sum over an infinite cubic lattice at the particle spacing
    // (self included). rho = m * lattice_sum must equal rho0 at rest.
    const real s = spec_.particle_spacing;
    const int K = static_cast<int>(std::ceil(spec_.smoothing_radius / s));
    real lattice_sum = 0;
    for (int i = -K; i <= K; ++i)
        for (int j = -K; j <= K; ++j)
            for (int k = -K; k <= K; ++k)
                lattice_sum += kernels_.poly6(s * std::sqrt(real(i * i + j * j + k * k)));
    particle_mass_ = params_.target_density / lattice_sum;
    tait_B_ = params_.target_density * params_.speed_of_sound * params_.speed_of_sound / params_.tait_gamma;
}

real Solver::pressure_from_density(real density) const {
    // Fluid3D._Desnity_to_Pressure, now the Tait equation in pascals.
    const real ratio = density / params_.target_density;
    return std::max(tait_B_ * (std::pow(ratio, params_.tait_gamma) - 1), real(0));
}

real Solver::rand_range(real lo, real hi) { return lo + (hi - lo) * unit_real(rng_state_); }

void Solver::resize_state(size_t n) {
    positions.resize(n);
    velocities.resize(n);
    densities.resize(n);
    pressures.resize(n);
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
    pressures[i] = 0;
    xsph_velocity_correction[i] = {};
    return static_cast<int>(i);
}

Vec3 Solver::lattice_origin() const {
    // Lowest position a particle centre may occupy (handle_bounds keeps centres >= r from walls).
    const real r = spec_.inacurate_radius;
    return params_.boundary_pos - params_.boundary_dim * 0.5 + Vec3{r, r, r};
}

void Solver::lattice_extent(long long n[3]) const {
    const real s = spec_.particle_spacing;
    const real r = spec_.inacurate_radius;
    for (int a = 0; a < 3; ++a)
        n[a] = static_cast<long long>(std::floor((params_.boundary_dim[a] - 2 * r) / s + 1e-9));
}

void Solver::clear_boundary() {
    boundary_positions.clear();
    boundary_masses.clear();
    boundary_neighbors = {};
    boundary_grid_dirty_ = true;
}

void Solver::build_container_walls(int layers) {
    clear_boundary();
    const real s = spec_.particle_spacing;
    if (layers <= 0) layers = static_cast<int>(std::ceil(spec_.smoothing_radius / s));
    const Vec3 o = lattice_origin();
    long long n[3];
    lattice_extent(n);
    // Wall lattice points continue the fluid lattice outward: floor below
    // index 0 in y, side walls outside [0, n] in x and z, up to the box top.
    for (long long ix = -layers; ix <= n[0] + layers; ++ix)
        for (long long iy = -layers; iy <= n[1]; ++iy)
            for (long long iz = -layers; iz <= n[2] + layers; ++iz) {
                const bool inside = ix >= 0 && ix <= n[0] && iy >= 0 && iz >= 0 && iz <= n[2];
                if (inside) continue;
                boundary_positions.push_back(o + Vec3{ix * s, iy * s, iz * s});
                // Same lattice as the fluid, so the same calibrated mass makes a
                // resting wall-adjacent particle see exactly rho0.
                boundary_masses.push_back(particle_mass_);
            }
}

void Solver::generate_water() {
    clear_particles();
    build_container_walls();

    // Each particle owns one lattice cell of volume V = s^3, so particles per
    // m^3 is exactly 1/V everywhere in the fluid. A lattice point is filled
    // only if its whole cell lies inside the fluid block. There are no partial
    // particles, and count * V is the fluid volume actually simulated.
    const real s = spec_.particle_spacing;
    const Vec3 o = lattice_origin();
    long long n[3];
    lattice_extent(n);
    const Vec3 f_lo = params_.fluid_pos - params_.fluid_dim * 0.5;
    const Vec3 f_hi = params_.fluid_pos + params_.fluid_dim * 0.5;
    const real eps = 1e-9;

    long long first[3], last[3];
    for (int a = 0; a < 3; ++a) {
        first[a] = std::max<long long>(0, static_cast<long long>(std::ceil((f_lo[a] - o[a]) / s + 0.5 - eps)));
        last[a] = std::min<long long>(n[a], static_cast<long long>(std::floor((f_hi[a] - o[a]) / s - 0.5 + eps)));
    }
    long long count = 1;
    for (int a = 0; a < 3; ++a) count *= std::max<long long>(0, last[a] - first[a] + 1);
    if (count <= 0) return;
    // Top of the top layer's cells = the free surface of the still water.
    initial_surface_y_ = o.y + last[1] * s + s * 0.5;
    resize_state(static_cast<size_t>(count));

    // Symmetry-breaking jitter, kept tiny: with a stiff equation of state a
    // 1% density error is already ~7% of B in pressure.
    const real jitter = s * 1e-3;
    long long idx = 0;
    for (long long ix = first[0]; ix <= last[0]; ++ix)
        for (long long iy = first[1]; iy <= last[1]; ++iy)
            for (long long iz = first[2]; iz <= last[2]; ++iz) {
                Vec3 p = o + Vec3{ix * s, iy * s, iz * s};
                p += Vec3{rand_range(-jitter, jitter), rand_range(-jitter, jitter), rand_range(-jitter, jitter)};
                positions[idx++] = p;
            }

    for (size_t i = 0; i < positions.size(); ++i) {
        velocities[i] = {};
        masses[i] = particle_mass_;
        densities[i] = 0;
        pressures[i] = 0;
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
    sample_due_probes();  // positions, velocities, densities, pressures all at time t here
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
    if (boundary_positions.empty()) {
        boundary_neighbors.neighbor_indices.clear();
        boundary_neighbors.neighbor_offsets.assign(positions.size() + 1, 0);
        return;
    }
    if (boundary_grid_dirty_) {  // walls are static: bin them once
        boundary_grid_.build(boundary_positions, spec_.smoothing_radius);
        boundary_grid_dirty_ = false;
    }
    build_cross_neighbor_lists(boundary_grid_, boundary_positions, positions, spec_.smoothing_radius,
                               boundary_neighbors);
}

void Solver::compute_densities() {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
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
        for (int k = boff[i]; k < boff[i + 1]; ++k) {
            int b = bidx[k];
            rho += boundary_masses[b] * kernels_.poly6(distance(pi, boundary_positions[b]));
        }
        densities[i] = rho;
        pressures[i] = pressure_from_density(rho);
        sum += rho;
    }
    avDens = n > 0 ? sum / n : 0;
    const real alpha_EWMA = 0.7, beta_EWMA = 1 - alpha_EWMA;
    density_EWMA = beta_EWMA * avDens + alpha_EWMA * density_EWMA;
}

void Solver::apply_pressure(real dt) {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const real h = spec_.smoothing_radius;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const real density_floor = params_.target_density * 0.1;
    const uint64_t step = step_count;

    // Symmetric, momentum-conserving SPH pressure acceleration (Monaghan 1992):
    //   a_i = -sum_j m_j (p_i/rho_i^2 + p_j/rho_j^2) grad_i W   [m/s^2]
    // with grad_i W = spiky_grad * (x_i - x_j)/r = -spiky_grad * direction.
    // Müller et al. (2003) used m_j (p_i + p_j)/(2 rho_j rho_i). That
    // estimates only HALF of grad p (the p_i half sums to ~0 inside the fluid),
    // so water had to sit at ~2x hydrostatic pressure to hold itself up. This
    // form reproduces grad p, and so rho*g*h at rest.
    // Pressure does not read velocities, so updating in place is order-independent.
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const real di = densities[i];
        if (!(di > 0)) continue;
        const Vec3 pi = positions[i];
        const real safe_di = std::max(di, density_floor);
        const real term_i = pressures[i] / (safe_di * safe_di);
        Vec3 acc{};
        for (int kk = off[i]; kk < off[i + 1]; ++kk) {
            const int j = idx[kk];
            const Vec3 diff = positions[j] - pi;
            const real d = diff.length();
            const real d_safe = std::max(d, h * 0.01);
            const Vec3 direction = d > 0.0001 ? diff / d : coincident_direction(i, j, step);
            const real dj = std::max(densities[j], density_floor);
            acc += direction * (masses[j] * (term_i + pressures[j] / (dj * dj)) * kernels_.spiky_grad(d_safe));
        }
        // Walls: mirror the particle's own pressure and density (p_b = p_i, rho_b = rho_i).
        for (int kk = boff[i]; kk < boff[i + 1]; ++kk) {
            const int b = bidx[kk];
            const Vec3 diff = boundary_positions[b] - pi;
            const real d = diff.length();
            const real d_safe = std::max(d, h * 0.01);
            const Vec3 direction = d > 0.0001 ? diff / d : Vec3{0, 1, 0};
            acc += direction * (boundary_masses[b] * 2 * term_i * kernels_.spiky_grad(d_safe));
        }
        velocities[i] += acc * dt;
    }
}

void Solver::apply_viscosity(real dt) {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const real density_floor = params_.target_density * 0.1;
    const real mu = params_.dynamic_viscosity;

    // Müller et al. (2003) eq. 14:  f_i = mu sum_j m_j (v_j - v_i)/rho_j lap W(r_ij)
    // [N/m^3], so a_i = f_i / rho_i [m/s^2]. mu is the real dynamic viscosity in Pa*s.
    // (Fluid3D.gd left out m_j/rho_j and used a tuned strength instead.)
    // Jacobi update: every force uses the same velocity field, then all are
    // applied together. This is order-independent and parallel.
    // Artificial viscosity (Monaghan 1992), a separate numerical term:
    //   a_i += -sum_j m_j Pi_ij grad_i W,  Pi_ij = -alpha c h mu_ij / rho_avg  (approaching pairs only),
    //   mu_ij = h (v_ij . x_ij) / (r^2 + 0.01 h^2)
    // It models dissipation the particle resolution can't capture (sub-particle
    // turbulence and pressure waves) and keeps weakly-compressible SPH stable.
    // It is not water's viscosity. Set artificial_viscosity = 0 to turn it off.
    const real alpha = params_.artificial_viscosity;
    const real c = params_.speed_of_sound;
    const real h = spec_.smoothing_radius;
    auto monaghan = [&](const Vec3& xij, const Vec3& vij, real r, real m_j, real rho_avg) -> Vec3 {
        const real vx = vij.dot(xij);
        if (vx >= 0 || r <= 0) return {};
        const real mu_ij = h * vx / (r * r + 0.01 * h * h);
        const real Pi = -alpha * c * mu_ij / rho_avg;
        return xij * (-m_j * Pi * kernels_.spiky_grad(r) / r);  // -m_j Pi grad_i W
    };

#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const Vec3 pi = positions[i];
        const Vec3 vi = velocities[i];
        const real di = std::max(densities[i], density_floor);
        Vec3 force{};
        Vec3 art_accel{};
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const real dj = std::max(densities[j], density_floor);
            const Vec3 xij = pi - positions[j];
            const real r = xij.length();
            force += (velocities[j] - vi) * (masses[j] / dj * kernels_.visc_laplacian(r));
            if (alpha > 0) art_accel += monaghan(xij, vi - velocities[j], r, masses[j], 0.5 * (di + dj));
        }
        // No-slip walls: wall velocity 0, rho_b mirrored as rho_i.
        for (int k = boff[i]; k < boff[i + 1]; ++k) {
            const int b = bidx[k];
            const Vec3 xib = pi - boundary_positions[b];
            const real r = xib.length();
            force -= vi * (boundary_masses[b] / di * kernels_.visc_laplacian(r));
            if (alpha > 0) art_accel += monaghan(xib, vi, r, boundary_masses[b], di);
        }
        force_scratch_[i] = force * mu + art_accel * di;  // stored as force density [N/m^3]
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
// Probes

ProbeSample Solver::sample_probe(const ProbeSpec& spec) const {
    ProbeSample s;
    s.time = time;
    const real density_floor = params_.target_density * 0.1;
    if (spec.kind == ProbeKind::POINT) {
        const Vec3 x = spec.position;
        const real h = spec_.smoothing_radius;
        real sum_w = 0, rho = 0, p = 0;
        Vec3 v{}, first_moment{};
        auto visit = [&](int j) {
            const Vec3 d = positions[j] - x;
            const real r = d.length();
            if (r >= h) return;
            const real w = masses[j] / std::max(densities[j], density_floor) * kernels_.poly6(r);
            sum_w += w;
            rho += w * densities[j];
            p += w * pressures[j];
            v += velocities[j] * w;
            first_moment += d * w;
            ++s.particles;
        };
        if (neighbors.neighbor_offsets.size() == positions.size() + 1 && !positions.empty()) {
            // The grid was built this substep from the current positions.
            int64_t cx, cy, cz;
            grid_.cell_of(x, cx, cy, cz);
            const auto& ids = grid_.sorted_ids();
            for (int64_t dx = -1; dx <= 1; ++dx)
                for (int64_t dy = -1; dy <= 1; ++dy)
                    for (int64_t dz = -1; dz <= 1; ++dz) {
                        int32_t b, e;
                        if (grid_.find_cell(cx + dx, cy + dy, cz + dz, b, e))
                            for (int32_t k = b; k < e; ++k) visit(ids[k]);
                    }
        } else {
            for (int j = 0; j < num_of_particles(); ++j) visit(j);
        }
        s.coverage = sum_w;
        if (sum_w > 0) {
            s.density = rho / sum_w;   // Shepard normalization
            s.pressure = p / sum_w;
            s.velocity = v / sum_w;
            s.consistency = first_moment.length() / (sum_w * h);
        }
    } else {
        real rho = 0, p = 0;
        Vec3 v{};
        for (int j = 0; j < num_of_particles(); ++j) {
            const Vec3& q = positions[j];
            if (q.x < spec.box_min.x || q.y < spec.box_min.y || q.z < spec.box_min.z || q.x > spec.box_max.x ||
                q.y > spec.box_max.y || q.z > spec.box_max.z)
                continue;
            rho += densities[j];
            p += pressures[j];
            v += velocities[j];
            ++s.particles;
        }
        if (s.particles > 0) {
            s.density = rho / s.particles;
            s.pressure = p / s.particles;
            s.velocity = v / s.particles;
        }
        const Vec3 ext = spec.box_max - spec.box_min;
        const real box_volume = ext.x * ext.y * ext.z;
        s.coverage = box_volume > 0 ? s.particles * spec_.inacurate_CubicMeter_per_molecule / box_volume : 0;
    }
    switch (spec.reference) {
        case ProbeReference::NONE:
            break;
        case ProbeReference::CONSTANT:
            s.has_reference = true;
            s.reference = spec.reference_value;
            break;
        case ProbeReference::HYDROSTATIC:
            // Real water at rest: gauge pressure = rho0 g (depth below the free surface).
            s.has_reference = true;
            s.reference = params_.target_density * params_.gravConstant *
                          std::max(initial_surface_y_ - spec.position.y, real(0));
            break;
    }
    return s;
}

void Solver::sample_due_probes() {
    for (Probe& pr : probes.all()) {
        if (time + 1e-12 < pr.next_sample_time) continue;
        pr.record(sample_probe(pr.spec));
        const real period = pr.spec.sample_rate_hz > 0 ? 1.0 / pr.spec.sample_rate_hz : 0;
        // Advance on a fixed schedule (not from "now") so the rate doesn't drift;
        // if we fell behind (probe added late), restart the schedule from now.
        pr.next_sample_time += period;
        if (pr.next_sample_time <= time) pr.next_sample_time = time + period;
    }
}

// ---------------------------------------------------------------------------
// Diagnostics

SimStats Solver::compute_stats() const {
    SimStats s;
    const int n = num_of_particles();
    s.num_particles = n;
    if (n == 0) return s;
    const real top = params_.boundary_pos.y + params_.boundary_dim.y * 0.5;
    const real rho0 = params_.target_density, g = params_.tait_gamma;
    real dsum = 0, psum = 0;
    s.top_y = -std::numeric_limits<real>::infinity();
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
        psum += pressures[i];
        s.max_pressure = std::max(s.max_pressure, pressures[i]);
        s.min_density = std::min(s.min_density, densities[i]);
        s.max_density = std::max(s.max_density, densities[i]);
        s.kinetic_energy += 0.5 * masses[i] * v.length_squared();
        s.potential_energy += masses[i] * params_.gravConstant * p.y;
        if (densities[i] > rho0) {
            // e(rho) = B [ (rho^(g-1) - rho0^(g-1)) / ((g-1) rho0^g) + 1/rho - 1/rho0 ]
            const real r = densities[i];
            s.internal_energy += masses[i] * tait_B_ *
                                 ((std::pow(r, g - 1) - std::pow(rho0, g - 1)) / ((g - 1) * std::pow(rho0, g)) +
                                  1 / r - 1 / rho0);
        }
        s.top_y = std::max(s.top_y, p.y);
    }
    s.avg_density = dsum / n;
    s.avg_pressure = psum / n;
    s.max_compression = s.max_density / params_.target_density - 1;
    s.mach_number = params_.speed_of_sound > 0 ? s.max_speed / params_.speed_of_sound : 0;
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
    const real h = solver_.smoothing_radius();
    // Acoustic CFL: pressure waves travel at c, particles at up to velocity_limit.
    const real dt_cfl = p.cfl_safety * h / std::max(p.speed_of_sound + p.velocity_limit, real(0.001));
    // Viscous diffusion limit (dt <= 0.125 h^2 / nu). Only binds for very viscous fluids.
    const real nu = p.dynamic_viscosity / p.target_density;
    const real dt_visc = nu > 0 ? 0.125 * h * h / nu : dt_cfl;
    return std::min(dt_cfl, dt_visc);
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

    last_substep_dt = sub_delta;
    cfl_ratio = sub_delta / stability_dt();
    if (cfl_ratio > 1.0 + 1e-9 && solver_.params().debug) {
        std::fprintf(stderr, "RealtimeDriver: substep %.3g s exceeds the stable %.3g s (max_substeps=%d too low)\n",
                     sub_delta, stability_dt(), solver_.params().max_substeps);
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

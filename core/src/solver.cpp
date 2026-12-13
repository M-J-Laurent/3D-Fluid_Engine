#include "sph/solver.hpp"

#include <algorithm>
#include <map>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <tuple>
#ifdef _OPENMP
#include <omp.h>
#endif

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
    particle_mass_ = params_.density_mode == DensityMode::SUMMATION
                         ? params_.target_density / lattice_sum
                         : params_.target_density * spec_.inacurate_CubicMeter_per_molecule;
    tait_B_ = params_.target_density * params_.speed_of_sound * params_.speed_of_sound / params_.tait_gamma;
    params_.max_refine_level = std::clamp(params_.max_refine_level, 0, kMaxRefineLevel);
    adaptive_ = params_.max_refine_level > 0;
    build_volume_anchor_table();
    configure_periodicity();
    build_rest_profile();
}

void Solver::configure_periodicity() {
    // The period along a periodic axis is the fluid lattice length, (n + 1)
    // spacings starting half a spacing before the first lattice point, so the
    // lattice tiles the period exactly (particles per m^3 stays 1/V across the
    // face). Exact while no support reaches its own image: L > 2 h.
    periodic_ = Periodicity{};
    const bool want[3] = {params_.periodic_x, params_.periodic_y, params_.periodic_z};
    if (params_.periodic_y && params_.gravConstant != 0)
        std::fprintf(stderr, "periodic_y with gravity: the water falls forever (meant for gravConstant = 0)\n");
    if (want[0] || want[1] || want[2]) {
        if (adaptive_) {
            std::fprintf(stderr, "periodic boundaries are not supported with adaptive resolution yet: ignored\n");
        } else {
            const real s = spec_.particle_spacing;
            const Vec3 o = lattice_origin();
            long long n[3];
            lattice_extent(n);
            for (int a = 0; a < 3; ++a) {
                if (!want[a]) continue;
                const real L = (n[a] + 1) * s;
                if (!(L > 2 * spec_.smoothing_radius * (1 + 1e-9))) {
                    std::fprintf(stderr, "periodic along %s ignored: period %.3g m is not longer than 2 h = %.3g m\n",
                                 a == 0 ? "x" : (a == 1 ? "y" : "z"), L, 2 * spec_.smoothing_radius);
                    continue;
                }
                periodic_.lo[a] = o[a] - 0.5 * s;
                periodic_.length[a] = L;
            }
        }
    }
    fluid_hash_.set_periodicity(periodic_);
    boundary_hash_.set_periodicity(periodic_);
}

void Solver::build_volume_anchor_table() {
    // A particle at the origin of the cubic lattice (spacing s), with the
    // lattice filled up to layer k (points with vertical index <= k) and empty
    // above: a flat free surface k layers over the particle. For each k, from
    // fully covered down to the particle sitting one layer above the water:
    //   Gamma = sum_j V_j W_ij (self included),  M = sum_j V_j (x_j - x_i) W_ij,
    //   R = |M| / (H Gamma)  (H = kernel support),  F = Gamma / Gamma_full.
    // R and F are both unchanged if the lattice is uniformly stretched (all V
    // scale together), so R identifies how much of the support is cut off by
    // the surface and F is the kernel sum that cut-off alone explains.
    anchor_R_.clear();
    anchor_F_.clear();
    const real s = spec_.particle_spacing, H = spec_.smoothing_radius;
    const real v0 = particle_mass_ / params_.target_density;
    const int n = static_cast<int>(std::ceil(H / s));
    auto layer = [&](int k, real* gamma, real* moment) {
        real g = v0 * kernels_.poly6(0), m = 0;
        for (int a = -n; a <= n; ++a)
            for (int b = -n; b <= n; ++b)
                for (int c = -n; c <= std::min(k, n); ++c) {
                    if (a == 0 && b == 0 && c == 0) continue;
                    const real w = v0 * kernels_.poly6(s * std::sqrt(real(a * a + b * b + c * c)));
                    g += w;
                    m += w * c * s;
                }
        *gamma = g;
        *moment = std::fabs(m);
    };
    real g = 0, m = 0;
    layer(n, &g, &m);
    anchor_full_ = g;
    for (int k = n; k >= -1; --k) {
        layer(k, &g, &m);
        const real R = m / (H * g);
        if (anchor_R_.empty() || R > anchor_R_.back() + 1e-12) {
            anchor_R_.push_back(R);
            anchor_F_.push_back(g / anchor_full_);
        }
    }
}

real Solver::min_smoothing_length() const {
    real h = spec_.smoothing_radius;
    for (real hi : smoothing_lengths) h = std::min(h, hi);
    return h;
}

real Solver::pressure_from_density(real density) const {
    // Fluid3D._Desnity_to_Pressure, now the Tait equation in pascals.
    const real ratio = density / params_.target_density;
    const real p = tait_B_ * (std::pow(std::max(ratio, real(0)), params_.tait_gamma) - 1);
    return params_.density_mode == DensityMode::SUMMATION ? std::max(p, real(0)) : p;
}

real Solver::density_from_pressure(real p) const {
    const real r = std::max(p / tait_B_ + 1, real(1e-6));
    return params_.target_density * std::pow(r, 1 / params_.tait_gamma);
}

// Stratified water: the same Tait law about each particle's own rest density,
// B_i = rho0_i c^2 / gamma (one speed of sound for the whole fluid).
real Solver::pressure_from_density(real density, real rest_density) const {
    const real B = rest_density * params_.speed_of_sound * params_.speed_of_sound / params_.tait_gamma;
    const real p = B * (std::pow(std::max(density / rest_density, real(0)), params_.tait_gamma) - 1);
    return params_.density_mode == DensityMode::SUMMATION ? std::max(p, real(0)) : p;
}

real Solver::density_from_pressure(real p, real rest_density) const {
    const real B = rest_density * params_.speed_of_sound * params_.speed_of_sound / params_.tait_gamma;
    return rest_density * std::pow(std::max(p / B + 1, real(1e-6)), 1 / params_.tait_gamma);
}

void Solver::build_rest_profile() {
    // (y, rho0) from params.density_profile, or from temperature_profile
    // through the water tables (water.hpp) at the preset's salinity.
    rest_profile_.clear();
    if (!params_.density_profile.empty()) {
        rest_profile_ = params_.density_profile;
    } else if (!params_.temperature_profile.empty()) {
        const real S = params_.water == WaterPreset::SEA ? params_.salinity : 0;
        if (params_.water == WaterPreset::CUSTOM)
            std::fprintf(stderr, "temperature_profile with water = CUSTOM: using fresh-water tables\n");
        for (const auto& [y, T] : params_.temperature_profile)
            rest_profile_.emplace_back(y, water_properties(T, S).density);
    }
    std::sort(rest_profile_.begin(), rest_profile_.end());
}

real Solver::rest_density_at(real y) const {
    if (rest_profile_.empty()) return params_.target_density;
    if (y <= rest_profile_.front().first) return rest_profile_.front().second;
    if (y >= rest_profile_.back().first) return rest_profile_.back().second;
    size_t k = 1;
    while (rest_profile_[k].first < y) ++k;
    const auto& a = rest_profile_[k - 1];
    const auto& b = rest_profile_[k];
    return a.second + (y - a.first) / (b.first - a.first) * (b.second - a.second);
}

real Solver::hydrostatic_pressure_at(real y) const {
    // p(y) = g * integral from y to the still surface of rho0(y') dy' (gauge).
    const real top = initial_surface_y_;
    if (y >= top) return 0;
    if (rest_profile_.empty()) return params_.target_density * params_.gravConstant * (top - y);
    const int steps = 400;
    const real dy = (top - y) / steps;
    real sum = 0;
    for (int k = 0; k < steps; ++k) sum += rest_density_at(y + (k + 0.5) * dy);
    return params_.gravConstant * sum * dy;
}

real Solver::rand_range(real lo, real hi) { return lo + (hi - lo) * unit_real(rng_state_); }

void Solver::resize_state(size_t n) {
    positions.resize(n);
    velocities.resize(n);
    densities.resize(n);
    pressures.resize(n);
    masses.resize(n);
    rest_densities.resize(n, params_.target_density);
    prev_positions.resize(n);
    xsph_velocity_correction.resize(n);
    accelerations.resize(n);
    density_rates.resize(n);
    surface_normals_.resize(n);
    particle_ids.resize(n);
    levels.resize(n, 0);
    smoothing_lengths.resize(n, spec_.smoothing_radius);
}

void Solver::clear_particles() {
    resize_state(0);
    neighbors = {};
    next_id_ = 0;
    index_of_id_.clear();
    interact_.selectedParticleIDX = -1;
    interact_.selected_id = -1;
}

int Solver::add_particle(const Vec3& position, const Vec3& velocity, real mass) {
    size_t i = positions.size();
    resize_state(i + 1);
    positions[i] = position;
    prev_positions[i] = position;
    velocities[i] = velocity;
    masses[i] = mass;
    rest_densities[i] = params_.target_density;  // stratified callers overwrite it
    levels[i] = 0;
    smoothing_lengths[i] = spec_.smoothing_radius;
    densities[i] = params_.target_density;  // a sensible start for CONTINUITY; SUMMATION recomputes it
    pressures[i] = 0;
    xsph_velocity_correction[i] = {};
    particle_ids[i] = next_id_++;
    index_of_id_.push_back(static_cast<int32_t>(i));
    return static_cast<int>(i);
}

namespace {
// Reorders v into `order` (new[k] = old[order[k]]).
template <typename T>
void permute(std::vector<T>& v, const std::vector<int32_t>& order, std::vector<T>& scratch) {
    if (v.size() != order.size()) return;
    scratch.resize(v.size());
    for (size_t k = 0; k < order.size(); ++k) scratch[k] = v[order[k]];
    v.swap(scratch);
}
}  // namespace

void Solver::rebuild_id_index() {
    index_of_id_.assign(next_id_, -1);
    for (size_t i = 0; i < particle_ids.size(); ++i) index_of_id_[particle_ids[i]] = static_cast<int32_t>(i);
}

void Solver::sort_particles() {
    // Hash, then physically reorder every per-particle array into the packed
    // list order so neighbours are adjacent in memory (Green 2010, Ihmsen 2011).
    // With the level-keyed hash the memory order follows ITS packed list, so a
    // fine cell's particles are contiguous for the queries that scan them.
    std::vector<int32_t> order;
    if (use_level_hash()) {
        level_hash_.build_levels(positions, levels, smoothing_lengths);
        order = level_hash_.sorted_indices();
    } else {
        fluid_hash_.build(positions, spec_.smoothing_radius);
        order = fluid_hash_.sorted_indices();
    }
    std::vector<Vec3> sv;
    std::vector<real> sr;
    std::vector<uint32_t> su;
    std::vector<uint8_t> sl;
    permute(levels, order, sl);
    permute(smoothing_lengths, order, sr);
    permute(positions, order, sv);
    permute(velocities, order, sv);
    permute(prev_positions, order, sv);
    permute(xsph_velocity_correction, order, sv);
    permute(densities, order, sr);
    permute(pressures, order, sr);
    permute(masses, order, sr);
    permute(rest_densities, order, sr);
    permute(particle_ids, order, su);
    if (use_level_hash()) {
        level_hash_.adopt_sorted_order();
        fluid_hash_.build(positions, spec_.smoothing_radius);  // base grid for probes/merges, new indices
    } else {
        fluid_hash_.adopt_sorted_order();
    }
    rebuild_id_index();
    // Indices changed: re-point the selection by its stable id. (Neighbour
    // lists are rebuilt by the next evaluate().)
    interact_.selectedParticleIDX =
        interact_.selected_id >= 0 ? index_of_id(static_cast<uint32_t>(interact_.selected_id)) : -1;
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
    boundary_pressures.clear();
    boundary_densities.clear();
    boundary_neighbors = {};
    wall_fluid_neighbors = {};
    boundary_hash_ = SpatialHash{};
    boundary_hash_.set_periodicity(periodic_);
    bodies_.clear();
    boundary_body_.clear();
    boundary_velocities_.clear();
    boundary_accels_.clear();
}

int Solver::body_index(const std::string& name) const {
    for (size_t k = 0; k < bodies_.size(); ++k)
        if (bodies_[k].spec.name == name) return static_cast<int>(k);
    return -1;
}

void Solver::add_bodies_to_boundary(int layers) {
    // Each body is sampled on the fluid lattice (so fluid and body particles
    // tile space exactly, like the container walls): every lattice point inside
    // the body down to `layers` spacings deep. Near refine regions (and for
    // moving bodies, everywhere up to max_refine_level) the body also gets one
    // particle set per finer level, like the per-level walls.
    bodies_.clear();
    if (params_.bodies.empty()) return;
    const real s = spec_.particle_spacing;
    const Vec3 o = lattice_origin();
    const real thickness = layers * s;
    for (const BodySpec& spec : params_.bodies) {
        if (static_cast<int>(bodies_.size()) >= kMaxBodies) {
            std::fprintf(stderr, "more than %d bodies: '%s' and later ones ignored\n", kMaxBodies, spec.name.c_str());
            break;
        }
        Body b;
        b.spec = spec;
        b.stats_start = params_.body_stats_start;
        b.x = spec.center;
        b.mass = spec.density * body_volume(spec);
        b.inertia_body = body_unit_inertia(spec) * b.mass;
        b.v = prescribed_velocity(spec, 0);
        b.first = boundary_positions.size();
        const Vec3 e = body_half_extent(spec);
        long long lo[3], hi[3];
        for (int a = 0; a < 3; ++a) {
            lo[a] = static_cast<long long>(std::floor((spec.center[a] - e[a] - o[a]) / s)) - 1;
            hi[a] = static_cast<long long>(std::ceil((spec.center[a] + e[a] - o[a]) / s)) + 1;
        }
        const bool moving = spec.motion != BodyMotion::FIXED;
        for (long long ix = lo[0]; ix <= hi[0]; ++ix)
            for (long long iy = lo[1]; iy <= hi[1]; ++iy)
                for (long long iz = lo[2]; iz <= hi[2]; ++iz) {
                    const Vec3 x = o + Vec3{ix * s, iy * s, iz * s};
                    const int L = moving ? params_.max_refine_level : wall_level_at(x, wall_refine_margin(layers));
                    for (int l = 0; l <= L; ++l) {
                        const int k = 1 << l;
                        for (int a = 0; a < k; ++a)
                            for (int c = 0; c < k; ++c)
                                for (int f = 0; f < k; ++f) {
                                    const Vec3 off = l == 0 ? Vec3{}
                                                            : Vec3{(a + 0.5) / k - 0.5, (c + 0.5) / k - 0.5, (f + 0.5) / k - 0.5} * s;
                                    const Vec3 p = x + off;
                                    const real depth = body_depth(spec, p - spec.center);
                                    if (!(depth > 0) || depth > thickness) continue;
                                    boundary_positions.push_back(p);
                                    boundary_masses.push_back(particle_mass_ / (k * k * k));
                                    boundary_levels_.push_back(static_cast<uint8_t>(l));
                                    boundary_body_.push_back(static_cast<int16_t>(bodies_.size()));
                                    boundary_velocities_.push_back(b.v);
                                    boundary_accels_.push_back(Vec3{});
                                    b.local.push_back(p - spec.center);
                                }
                    }
                }
        b.count = boundary_positions.size() - b.first;
        // Reference point = centroid of the volume the body actually displaces
        // (all base lattice cells inside it, not just the sampled shell). With
        // the nominal centre a lattice-sampled box showed a spurious 15 N m
        // hydrostatic torque.
        Vec3 csum{};
        long long cells = 0;
        for (long long ix = lo[0]; ix <= hi[0]; ++ix)
            for (long long iy = lo[1]; iy <= hi[1]; ++iy)
                for (long long iz = lo[2]; iz <= hi[2]; ++iz) {
                    const Vec3 x = o + Vec3{ix * s, iy * s, iz * s};
                    if (body_depth(spec, x - spec.center) > 0) {
                        csum += x;
                        ++cells;
                    }
                }
        if (cells > 0) {
            b.x = csum / static_cast<real>(cells);
            for (Vec3& l : b.local) l += spec.center - b.x;
        }
        b.x_com = b.x;
        b.v_com = b.v;
        bodies_.push_back(std::move(b));
    }
}

void Solver::place_body_particles(Body& b) {
    for (size_t k = 0; k < b.count; ++k) {
        const size_t idx = b.first + k;
        const Vec3 r = b.R * b.local[k];
        boundary_positions[idx] = b.x + r;
        boundary_velocities_[idx] = b.v + cross(b.w, r);
        boundary_accels_[idx] = b.a + cross(b.alpha, r) + cross(b.w, cross(b.w, r));
    }
}

void Solver::update_bodies(real dt) {
    // Rigid motion, advanced once per step AFTER the fluid step with the
    // forces of the last evaluation (a first-order fluid/body splitting).
    // PRESCRIBED: the towing profile. FREE: Newton-Euler with gravity.
    const Vec3 g{0, -params_.gravConstant, 0};
    compute_body_contacts(dt);  // walls / other bodies, at the positions the step started from
    for (Body& b : bodies_) {
        const Vec3 F = b.force_pressure + b.force_viscous;
        if (time >= b.stats_start) {
            b.force_sum += F * dt;
            b.torque_sum += b.torque * dt;
            b.avg_time += dt;
        }
        if (b.spec.motion == BodyMotion::FIXED) continue;
        if (b.spec.motion == BodyMotion::PRESCRIBED) {
            const Vec3 v1 = prescribed_velocity(b.spec, time + dt);
            b.x += (b.v + v1) * (0.5 * dt);
            b.v = v1;
            b.a = prescribed_acceleration(b.spec, time + dt);
            // Spin about the reference point (centroid) with the mean rate over the step.
            const Vec3 w1 = prescribed_angular_velocity(b.spec, time + dt);
            const Vec3 wm = (b.w + w1) * 0.5;
            const real ang = wm.length() * dt;
            if (ang > 0) {
                const Vec3 k = wm.normalized();
                Mat3 Kx;
                Kx.m[0][1] = -k.z; Kx.m[0][2] = k.y;
                Kx.m[1][0] = k.z;  Kx.m[1][2] = -k.x;
                Kx.m[2][0] = -k.y; Kx.m[2][1] = k.x;
                b.R = (Mat3::identity() + Kx * std::sin(ang) + (Kx * Kx) * (1 - std::cos(ang))) * b.R;
            }
            b.w = w1;
            b.alpha = prescribed_angular_acceleration(b.spec, time + dt);
            b.x_com = b.x + b.R * b.com_local;
            b.v_com = b.v + cross(b.w, b.R * b.com_local);
        } else {  // FREE: Newton-Euler on the centre of mass
            const Vec3 r = b.R * b.com_local;  // reference point -> CoM
            // Fluid force (about the centre -> about the CoM), the external load
            // (at the CoM) and the thruster reactions (about the centre).
            const Vec3 Ft = F + b.thruster_force + b.contact_force;
            const Vec3 torque_com = b.torque + b.thruster_torque + b.contact_torque - cross(r, Ft) + b.external_torque;
            b.a = (Ft + b.external_force) / b.mass + g;
            b.v_com += b.a * dt;
            b.x_com += b.v_com * dt;
            // Euler's equations in the world frame: I_w = R I_b R^T.
            const Mat3 Iw = b.R * b.inertia_body * b.R.transposed();
            Mat3 Iinv;
            b.alpha = Iw.inverse(&Iinv, 1e-300) ? Iinv * (torque_com - cross(b.w, Iw * b.w)) : Vec3{};
            b.w += b.alpha * dt;
            // R <- exp([w dt]) R (Rodrigues), then re-orthonormalize.
            const real ang = b.w.length() * dt;
            if (ang > 0) {
                const Vec3 k = b.w.normalized();
                Mat3 Kx;
                Kx.m[0][1] = -k.z; Kx.m[0][2] = k.y;
                Kx.m[1][0] = k.z;  Kx.m[1][2] = -k.x;
                Kx.m[2][0] = -k.y; Kx.m[2][1] = k.x;
                const Mat3 rot = Mat3::identity() + Kx * std::sin(ang) + (Kx * Kx) * (1 - std::cos(ang));
                b.R = rot * b.R;
                Vec3 c0{b.R.m[0][0], b.R.m[1][0], b.R.m[2][0]}, c1{b.R.m[0][1], b.R.m[1][1], b.R.m[2][1]};
                c0 = c0.normalized();
                c1 = (c1 - c0 * c0.dot(c1)).normalized();
                const Vec3 c2 = cross(c0, c1);
                for (int r = 0; r < 3; ++r) { b.R.m[r][0] = c0[r]; b.R.m[r][1] = c1[r]; b.R.m[r][2] = c2[r]; }
            }
            const Vec3 r1 = b.R * b.com_local;
            b.x = b.x_com - r1;
            b.v = b.v_com - cross(b.w, r1);
        }
        place_body_particles(b);
        boundary_moved_ = true;
    }
}

void Solver::setup_thrusters() {
    // Thruster positions/axes are given in world coordinates at t = 0; one
    // attached to a body is stored in that body's frame (body frame = world
    // axes at t = 0, relative to its centre) and follows it.
    thrusters_.clear();
    const real s = spec_.particle_spacing;
    for (const ThrusterSpec& spec : params_.thrusters) {
        ActuatorDisk t;
        t.spec = spec;
        if (t.spec.thickness <= 0) t.spec.thickness = spec_.smoothing_radius;
        if (!spec.body.empty()) {
            t.body = body_index(spec.body);
            if (t.body < 0)
                std::fprintf(stderr, "thruster '%s': no body named '%s', fixed in space instead\n", spec.name.c_str(),
                             spec.body.c_str());
        }
        if (t.body >= 0) {
            const Body& b = bodies_[t.body];
            t.local_center = b.R.transposed() * (spec.center - b.x);
            t.local_axis = b.R.transposed() * spec.axis;
        }
        t.center = spec.center;
        t.axis = spec.axis;
        if (t.spec.propeller() && t.spec.thrust != 0)
            std::fprintf(stderr, "thruster '%s': propeller curve given, thrust= is ignored (rpm= commands it)\n",
                         spec.name.c_str());
        // Weight of a fully immersed disk, rho0 * integral of the weight
        // function: raised cosine across the thickness integrates to half the
        // thickness; the radial profile (1 inside, smooth edge over one
        // spacing around R) numerically.
        const real R = spec.radius, e = 0.5 * s;
        real area = 0;
        const int nr = 2000;
        const real rmax = R + e, dr = rmax / nr;
        for (int k = 0; k < nr; ++k) {
            const real r = (k + 0.5) * dr;
            area += (1 - smoothstep(R - e, R + e, r)) * 2 * PI * r * dr;
        }
        t.full_weight = params_.target_density * area * 0.5 * t.spec.thickness;
        thrusters_.push_back(t);
    }
}

int Solver::thruster_index(const std::string& name) const {
    for (size_t k = 0; k < thrusters_.size(); ++k)
        if (thrusters_[k].spec.name == name) return static_cast<int>(k);
    return -1;
}

void Solver::set_thruster_rpm(int k, real rpm) {
    if (k < 0 || k >= static_cast<int>(thrusters_.size())) return;
    thrusters_[k].spec.rpm = rpm;
}

void Solver::update_thruster_inflow(real dt) {
    // Advance speed from the disk's measured relative inflow v_d and the thrust
    // it delivered, by momentum theory (v_d = V_a + v_i, T = 2 rho A v_i v_d):
    //   V_a = v_d - T / (2 rho A v_d),
    // filtered over 0.1 s (the per-step sample is noisy; the advance speed of a
    // vehicle changes on much longer scales).
    const real tau = 0.1;
    const real k = std::min(real(1), dt / tau);
    for (ActuatorDisk& t : thrusters_) {
        if (!t.spec.propeller() || t.particles == 0) continue;
        const real A = PI * t.spec.radius * t.spec.radius;
        const real vd = t.inflow;
        real va = vd;
        if (t.thrust_applied > 0 && vd > 1e-6) va = vd - t.thrust_applied / (2 * params_.target_density * A * vd);
        t.advance_speed += (va - t.advance_speed) * k;
    }
}

void Solver::set_thruster(int k, real thrust, real torque) {
    if (k < 0 || k >= static_cast<int>(thrusters_.size())) return;
    thrusters_[k].spec.thrust = thrust;
    thrusters_[k].spec.torque = torque;
}

void Solver::apply_sponges() {
    // Numerical beach (see params.sponges): a = -S xi^2 v inside each box, xi
    // from 0 at the entry face to 1 at the far face. Smooth in position (zero
    // at the entry), linear in velocity, so it sits inside every integrator.
    if (params_.sponges.empty()) return;
    const int n = num_of_particles();
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;
        const Vec3 x = positions[i];
        real damp = 0;
        for (const auto& sp : params_.sponges) {
            if (x.x < sp.lo.x || x.x > sp.hi.x || x.y < sp.lo.y || x.y > sp.hi.y || x.z < sp.lo.z || x.z > sp.hi.z)
                continue;
            const real len = sp.hi[sp.axis] - sp.lo[sp.axis];
            if (!(len > 0)) continue;
            real xi = (x[sp.axis] - sp.lo[sp.axis]) / len;
            if (sp.sign < 0) xi = 1 - xi;
            damp += sp.strength * xi * xi;
        }
        if (damp > 0) accelerations[i] -= velocities[i] * damp;
    }
}

void Solver::apply_thrusters() {
    // Actuator disk (see thrusters.hpp). For each fluid particle in the disk:
    //   w = (1 + cos(pi a / t)) / 2 * (1 - smoothstep(R - s/2, R + s/2, r))
    // (a: axial offset, |a| < t = half thickness; r: radial distance), then
    //   accel_i = -axis T w_i / sum_j m_j w_j          (sum m a = -T axis exactly)
    //   accel_i += e_theta Q w_i r_i / sum_j m_j w_j r_j^2   (torque Q exactly)
    // T and Q scale with the immersed share of the disk (sum m w / full weight,
    // saturating at 90% so particle-sampling noise doesn't modulate a submerged
    // thruster). The body gets the exact reaction.
    for (Body& b : bodies_) b.thruster_force = b.thruster_torque = Vec3{};
    if (thrusters_.empty()) return;
    const real s = spec_.particle_spacing;
    std::vector<int> in;
    std::vector<real> wt;
    for (ActuatorDisk& t : thrusters_) {
        t.velocity = Vec3{};
        if (t.body >= 0) {
            const Body& b = bodies_[t.body];
            t.center = b.x + b.R * t.local_center;
            t.axis = (b.R * t.local_axis).normalized();
            t.velocity = b.v + cross(b.w, t.center - b.x);
        }
        real thrust_cmd = t.spec.thrust, torque_cmd = t.spec.torque;
        if (t.spec.propeller()) {
            // Open-water curves at the filtered advance ratio (see thrusters.hpp).
            const real n = t.spec.rpm / 60, D = 2 * t.spec.radius;
            const PropellerCurve::Point pt = t.spec.propeller_curve.evaluate(params_.target_density, D, n, t.advance_speed);
            t.J = pt.J;
            t.KT = pt.KT;
            t.KQ = pt.KQ;
            thrust_cmd = pt.thrust;
            torque_cmd = pt.torque;
            t.power = 2 * PI * std::fabs(n) * std::fabs(torque_cmd);
            t.efficiency = t.KQ > 0 ? t.J * t.KT / (2 * PI * t.KQ) : 0;
        }
        const real R = t.spec.radius, e = 0.5 * s, th = 0.5 * t.spec.thickness;
        const real reach = std::sqrt((R + e) * (R + e) + th * th);
        in.clear();
        wt.clear();
        real sw = 0, sv = 0;
        Vec3 swr{};  // weighted radial offset sum (swirl centroid)
        auto visit = [&](int32_t i) {
            if (!act(i)) return;  // multirate mid substep: inactive particles keep their derivatives
            const Vec3 d = pv(positions[i], t.center);
            const real a = d.dot(t.axis);
            if (std::fabs(a) >= th) return;
            const real r = (d - t.axis * a).length();
            const real w = 0.5 * (1 + std::cos(PI * a / th)) * (1 - smoothstep(R - e, R + e, r));
            if (w <= 0) return;
            in.push_back(i);
            wt.push_back(w);
            sw += masses[i] * w;
            swr += (d - t.axis * a) * (masses[i] * w);
            sv += masses[i] * w * (velocities[i] - t.velocity).dot(t.axis * -1);  // relative to the disk
        };
        if (fluid_hash_.size() == positions.size())
            fluid_hash_.for_each_near(t.center, reach, positions, visit);
        else
            for (int i = 0; i < num_of_particles(); ++i) visit(i);
        t.particles = static_cast<int>(in.size());
        t.immersion = t.full_weight > 0 ? std::min(real(1), sw / (0.9 * t.full_weight)) : 0;
        t.inflow = sw > 0 ? sv / sw : 0;
        t.thrust_applied = thrust_cmd * t.immersion;
        t.torque_applied = torque_cmd * t.immersion;
        if (!(sw > 0)) continue;
        // Swirl radii from the weighted centroid of the sampled particles, so
        // the tangential forces sum to exactly zero (pure torque) whatever the
        // particle arrangement; the torque about the axis is then exactly Q.
        const Vec3 rc = swr / sw;
        real swr2 = 0;
        if (t.torque_applied != 0)
            for (size_t k = 0; k < in.size(); ++k) {
                const Vec3 d = pv(positions[in[k]], t.center);
                const Vec3 rv = d - t.axis * d.dot(t.axis) - rc;
                swr2 += masses[in[k]] * wt[k] * rv.length_squared();
            }
        for (size_t k = 0; k < in.size(); ++k) {
            const int i = in[k];
            Vec3 acc = t.axis * (-t.thrust_applied * wt[k] / sw);
            if (swr2 > 0) {
                const Vec3 d = pv(positions[i], t.center);
                const Vec3 rv = d - t.axis * d.dot(t.axis) - rc;
                acc += cross(t.axis, rv) * (t.torque_applied * wt[k] / swr2);  // |axis x rv| = |rv|
            }
            accelerations[i] += acc;
        }
        if (t.body >= 0) {
            Body& b = bodies_[t.body];
            const Vec3 F = t.axis * t.thrust_applied;
            b.thruster_force += F;
            b.thruster_torque += cross(t.center - b.x, F) - t.axis * t.torque_applied;
        }
    }
}

void Solver::set_body_load(int k, const Vec3& force, const Vec3& torque) {
    if (k < 0 || k >= static_cast<int>(bodies_.size())) return;
    bodies_[k].external_force = force;
    bodies_[k].external_torque = torque;
}

void Solver::set_body_mass_properties(int k, real mass, const Vec3& com_local, const Mat3& inertia_about_com) {
    // The first call places the CoM inside the body as it stands. Later calls
    // are internal mass moves (a vehicle's trim weight): the CoM stays where it
    // is in the world and the hull shifts around it (momentum conserved).
    if (k < 0 || k >= static_cast<int>(bodies_.size()) || !(mass > 0)) return;
    Body& b = bodies_[k];
    b.mass = mass;
    b.inertia_body = inertia_about_com;
    if (!b.mass_set) {
        b.com_local = com_local;
        b.x_com = b.x + b.R * com_local;
        b.v_com = b.v + cross(b.w, b.R * com_local);
        b.mass_set = true;
        return;
    }
    b.com_local = com_local;
    const Vec3 r = b.R * com_local;
    b.x = b.x_com - r;
    b.v = b.v_com - cross(b.w, r);
    place_body_particles(b);
    boundary_moved_ = true;
}

void Solver::collect_body_forces() {
    const size_t nb = bodies_.size();
    for (size_t k = 0; k < nb; ++k) {
        Body& b = bodies_[k];
        b.force_pressure = b.force_viscous = b.torque = Vec3{};
        for (int t = 0; t < body_threads_; ++t) {
            const size_t base = (static_cast<size_t>(t) * nb + k) * 3;
            b.force_pressure += body_tls_[base];
            b.force_viscous += body_tls_[base + 1];
            b.torque += body_tls_[base + 2];
        }
    }
}

real Solver::wall_refine_margin(int layers) const {
    // Fine wall sets reach this far beyond each refine region (wall_level_at).
    if (layers <= 0) layers = static_cast<int>(std::ceil(spec_.smoothing_radius / spec_.particle_spacing));
    return layers * spec_.particle_spacing + spec_.smoothing_radius;
}

int Solver::wall_view_level(const Vec3& x, int level) const {
    // The finest wall set <= level that covers this particle's whole support:
    // fine walls exist for wall points within wall_refine_margin of a region,
    // so a particle within (margin - h0 - s0) of it has them all inside h0.
    if (level <= 0 || boundary_levels_.empty()) return 0;
    const real cover = wall_refine_margin(0) - spec_.smoothing_radius - spec_.particle_spacing;
    return std::min(level, wall_level_at(x, cover));
}

int Solver::wall_level_at(const Vec3& x, real margin) const {
    // Finest refine-region level whose box, grown by margin, contains x.
    int l = 0;
    if (params_.max_refine_level <= 0) return 0;
    for (const auto& r : params_.refine_regions)
        if (x.x >= r.lo.x - margin && x.y >= r.lo.y - margin && x.z >= r.lo.z - margin && x.x <= r.hi.x + margin &&
            x.y <= r.hi.y + margin && x.z <= r.hi.z + margin)
            l = std::max(l, r.level);
    return std::min(l, params_.max_refine_level);
}

void Solver::build_container_walls(int layers) {
    clear_boundary();
    const real s = spec_.particle_spacing;
    if (layers <= 0) layers = static_cast<int>(std::ceil(spec_.smoothing_radius / s));
    const Vec3 o = lattice_origin();
    long long n[3];
    lattice_extent(n);
    std::vector<uint8_t> levels_tmp;
    // Wall lattice points continue the fluid lattice outward: floor below
    // index 0 in y, side walls outside [0, n] in x and z, up to the box top.
    // Periodic axes have no walls on their faces: the floor (and the other
    // walls) just span the period, and pairs across the face use the image.
    const long long px = periodic_.length[0] > 0 ? 0 : layers, pz = periodic_.length[2] > 0 ? 0 : layers;
    const long long py = periodic_.length[1] > 0 ? 0 : layers;
    for (long long ix = -px; ix <= n[0] + px; ++ix)
        for (long long iy = -py; iy <= n[1]; ++iy)
            for (long long iz = -pz; iz <= n[2] + pz; ++iz) {
                const bool inside = ix >= 0 && ix <= n[0] && iy >= 0 && iz >= 0 && iz <= n[2];
                if (inside) continue;
                const Vec3 x = o + Vec3{ix * s, iy * s, iz * s};
                // One complete wall per resolution level. The base wall is
                // everywhere (same lattice and mass as the fluid, so a resting
                // wall-adjacent particle sees exactly rho0). Near refine regions
                // the wall is ALSO sampled at each finer level l (8^l children
                // on the fine lattice, mass m/8^l, like fluid splitting). A fluid
                // particle sees only the wall set of its own level (wall_view_
                // level), so coarse fluid keeps exactly the uniform calibration
                // and fine fluid sees a wall on its own lattice. (A single mixed
                // wall pushed coarse fluid next to fine walls at up to 0.4 g.)
                const int L = wall_level_at(x, wall_refine_margin(layers));
                for (int l = 0; l <= L; ++l) {
                    const int k = 1 << l;
                    for (int a = 0; a < k; ++a)
                        for (int c = 0; c < k; ++c)
                            for (int e = 0; e < k; ++e) {
                                const Vec3 off = l == 0 ? Vec3{}
                                                        : Vec3{(a + 0.5) / k - 0.5, (c + 0.5) / k - 0.5, (e + 0.5) / k - 0.5} * s;
                                boundary_positions.push_back(x + off);
                                boundary_masses.push_back(particle_mass_ / (k * k * k));
                                levels_tmp.push_back(static_cast<uint8_t>(l));
                            }
                }
            }
    // Walls are static: hash and pack them once.
    boundary_hash_.build(boundary_positions, spec_.smoothing_radius);
    const std::vector<int32_t> order = boundary_hash_.sorted_indices();
    std::vector<Vec3> sv;
    std::vector<real> sr;
    permute(boundary_positions, order, sv);
    permute(boundary_masses, order, sr);
    std::vector<uint8_t> sl;
    permute(levels_tmp, order, sl);
    boundary_levels_ = levels_tmp;
    boundary_hash_.adopt_sorted_order();
    boundary_pressures.assign(boundary_positions.size(), 0);
    boundary_densities.assign(boundary_positions.size(), params_.target_density);
    boundary_body_.assign(boundary_positions.size(), -1);
    boundary_velocities_.assign(boundary_positions.size(), Vec3{});
    boundary_accels_.assign(boundary_positions.size(), Vec3{});
    add_bodies_to_boundary(layers);
    setup_thrusters();
    boundary_pressures.assign(boundary_positions.size(), 0);
    boundary_densities.assign(boundary_positions.size(), params_.target_density);
    boundary_base_masses = boundary_masses;
    boundary_h_.resize(boundary_positions.size());
    for (size_t b = 0; b < boundary_h_.size(); ++b) boundary_h_[b] = smoothing_length_of_level(boundary_levels_[b]);
    if (!bodies_.empty()) boundary_hash_.build(boundary_positions, spec_.smoothing_radius);  // walls stay packed first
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
                bool solid = false;  // the lattice cell belongs to a body
                for (const BodySpec& b : params_.bodies) solid = solid || body_depth(b, p - b.center) > 0;
                if (solid) continue;
                p += Vec3{rand_range(-jitter, jitter), rand_range(-jitter, jitter), rand_range(-jitter, jitter)};
                positions[idx++] = p;
            }
    resize_state(static_cast<size_t>(idx));

    for (size_t i = 0; i < positions.size(); ++i) {
        velocities[i] = {};
        // Stratified water: each particle's rest density from its height; the
        // mass scales with it (same lattice volume per particle).
        rest_densities[i] = rest_density_at(positions[i].y);
        masses[i] = particle_mass_ * rest_densities[i] / params_.target_density;
        // CONTINUITY: start in hydrostatic equilibrium (p = g * integral of rho0
        // over the depth, and the matching density) instead of uncompressed
        // water that has to slump and ring before it settles. SUMMATION
        // recomputes density every step anyway.
        pressures[i] = hydrostatic_pressure_at(positions[i].y);
        densities[i] = density_from_pressure(pressures[i], rest_densities[i]);
        prev_positions[i] = positions[i];
        xsph_velocity_correction[i] = {};
        particle_ids[i] = static_cast<uint32_t>(i);
    }
    next_id_ = static_cast<uint32_t>(positions.size());
    rebuild_id_index();
}

// ---------------------------------------------------------------------------
// The step (Fluid3D._simulation_step): interactions, then one integrator step.

void Solver::simulation_step(real dt) {
    // Multirate (adaptive resolution), a block time step in symplectic-Euler
    // form: macro step = 2 substeps. Coarse particles away from finer ones and
    // from bodies get their whole kick a*2dt at the synchronisation substep and
    // are then only drifted (positions with their kicked velocity, density with
    // the rate computed from it) through both halves: exactly symplectic Euler
    // with step 2dt, stable when 2dt is within their CFL limit, i.e. while the
    // finest h <= h0/2. Everyone else (fine particles, the interface band,
    // particles next to bodies) does ordinary symplectic Euler every substep;
    // on the mid substep only they are re-evaluated.
    // (A first version reused stale accelerations for the second half instead;
    // that is not symplectic and diverged after ~2.5 s.)
    const bool mid = mr_pending_mid_ && next_active_.size() == static_cast<size_t>(num_of_particles());
    const bool sync_multirate = !mid && params_.multirate && adaptive_ &&
                                params_.integrator == Integrator::SYMPLECTIC_EULER &&
                                params_.density_mode == DensityMode::CONTINUITY &&
                                min_smoothing_length() <= 0.5 * spec_.smoothing_radius * (1 + 1e-6);
    process_interaction_queue();
    mr_mode_ = mid ? 2 : (sync_multirate ? 1 : 0);
    if (!mid) {
        active_.clear();
        if (adaptive_) apply_refinement(dt);  // split/merge between steps, never mid-integrator
        sort_particles();  // packed list: reorder by cell once per substep (never mid-integrator)
    } else {
        active_ = next_active_;
        last_inactive_ = static_cast<int>(std::count(active_.begin(), active_.end(), 0));
    }
    switch (params_.integrator) {
        case Integrator::SYMPLECTIC_EULER: step_symplectic_euler(dt); break;
        case Integrator::VERLET: step_verlet(dt); break;
        case Integrator::RK4: step_rk4(dt); break;
    }
    finish_step();
    if (!thrusters_.empty()) update_thruster_inflow(dt);
    if (!bodies_.empty()) update_bodies(dt);
    mr_pending_mid_ = mr_mode_ == 1;  // a sync substep is always followed by its mid substep
    active_.clear();
    if (mr_mode_ == 0) next_active_.clear();
    mr_mode_ = 0;
    time += dt;
    ++step_count;
}

void Solver::mark_multirate_active() {
    // After a full step (neighbour lists from its evaluation, same indices):
    // active = finer than base, or has a finer neighbour, or h still relaxing,
    // or touches a body.
    const int n = num_of_particles();
    next_active_.assign(n, 1);
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    if (off.size() != static_cast<size_t>(n) + 1) return;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const bool walls = boff.size() == static_cast<size_t>(n) + 1;
    const real h0 = spec_.smoothing_radius;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        bool a = levels[i] > 0 || smoothing_lengths[i] < 0.999 * h0;
        for (int k = off[i]; !a && k < off[i + 1]; ++k) a = levels[idx[k]] > 0;
        if (walls)
            for (int k = boff[i]; !a && k < boff[i + 1]; ++k) a = boundary_body_[bidx[k]] >= 0;
        next_active_[i] = a ? 1 : 0;
    }
}

void Solver::evaluate() {
    rebuild_neighbors();
    if (params_.density_mode == DensityMode::SUMMATION) compute_densities();
    else compute_pressures();
    compute_wall_pressures();
    compute_kernel_correction();
    compute_particle_shifting();
    if (params_.max_refine_level > 0 && params_.refine_activity > 0) compute_activity();
    clear_derivatives();
    add_pressure_acceleration();
    add_viscous_acceleration();
    add_surface_tension_acceleration();
    add_vorticity_confinement();
    add_body_acceleration();
    apply_thrusters();
    apply_sponges();
    attract_repulse_particles();
    add_wall_repulsion();
    add_body_repulsion();
    if (params_.density_mode == DensityMode::CONTINUITY) compute_density_rates();
    compute_xsph();
    if (!bodies_.empty()) collect_body_forces();
}

// 1st order symplectic Euler: kick v with a(x, rho), then advance x AND rho
// with the NEW velocity. In CONTINUITY mode density is a state variable that
// oscillates against velocity (sound waves). Updating both from the old
// values is forward Euler on an undamped oscillator, which always blows up.
void Solver::step_symplectic_euler(real dt) {
    evaluate();
    sample_due_probes();  // state and fields at time t
    const int n = num_of_particles();
    const bool cont = params_.density_mode == DensityMode::CONTINUITY;
    if (mr_mode_ == 1) mark_multirate_active();  // who is coarse for this macro step
    // Kick: multirate sync -> coarse particles 2 dt, others dt; mid -> others only.
    const char* fine = mr_mode_ != 0 ? next_active_.data() : nullptr;
    const int mode = mr_mode_;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        real k = dt;
        if (fine && !fine[i]) k = mode == 1 ? 2 * dt : 0;
        velocities[i] += accelerations[i] * k;
    }
    if (cont) {
        compute_density_rates();  // with the kicked velocities (positions unchanged: neighbours still valid)
#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) densities[i] += density_rates[i] * dt;
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) positions[i] += (velocities[i] + xsph_velocity_correction[i]) * dt;
}

// 2nd order Stormer-Verlet, kick-drift-kick, made second order for the parts
// of SPH that plain velocity Verlet assumes away (measured 2026-12-07: those
// pinned it at order 1.0):
//  - velocity-dependent forces (viscosity, artificial viscosity): the second
//    force is evaluated at a PREDICTED end velocity v_n + dt a_n, not at
//    v_half (that error is O(dt) in the kick -> first order overall);
//  - XSPH (part of dx/dt, depends on x): trapezoid over the drift,
//    (X(x_n, v_half) + X(x_n+1, v_half)) / 2;
//  - continuity density (d rho/dt depends on x): trapezoid over the drift
//    with the half-step velocity, so rho still moves with the kicked
//    velocity (the symplectic ordering CONTINUITY needs to stay stable).
// Cost: 2 force evaluations + 2 cheap XSPH/density-rate passes per step.
void Solver::step_verlet(real dt) {
    const int n = num_of_particles();
    const bool cont = params_.density_mode == DensityMode::CONTINUITY;
    const real half = 0.5 * dt;
    evaluate();  // a(x_n, v_n, rho_n)
    sample_due_probes();
    rho0_ = densities;  // rho_n
    v0_.resize(n);      // v_half
    kx_.resize(n);      // X(x_n, v_half)
    krho_.resize(n);    // D(x_n, v_half)
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) velocities[i] += accelerations[i] * half;  // kick
    v0_ = velocities;
    compute_xsph();  // at (x_n, v_half): positions unchanged, neighbours valid
    kx_ = xsph_velocity_correction;
    if (cont) {
        compute_density_rates();
        krho_ = density_rates;
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        positions[i] += (v0_[i] + kx_[i]) * dt;                  // drift (predictor)
        if (cont) densities[i] = rho0_[i] + krho_[i] * dt;       // rho predictor
        velocities[i] = v0_[i] + accelerations[i] * half;         // predicted v_n+1 for v-dependent forces
    }
    evaluate();  // a(x_n+1, v_pred, rho_pred); neighbours now at x_n+1
    std::vector<Vec3> a1 = accelerations;
    velocities = v0_;  // trapezoid corrections use the half-step velocity
    compute_xsph();
    if (cont) compute_density_rates();
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        positions[i] += (xsph_velocity_correction[i] - kx_[i]) * half;  // XSPH trapezoid
        if (cont) densities[i] = rho0_[i] + (krho_[i] + density_rates[i]) * half;  // rho trapezoid
        velocities[i] = v0_[i] + a1[i] * half;  // kick
    }
}

// Classic 4th order Runge-Kutta on (x, v, rho).
void Solver::step_rk4(real dt) {
    const int n = num_of_particles();
    const bool cont = params_.density_mode == DensityMode::CONTINUITY;
    x0_ = positions;
    v0_ = velocities;
    rho0_ = densities;
    kx_.assign(n, Vec3{});
    kv_.assign(n, Vec3{});
    krho_.assign(n, 0);
    const real weight[4] = {1, 2, 2, 1};
    const real next_c[4] = {0.5, 0.5, 1.0, 0.0};  // where stage s+1 is evaluated
    for (int s = 0; s < 4; ++s) {
        evaluate();
        if (s == 0) sample_due_probes();
        const real w = weight[s], c = next_c[s];
#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            const Vec3 dx = velocities[i] + xsph_velocity_correction[i];
            const Vec3 dv = accelerations[i];
            const real drho = cont ? density_rates[i] : 0;
            kx_[i] += dx * w;
            kv_[i] += dv * w;
            krho_[i] += drho * w;
            if (s < 3) {  // state for the next stage, from this stage's derivative
                positions[i] = x0_[i] + dx * (c * dt);
                velocities[i] = v0_[i] + dv * (c * dt);
                if (cont) densities[i] = rho0_[i] + drho * (c * dt);
            }
        }
    }
    const real k = dt / 6;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        positions[i] = x0_[i] + kx_[i] * k;
        velocities[i] = v0_[i] + kv_[i] * k;
        if (cont) densities[i] = rho0_[i] + krho_[i] * k;
    }
}

void Solver::finish_step() {
    // Both are non-smooth safety nets applied OUTSIDE the integrator: if they
    // fire in normal operation they cap every integrator at first order. Count them.
    const int n = num_of_particles();
    const real lim = params_.velocity_limit;
    int clamped = 0, bounced = 0;
#pragma omp parallel for schedule(static) reduction(+ : clamped, bounced)
    for (int i = 0; i < n; ++i) {
        if (velocities[i].length_squared() > lim * lim) ++clamped;
        if (handle_bounds(i)) ++bounced;  // backstop only; walls are boundary particles
        if (periodic_.any()) {
            // Leaving through a periodic face = re-entering at the other one. An
            // exact symmetry of the equations (pairs use the minimum image), so
            // unlike the backstop it doesn't touch the integration order.
            const Vec3 w = periodic_.wrap(positions[i]);
            prev_positions[i] += w - positions[i];  // keep the render interpolation continuous
            positions[i] = w;
        }
    }
    clamp_velocities();
    last_clamp_hits = clamped;
    last_backstop_hits = bounced;
    total_clamp_hits += clamped;
    total_backstop_hits += bounced;
}

void Solver::rebuild_neighbors() {
    // Re-hash at the current positions (no reorder: integrators hold per-index
    // stage data mid-step). Cheap: O(N) counting sort.
    // Cell size = the base (largest) h, so every pair with r < h_ij is found.
    const real h0 = spec_.smoothing_radius;
    const bool adaptive = params_.max_refine_level > 0;
    fluid_hash_.build(positions, h0);
    if (use_level_hash()) {
        level_hash_.build_levels(positions, levels, smoothing_lengths);
        build_neighbor_lists_leveled(level_hash_, positions, smoothing_lengths, neighbors);
    } else if (adaptive) {
        build_neighbor_lists_variable(fluid_hash_, positions, smoothing_lengths, h0, neighbors,
                                      active_.empty() ? nullptr : &active_);
    } else {
        build_neighbor_lists(fluid_hash_, positions, h0, neighbors);
    }
    if (boundary_moved_) {  // moving bodies: re-hash the boundary set (walls stay packed first)
        boundary_hash_.build(boundary_positions, h0);
        boundary_moved_ = false;
    }
    if (boundary_positions.empty()) {
        boundary_neighbors.neighbor_indices.clear();
        boundary_neighbors.neighbor_offsets.assign(positions.size() + 1, 0);
        return;
    }
    if (adaptive) {  // pair iff r < h_i (see KW) and b belongs to the wall set i sees
        const int nf = num_of_particles();
        wall_view_.resize(nf);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < nf; ++i) wall_view_[i] = static_cast<uint8_t>(wall_view_level(positions[i], levels[i]));
        build_cross_neighbor_lists_query_radius(boundary_hash_, boundary_positions, positions, smoothing_lengths,
                                                boundary_neighbors, &boundary_levels_, &wall_view_,
                                                active_.empty() ? nullptr : &active_);
    }
    else
        build_cross_neighbor_lists(boundary_hash_, boundary_positions, positions, h0, boundary_neighbors);
}

void Solver::compute_densities() {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    real sum = 0;

#pragma omp parallel for schedule(static) reduction(+ : sum)
    for (int i = 0; i < n; ++i) {
        // Own contribution included: an isolated particle must not hit ~0 density.
        real rho = masses[i] * K(i, i).poly6(0);
        const Vec3 pi = positions[i];
        for (int k = off[i]; k < off[i + 1]; ++k) {
            int j = idx[k];
            rho += masses[j] * K(i, j).poly6(pv(pi, positions[j]).length());
        }
        if (boff.size() == static_cast<size_t>(n) + 1)
            for (int k = boff[i]; k < boff[i + 1]; ++k) {
                int b = bidx[k];
                rho += boundary_masses[b] * KW(i, b).poly6(pv(pi, boundary_positions[b]).length());
            }
        densities[i] = rho;
        pressures[i] = pressure_from_density(rho, rest_densities[i]);
        sum += rho;
    }
    avDens = n > 0 ? sum / n : 0;
    const real alpha_EWMA = 0.7, beta_EWMA = 1 - alpha_EWMA;
    density_EWMA = beta_EWMA * avDens + alpha_EWMA * density_EWMA;
}

void Solver::compute_pressures() {
    const int n = num_of_particles();
    real sum = 0;
#pragma omp parallel for schedule(static) reduction(+ : sum)
    for (int i = 0; i < n; ++i) {
        pressures[i] = pressure_from_density(densities[i], rest_densities[i]);
        sum += densities[i];
    }
    avDens = n > 0 ? sum / n : 0;
    const real alpha_EWMA = 0.7, beta_EWMA = 1 - alpha_EWMA;
    density_EWMA = beta_EWMA * avDens + alpha_EWMA * density_EWMA;
}

void Solver::compute_wall_pressures() {
    const size_t nb = boundary_positions.size();
    if (nb == 0) return;
    boundary_pressures.resize(nb, 0);
    boundary_densities.resize(nb, params_.target_density);
    boundary_noslip_velocities_.resize(nb);
    if (params_.wall_pressure == WallPressureMode::MIRROR) {  // mirrored per pair in the force loop
        for (size_t b = 0; b < nb; ++b) boundary_noslip_velocities_[b] = boundary_velocities_[b];
        return;
    }

    // Adami et al. (2012): Shepard-extrapolate the fluid pressure onto each wall
    // particle, plus the hydrostatic part the fluid would have at the wall:
    //   p_w = ( sum_f p_f W_wf + g . sum_f rho_f (x_w - x_f) W_wf ) / sum_f W_wf
    // Multirate mid substep: only walls some active particle touches need a
    // fresh pressure (the others keep theirs, like inactive fluid).
    const std::vector<char>* wmask = nullptr;
    if (!active_.empty() && boundary_neighbors.neighbor_offsets.size() == positions.size() + 1) {
        wall_needed_.assign(nb, 0);
        const auto& bo = boundary_neighbors.neighbor_offsets;
        const auto& bi = boundary_neighbors.neighbor_indices;
        for (size_t i = 0; i + 1 < bo.size(); ++i)
            for (int k = bo[i]; k < bo[i + 1]; ++k) wall_needed_[bi[k]] = 1;
        wmask = &wall_needed_;
    }
    if (params_.max_refine_level > 0)  // pair iff r < h_f (see KW)
        build_cross_neighbor_lists_grid_radius(fluid_hash_, positions, smoothing_lengths, spec_.smoothing_radius,
                                               boundary_positions, wall_fluid_neighbors, wmask);
    else
        build_cross_neighbor_lists(fluid_hash_, positions, boundary_positions, spec_.smoothing_radius,
                                   wall_fluid_neighbors);
    const auto& idx = wall_fluid_neighbors.neighbor_indices;
    const auto& off = wall_fluid_neighbors.neighbor_offsets;
    const Vec3 g = Vec3{0, -params_.gravConstant, 0} + params_.body_force;  // every uniform body force
    const bool clamp = params_.density_mode == DensityMode::SUMMATION;
    // Every body force on the fluid belongs in the hydrostatic term, not only
    // gravity: the interact field reaches ~8 g, and with g alone the walls held
    // back only gravity's share, so pushed fluid sank into the wall layers and
    // stayed there (74% of the tank after 40 s of interaction).
    const bool field = interact_.active;
    const int nbi = static_cast<int>(nb);
#pragma omp parallel for schedule(dynamic, 64)
    for (int b = 0; b < nbi; ++b) {
        if (wmask && !(*wmask)[b]) continue;
        real sw = 0, sp = 0, sf = 0, srho0 = 0;
        Vec3 srx{}, sv{};
        const Vec3 xb = boundary_positions[b];
        for (int k = off[b]; k < off[b + 1]; ++k) {
            const int f = idx[k];
            const real w = KW(f, b).poly6(pv(xb, positions[f]).length());
            sw += w;
            sp += pressures[f] * w;
            sv += velocities[f] * w;
            srho0 += rest_densities[f] * w;
            srx += pv(xb, positions[f]) * (densities[f] * w);
            if (field) sf += interaction_acceleration(f).dot(pv(xb, positions[f])) * (densities[f] * w);
        }
        // Moving body particles: (g - a_b) instead of g (Adami 2012).
        const Vec3 gb = boundary_accels_.empty() ? g : g - boundary_accels_[b];
        real p = sw > 0 ? (sp + gb.dot(srx) + sf) / sw : 0;
        if (clamp) p = std::max(p, real(0));
        boundary_pressures[b] = p;
        // Stratified water: the wall takes the rest density of the fluid next to
        // it, and so does its mass (m_b = rho0_local V): a boundary particle
        // stands for a volume m_b / rho_b in every sum, so with the uniform mass
        // next to 1100 kg/m^3 water a body's buoyancy came out 9% low (a 1050
        // kg/m^3 body sank through the heavy layer).
        boundary_densities[b] = sw > 0 ? density_from_pressure(p, srho0 / sw) : density_from_pressure(p);
        if (stratified() && sw > 0 && boundary_base_masses.size() == nb)
            boundary_masses[b] = boundary_base_masses[b] * (srho0 / sw) / params_.target_density;
        // No-slip (Adami et al. 2012): the wall particle carries the fluid
        // velocity mirrored through the wall velocity, 2 v_w - v~ (v~ = Shepard
        // fluid velocity at it), so the viscous term sees the shear profile
        // continue into the wall and zero relative velocity lands ON the wall
        // surface. With v_w itself the first layers slipped (open-channel flow:
        // bottom layer at 5x the analytic speed).
        const Vec3 vw = boundary_velocities_.empty() ? Vec3{} : boundary_velocities_[b];
        boundary_noslip_velocities_[b] = sw > 0 ? vw * 2 - sv / sw : vw;
    }
}

void Solver::clear_derivatives() {
    if (active_.empty()) {
        std::fill(accelerations.begin(), accelerations.end(), Vec3{});
        std::fill(density_rates.begin(), density_rates.end(), real(0));
    } else {  // multirate odd substep: inactive particles keep their derivatives
        const int n = num_of_particles();
#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i)
            if (active_[i]) {
                accelerations[i] = Vec3{};
                density_rates[i] = 0;
            }
    }
    if (!bodies_.empty()) {
#ifdef _OPENMP
        body_threads_ = omp_get_max_threads();
#endif
        body_tls_.assign(static_cast<size_t>(body_threads_) * bodies_.size() * 3, Vec3{});
    }
}

void Solver::add_pressure_acceleration() {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const real h = spec_.smoothing_radius;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const real density_floor = params_.target_density * 0.1;
    const uint64_t step = step_count;
    const bool adami = params_.wall_pressure == WallPressureMode::ADAMI;
    const bool corrected = params_.kernel_correction && kernel_correction_.size() == static_cast<size_t>(n);
    const bool consistent_interfaces = adaptive_ && params_.interface_pressure == InterfacePressure::CONSISTENT;
    const size_t nbodies = bodies_.size();
    auto grad_w = [](const KernelSet& k, const Vec3& xij, real r) { return r > 0 ? xij * (k.spiky_grad(r) / r) : Vec3{}; };

    // Symmetric, momentum-conserving SPH pressure acceleration (Monaghan 1992):
    //   a_i = -sum_j m_j (p_i/rho_i^2 + p_j/rho_j^2) grad_i W   [m/s^2]
    // with grad_i W = spiky_grad * (x_i - x_j)/r = -spiky_grad * direction.
    // Müller et al. (2003) used m_j (p_i + p_j)/(2 rho_j rho_i). That
    // estimates only HALF of grad p (the p_i half sums to ~0 inside the fluid),
    // so water had to sit at ~2x hydrostatic pressure to hold itself up.
#pragma omp parallel for schedule(dynamic, 64)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        const real di = densities[i];
        if (!(di > 0)) continue;
        const Vec3 pi = positions[i];
        const real safe_di = std::max(di, density_floor);
        const real term_i = pressures[i] / (safe_di * safe_di);
        Vec3 acc{};
        // Body reactions, per body: [2k] force-like, [2k+1] torque-like (x m_i later).
        Vec3 bsym[2 * kMaxBodies], bdiff[2 * kMaxBodies];
        bool touched = false;
        real beta_used = 0;
        for (int kk = off[i]; kk < off[i + 1]; ++kk) {
            const int j = idx[kk];
            const Vec3 diff = pv(positions[j], pi);
            const real d = diff.length();
            const real d_safe = std::max(d, h * 0.01);
            const Vec3 direction = d > 0.0001 ? diff / d : coincident_direction(i, j, step);
            const real dj = std::max(densities[j], density_floor);
            // NOTE (adaptive resolution, measured 2026-12-07): this symmetric form is
            // not zeroth-order consistent where particle sizes change, so a uniform
            // background pressure drives a slow circulation at refinement interfaces
            // in still water. interface_pressure = CONSISTENT blends in the
            // difference form there (below); it needs particle shifting.
            const Vec3 g = direction * (masses[j] * (term_i + pressures[j] / (dj * dj)) * K(i, j).spiky_grad(d_safe));
            // Corrected gradient 1/2 (L_i + L_j) grad W: antisymmetric in i,j, so momentum stays conserved.
            acc += corrected ? (kernel_correction_[i] + kernel_correction_[j]) * 0.5 * g : g;
        }
        if (boff.size() == static_cast<size_t>(n) + 1)
            for (int kk = boff[i]; kk < boff[i + 1]; ++kk) {
                const int b = bidx[kk];
                const Vec3 diff = pv(boundary_positions[b], pi);
                const real d = diff.length();
                const real d_safe = std::max(d, h * 0.01);
                const Vec3 direction = d > 0.0001 ? diff / d : Vec3{0, 1, 0};
                // MIRROR: p_b = p_i, rho_b = rho_i. ADAMI: extrapolated wall pressure.
                real term_b = term_i;
                if (adami) {
                    const real db = std::max(boundary_densities[b], density_floor);
                    term_b = boundary_pressures[b] / (db * db);
                }
                const Vec3 g = direction * (boundary_masses[b] * (term_i + term_b) * KW(i, b).spiky_grad(d_safe));
                const Vec3 c = corrected ? kernel_correction_[i] * g : g;
                acc += c;
                const int bk = boundary_body_[b];
                if (bk >= 0) {
                    if (!touched) { std::fill(bsym, bsym + 2 * nbodies, Vec3{}); std::fill(bdiff, bdiff + 2 * nbodies, Vec3{}); touched = true; }
                    bsym[2 * bk] += c;
                    bsym[2 * bk + 1] += cross(boundary_positions[b] - bodies_[bk].x, c);
                }
            }
        if (consistent_interfaces) {
            // Interface weight beta_i from the kernel-weighted spread of neighbour
            // sizes, Delta_i = sum V_j W_ij |h_j - h_i| / (h_i sum V_j W_ij):
            // 0 in uniform regions, ~0.25 on a level 0/1 interface; smooth.
            real spread = 0, weight = 0;
            for (int kk = off[i]; kk < off[i + 1]; ++kk) {
                const int j = idx[kk];
                const real w = masses[j] / std::max(densities[j], density_floor) *
                               K(i, j).poly6(pv(pi, positions[j]).length());
                spread += w * std::abs(smoothing_lengths[j] - smoothing_lengths[i]);
                weight += w;
            }
            // Wall particles of another resolution count too: next to a fine
            // wall the symmetric wall sum is off by up to 0.4 g at rest
            // (measured), while the difference form is exact for hydrostatic p.
            if (boff.size() == static_cast<size_t>(n) + 1)
                for (int kk = boff[i]; kk < boff[i + 1]; ++kk) {
                    const int b = bidx[kk];
                    const real w = boundary_volume(b) *
                                   KW(i, b).poly6(pv(pi, boundary_positions[b]).length());
                    spread += w * std::abs(boundary_h_[b] - smoothing_lengths[i]);
                    weight += w;
                }
            // Not at a free surface: there the kernel is truncated, L fades out and
            // the difference form's -p_i sum V grad W pushes outward (measured: a
            // refined region 0.2 m under the surface diverged in 0.2 s). The
            // symmetric form is robust there.
            const real surf = near_surface_.size() == static_cast<size_t>(n) ? near_surface_[i] : 0;
            const real beta = weight > 0 ? smoothstep(0.01, 0.05, spread / (smoothing_lengths[i] * weight)) * (1 - surf) : 0;
            if (beta > 0) {
                // a_i = -(1/rho_i) sum_j V_j (p_j - p_i) L_i grad_i W_ij  (+ walls with
                // their ADAMI pressure): exact for constant and linear p.
                Vec3 sum{};
                for (int kk = off[i]; kk < off[i + 1]; ++kk) {
                    const int j = idx[kk];
                    const Vec3 xij = pv(pi, positions[j]);
                    sum += grad_w(K(i, j), xij, xij.length()) *
                           (masses[j] / std::max(densities[j], density_floor) * (pressures[j] - pressures[i]));
                }
                if (adami && boff.size() == static_cast<size_t>(n) + 1)
                    for (int kk = boff[i]; kk < boff[i + 1]; ++kk) {
                        const int b = bidx[kk];
                        const Vec3 xib = pv(pi, boundary_positions[b]);
                        const Vec3 t = grad_w(KW(i, b), xib, xib.length()) *
                                       (boundary_masses[b] / std::max(boundary_densities[b], density_floor) *
                                        (boundary_pressures[b] - pressures[i]));
                        sum += t;
                        const int bk = boundary_body_[b];
                        if (bk >= 0) {
                            if (!touched) { std::fill(bsym, bsym + 2 * nbodies, Vec3{}); std::fill(bdiff, bdiff + 2 * nbodies, Vec3{}); touched = true; }
                            const Vec3 c = (corrected ? kernel_correction_[i] * t : t) * (-1 / safe_di);
                            bdiff[2 * bk] += c;
                            bdiff[2 * bk + 1] += cross(boundary_positions[b] - bodies_[bk].x, c);
                        }
                    }
                const Vec3 a_diff = (corrected ? kernel_correction_[i] * sum : sum) * (-1 / safe_di);
                acc = acc * (1 - beta) + a_diff * beta;
                beta_used = beta;
            }
        }
        accelerations[i] += acc;
        if (touched) {  // reaction on the bodies: -m_i times the wall part of a_i
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            for (size_t k = 0; k < nbodies; ++k) {
                const Vec3 F = (bsym[2 * k] * (1 - beta_used) + bdiff[2 * k] * beta_used) * (-masses[i]);
                const Vec3 T = (bsym[2 * k + 1] * (1 - beta_used) + bdiff[2 * k + 1] * beta_used) * (-masses[i]);
                const size_t base = (static_cast<size_t>(tid) * nbodies + k) * 3;
                body_tls_[base] += F;
                body_tls_[base + 2] += T;
            }
        }
    }
}

void Solver::add_viscous_acceleration() {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const real density_floor = params_.target_density * 0.1;
    const real mu = params_.dynamic_viscosity;

    // Müller et al. (2003) eq. 14:  f_i = mu sum_j m_j (v_j - v_i)/rho_j lap W(r_ij)
    // [N/m^3], so a_i = f_i / rho_i [m/s^2]. mu is the real dynamic viscosity in Pa*s.
    // Artificial viscosity (Monaghan 1992), a separate numerical term:
    //   a_i += -sum_j m_j Pi_ij grad_i W,  Pi_ij = -alpha c h mu_ij / rho_avg  (approaching pairs only),
    //   mu_ij = h (v_ij . x_ij) / (r^2 + 0.01 h^2)
    // It models dissipation the particle resolution can't capture and keeps
    // weakly-compressible SPH stable. It is not water's viscosity.
    const real alpha = params_.artificial_viscosity;
    const real c = params_.speed_of_sound;
    auto monaghan = [&](const KernelSet& k, const Vec3& xij, const Vec3& vij, real r, real m_j, real rho_avg) -> Vec3 {
        const real vx = vij.dot(xij);
        if (vx >= 0 || r <= 0) return {};
        const real h = k.h;  // h_ij
        const real mu_ij = h * vx / (r * r + 0.01 * h * h);
        const real Pi = -alpha * c * mu_ij / rho_avg;
        return xij * (-m_j * Pi * k.spiky_grad(r) / r);  // -m_j Pi grad_i W
    };
    const bool walls = boff.size() == static_cast<size_t>(n) + 1;
    const size_t nbodies = bodies_.size();

#pragma omp parallel for schedule(dynamic, 64)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        const Vec3 pi = positions[i];
        const Vec3 vi = velocities[i];
        const real di = std::max(densities[i], density_floor);
        Vec3 force{};
        Vec3 art_accel{};
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const real dj = std::max(densities[j], density_floor);
            const Vec3 xij = pv(pi, positions[j]);
            const real r = xij.length();
            force += (velocities[j] - vi) * (masses[j] / dj * K(i, j).visc_laplacian(r));
            if (alpha > 0) art_accel += monaghan(K(i, j), xij, vi - velocities[j], r, masses[j], 0.5 * (di + dj));
        }
        if (walls)
            for (int k = boff[i]; k < boff[i + 1]; ++k) {  // no-slip: relative to the wall/body velocity
                const int b = bidx[k];
                const Vec3 xib = pv(pi, boundary_positions[b]);
                const real r = xib.length();
                const Vec3 vb = boundary_velocities_[b];
                // Real viscosity against the no-slip ghost velocity (see compute_wall_pressures).
                const Vec3 vns = boundary_noslip_velocities_.size() == boundary_velocities_.size()
                                     ? boundary_noslip_velocities_[b] : vb;
                const Vec3 f_b = (vns - vi) * (boundary_masses[b] / di * KW(i, b).visc_laplacian(r));
                force += f_b;
                Vec3 art_b{};
                if (alpha > 0) art_b = monaghan(KW(i, b), xib, vi - vb, r, boundary_masses[b], di);
                art_accel += art_b;
                const int bk = boundary_body_[b];
                if (bk >= 0) {  // reaction on the body
                    const Vec3 F = (f_b * (mu / di) + art_b) * (-masses[i]);
                    const size_t base = (static_cast<size_t>(tid) * nbodies + bk) * 3;
                    body_tls_[base + 1] += F;
                    body_tls_[base + 2] += cross(boundary_positions[b] - bodies_[bk].x, F);
                }
            }
        accelerations[i] += force * (mu / di) + art_accel;
    }
}

void Solver::add_surface_tension_acceleration() {
    const real sigma = params_.surface_tension;
    if (!(sigma > 0)) return;
    // Continuum surface force (Brackbill 1992; SPH form after Morris 2000).
    // Colour c = 1 in the fluid. Its gradient n = grad c = sum_j V_j grad_i W is
    // ~0 inside and points INTO the fluid at the surface (walls count as fluid,
    // so walls don't look like a free surface). Curvature kappa = -div(n_hat),
    // from neighbours that are themselves near the surface, renormalized by
    // their kernel weight (Morris 2000) so missing neighbours don't bias it.
    // Force per volume is sigma kappa |grad c| (direction n_hat), so a convex
    // surface is pulled inward: the Laplace pressure 2 sigma / R of a droplet.
    // Free surface: particles only sample the INNER half of the smoothed colour
    // step, so sum V |grad c| is half the true area (exactly 1/2 for a flat
    // surface, by kernel symmetry). The force is doubled to compensate.
    // Measured on a 12-spacing-radius droplet: curvature +20%, area -10%
    // (after the factor 2), i.e. total ~+8% vs Laplace's law.
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const bool walls = boff.size() == static_cast<size_t>(n) + 1;
    const real density_floor = params_.target_density * 0.1;
    // |grad c| below 0.1 / h_i = interior (no surface)
    const bool contact = params_.contact_angle >= 0 && walls;
    if (contact) contact_wall_.resize(n);
    const real theta = std::clamp(params_.contact_angle, real(0), real(180)) * PI / 180;
    const real cos_t = std::cos(theta), sin_t = std::sin(theta);

    auto grad_w = [](const KernelSet& k, const Vec3& xij, real r) { return r > 0 ? xij * (k.spiky_grad(r) / r) : Vec3{}; };

#pragma omp parallel for schedule(dynamic, 64)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        Vec3 g{};
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const Vec3 xij = pv(positions[i], positions[j]);
            g += grad_w(K(i, j), xij, xij.length()) * (masses[j] / std::max(densities[j], density_floor));
        }
        Vec3 gw{};          // wall part of the colour gradient: points toward the solid
        real wall_fill = 0;  // fraction of the kernel filled by solid (Poly6, rest volumes)
        real fill = masses[i] / rest_densities[i] * K(i, i).poly6(0);
        if (walls)
            for (int k = boff[i]; k < boff[i + 1]; ++k) {
                const int b = bidx[k];
                const Vec3 xib = pv(positions[i], boundary_positions[b]);
                const real r = xib.length();
                const real vb = boundary_volume(b);
                gw += grad_w(KW(i, b), xib, r) * vb;
                const real w = vb * KW(i, b).poly6(r);
                wall_fill += w;
                fill += w;
            }
        if (contact && wall_fill > 0)
            for (int k = off[i]; k < off[i + 1]; ++k) {
                const int j = idx[k];
                fill += masses[j] / rest_densities[j] * K(i, j).poly6(pv(positions[i], positions[j]).length());
            }
        g += gw;
        // Wall adhesion (Brackbill 1992): where the water surface meets a solid,
        // the interface normal is set by the contact angle theta instead of by
        // the colour field: n = -n_w cos(theta) + t_w sin(theta) for our inward
        // normal (n_w = the solid's normal into the fluid, t_w = unit projection
        // of the computed normal onto the solid's plane): a film (0) faces the
        // solid, a non-wetting bead (180) faces away from it. Blended in smoothly by the
        // solid's share of the kernel (0 a support away, ~0.3-0.5 at the first
        // layer), so the curvature (divergence of the normals) bends the surface
        // into the meniscus the angle implies. Submerged particles against a
        // wall have no surface normal (walls count in the colour) and are untouched.
        const real li = g.length();
        if (contact) contact_wall_[i] = Vec3{};
        if (contact && li >= 0.1 / smoothing_lengths[i] && gw.length_squared() > 0 && fill > 0) {
            const real w = smoothstep(0.05, 0.25, wall_fill / fill);
            const Vec3 n_hat = g / li;
            const Vec3 n_w = gw / -gw.length();
            contact_wall_[i] = n_w * w;
            Vec3 t = n_hat - n_w * n_hat.dot(n_w);
            const real tl = t.length();
            if (w > 0 && tl > 1e-9) {
                t = t / tl;
                const Vec3 n_c = n_w * -cos_t + t * sin_t;  // inward normal: theta 0 -> toward the solid (film)
                const Vec3 blended = n_hat * (1 - w) + n_c * w;
                const real bl = blended.length();
                if (bl > 1e-9) g = blended * (li / bl);
            }
        }
        surface_normals_[i] = g;
    }
#pragma omp parallel for schedule(dynamic, 64)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        const Vec3 ni = surface_normals_[i];
        const real li = ni.length();
        if (li < 0.1 / smoothing_lengths[i]) continue;
        const Vec3 hat_i = ni / li;
        real div = 0;
        real norm = masses[i] / std::max(densities[i], density_floor) * K(i, i).poly6(0);  // self is always valid
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const real lj = surface_normals_[j].length();
            if (lj < 0.1 / smoothing_lengths[j]) continue;
            const Vec3 hat_j = surface_normals_[j] / lj;
            const Vec3 xij = pv(positions[i], positions[j]);
            const real r = xij.length();
            const real vj = masses[j] / std::max(densities[j], density_floor);
            div += (hat_j - hat_i).dot(grad_w(K(i, j), xij, r)) * vj;
            norm += vj * K(i, j).poly6(r);
        }
        const real kappa = -div / norm;
        Vec3 a = ni * (2 * sigma * kappa / std::max(densities[i], density_floor));
        if (contact) {
            // At the contact line the solid carries the normal part of the
            // surface force (Young's balance: only the component along the solid
            // moves the line). Without this, a non-wetting drop (theta > 90)
            // lifted itself off the floor and gained energy even when overdamped.
            const Vec3 cw = contact_wall_[i];  // n_w * blend weight
            const real wl = cw.length();
            if (wl > 0) {
                const Vec3 n_w = cw / wl;
                const real away = a.dot(n_w);
                if (away > 0) a -= n_w * (away * wl);
            }
        }
        accelerations[i] += a;
    }
}

void Solver::add_vorticity_confinement() {
    const real eps = params_.vorticity_confinement;
    if (!(eps > 0)) return;
    // w_i = curl v = sum_j V_j grad_i W_ij x (v_j - v_i)   (SPH difference form; walls
    // count with their no-slip velocity, so boundary-layer vorticity is seen),
    // eta_i = grad |w| = sum_j V_j (|w_j| - |w_i|) grad_i W_ij,
    // a_i = eps h_i |w_i| (N_i x w_i), N = eta / |eta|: pushes fluid around
    // concentrated vortices so they spin up against numerical dissipation.
    // The h |w| factor makes it an acceleration (m/s^2) that vanishes as h -> 0.
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const bool walls = boff.size() == static_cast<size_t>(n) + 1;
    const real density_floor = params_.target_density * 0.1;
    const bool noslip = boundary_noslip_velocities_.size() == boundary_positions.size();
    auto grad_w = [](const KernelSet& k, const Vec3& xij, real r) { return r > 0 ? xij * (k.spiky_grad(r) / r) : Vec3{}; };
    vorticity_.resize(n);
#pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;
        Vec3 w{};
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const Vec3 xij = pv(positions[i], positions[j]);
            w += cross(grad_w(K(i, j), xij, xij.length()), velocities[j] - velocities[i]) *
                 (masses[j] / std::max(densities[j], density_floor));
        }
        if (walls)
            for (int k = boff[i]; k < boff[i + 1]; ++k) {
                const int b = bidx[k];
                const Vec3 xib = pv(positions[i], boundary_positions[b]);
                const Vec3 vb = noslip ? boundary_noslip_velocities_[b] : boundary_velocities_[b];
                w += cross(grad_w(KW(i, b), xib, xib.length()), vb - velocities[i]) *
                     (boundary_volume(b));
            }
        vorticity_[i] = w;
    }
#pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;
        const real wi = vorticity_[i].length();
        if (wi <= 0) continue;
        Vec3 eta{};
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const Vec3 xij = pv(positions[i], positions[j]);
            eta += grad_w(K(i, j), xij, xij.length()) *
                   ((vorticity_[j].length() - wi) * masses[j] / std::max(densities[j], density_floor));
        }
        const real el = eta.length();
        if (el <= 1e-12) continue;
        accelerations[i] += cross(eta / el, vorticity_[i]) * (eps * K(i, i).h * wi);
    }
}

void Solver::add_body_acceleration() {
    // Gravity plus the uniform body force (params.body_force, drives periodic flows).
    const int n = num_of_particles();
    const Vec3 g = Vec3{0, -params_.gravConstant, 0} + params_.body_force;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i)
        if (act(i)) accelerations[i] += g;
}

void Solver::compute_kernel_correction() {
    // Bonet & Lok (1999): M_i = sum_j V_j grad_i W_ij (x) (x_j - x_i) (fluid + walls);
    // with L_i = M_i^-1, sum_j V_j (f_j - f_i) L_i grad_i W_ij is exact for any
    // linear f. Inside resting fluid M ~ 0.94 I with the Spiky kernel: that is
    // the measured ~6% gradient shortfall.
    // At a free surface half the support is empty, M is near-singular, and
    // inverting it would blow gradients up, so L fades to identity as kernel
    // coverage drops (smoothstep 0.75 -> 0.95: smooth, to keep the integrators'
    // order).
    const int n = num_of_particles();
    if (active_.empty() || kernel_correction_.size() != static_cast<size_t>(n)) kernel_correction_.assign(n, Mat3::identity());
    if (!params_.kernel_correction) return;
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const bool walls = boff.size() == static_cast<size_t>(n) + 1;
    const real density_floor = params_.target_density * 0.1;
    auto grad_w = [](const KernelSet& k, const Vec3& xij, real r) { return r > 0 ? xij * (k.spiky_grad(r) / r) : Vec3{}; };

#pragma omp parallel for schedule(dynamic, 64)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        const Vec3 xi = positions[i];
        Mat3 M;
        real coverage = masses[i] / std::max(densities[i], density_floor) * K(i, i).poly6(0);
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const Vec3 xij = pv(xi, positions[j]);
            const real r = xij.length();
            const real vj = masses[j] / std::max(densities[j], density_floor);
            M += Mat3::outer(grad_w(K(i, j), xij, r), pv(positions[j], xi)) * vj;
            coverage += vj * K(i, j).poly6(r);
        }
        if (walls)
            for (int k = boff[i]; k < boff[i + 1]; ++k) {
                const int b = bidx[k];
                const Vec3 xib = pv(xi, boundary_positions[b]);
                const real r = xib.length();
                const real vb = boundary_volume(b);
                M += Mat3::outer(grad_w(KW(i, b), xib, r), pv(boundary_positions[b], xi)) * vb;
                coverage += vb * KW(i, b).poly6(r);
            }
        const real w = smoothstep(0.75, 0.95, coverage);
        Mat3 L;
        if (w > 0 && M.inverse(&L, 1e-6)) kernel_correction_[i] = L * w + Mat3::identity() * (1 - w);
    }
}

void Solver::compute_density_rates() {
    // Continuity equation:  d(rho_i)/dt = sum_j m_j (v_i - v_j) . grad_i W  (+ walls, v_b = 0)
    // plus delta-SPH density diffusion (Molteni & Colagrossi 2009), which damps
    // the high-frequency density noise of weakly-compressible SPH:
    //   + delta h c sum_j V_j psi_ij . grad_i W,
    //   psi_ij = 2 (rho_j - rho_i - rho^H_ji) x_ji / (r^2 + 0.01 h^2)
    // rho^H_ji = -rho0 g (y_j - y_i) / c^2 is the hydrostatic density difference
    // (Antuono 2012 / Fourtakas 2019). Without it the diffusion would try to
    // flatten the natural top-to-bottom density stratification and drive a
    // spurious flow in still water. h here is the smoothing length (half the
    // kernel support), matching the usual definition of delta.
    // The velocity term uses the UNcorrected gradient (no Bonet-Lok L): then
    // sum_j m_j (v_i - v_j) . grad W_ij is exactly d/dt of the summation density
    // sum_j m_j W_ij (Spiky kernel, walls included), so continuity density stays
    // tied to the particle spacing. With L it is not a time derivative of
    // anything, and the error has no restoring force: under the interact tool
    // the tank compressed to ~2x geometric density while rho stayed ~rho0, and
    // 74% of the particles sank into the wall layers (2026-12-09). The pressure
    // force keeps L (that is where it buys the 5.8% -> 0.7% gradient accuracy).
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const bool walls = boff.size() == static_cast<size_t>(n) + 1;
    const real density_floor = params_.target_density * 0.1;
    const real c = params_.speed_of_sound;
    const real delta_c = params_.delta_sph * c;  // diffusion coefficient = delta * hs_ij * c
    const real hydro = params_.target_density * params_.gravConstant / (c * c);
    // With shifting, particles move with v + du, and fixed-mass particles'
    // density must follow THAT motion's divergence, or continuity density and
    // particle spacing drift apart (measured: a still column sank 0.27 m with an
    // ALE du.grad(rho) term, which assumes mass flux).
    // XSPH is deliberately NOT included, although particles drift with it too:
    // tried 2026-12-09, it made a dropped ball of water blow up on impact
    // (density collapsing within a substep, growing exponentially); the old
    // form survived the same drop. It weakens the pressure response to
    // particle-scale compression. Wall trapping is handled by wall_repulsion.
    const bool shifting = params_.particle_shifting > 0 && shifting_velocity_.size() == static_cast<size_t>(n);
    auto transport = [&](int k) { return shifting ? velocities[k] + shifting_velocity_[k] : velocities[k]; };

    // Volume anchor (params.volume_anchor, see params.hpp). Gamma and the first
    // moment use rest volumes V = m / rho0 and the Poly6 kernel, like the
    // summation density; the table F(R) comes from build_volume_anchor_table.
    // Only the mismatch beyond the tolerance acts (C1 soft threshold, so it is
    // smooth), relaxed over 40 acoustic crossings of the support (40 H / c;
    // replayed Godot session, dial 27: 20, 40 and 80 all restore the volume to
    // within 0.2 cm of mean height, 10 diverged at 7.6 s).
    // Gated off where the half-space model can't describe the particle: thin
    // sheets and spray (implied stretch beyond +-25..40%, or R past the table)
    // and particles whose h is still relaxing after a split.
    const real rho0 = params_.target_density;
    const real tol = params_.volume_anchor;
    const bool anchor = tol > 0 && params_.density_mode == DensityMode::CONTINUITY && anchor_R_.size() >= 2;
    const real r_max = anchor ? anchor_R_.back() : 0;
    int anchor_active = 0;

    auto grad_w = [](const KernelSet& k, const Vec3& xij, real r) { return r > 0 ? xij * (k.spiky_grad(r) / r) : Vec3{}; };
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : anchor_active)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        const Vec3 xi = positions[i];
        const Vec3 vi = transport(i);
        real d = 0, diffusion = 0;
        real gamma = anchor ? masses[i] / rest_densities[i] * K(i, i).poly6(0) : 0;
        Vec3 moment{};
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const Vec3 xij = pv(xi, positions[j]);
            const real r = xij.length();
            const Vec3 gw = grad_w(K(i, j), xij, r);
            d += masses[j] * (vi - transport(j)).dot(gw);
            if (anchor) {
                const real w = masses[j] / rest_densities[j] * K(i, j).poly6(r);
                gamma += w;
                moment -= xij * w;
            }
            if (delta_c > 0) {
                const real hs = 0.5 * K(i, j).h;  // smoothing length = half the pair's support
                // Stratified water: diffuse only the COMPRESSION rho / rho0, never
                // the physical density step between layers (that would mix the
                // stratification numerically). Uniform water: identical to
                // rho_j - rho_i - rho^H.
                const real r0i = rest_densities[i], r0j = rest_densities[j], r0 = 0.5 * (r0i + r0j);
                const real rho_h = -hydro * (r0 / rho0) * (positions[j].y - xi.y);
                const real drho = r0 * (densities[j] / r0j - densities[i] / r0i) - rho_h;
                // psi_ij . grad_i W with x_ji = -x_ij. (Antuono's renormalized-gradient
                // form was tried 2026-12-09: it made the long-run volume drift under
                // the interact tool worse, 18% vs 4.6%. Diffusing smooth gradients
                // keeps the density field consistent; it is not the drift source.)
                diffusion += hs * (masses[j] / std::max(densities[j], density_floor)) * 2 * drho * (-xij).dot(gw) /
                             (r * r + 0.01 * hs * hs);
            }
        }
        if (walls)
            for (int k = boff[i]; k < boff[i + 1]; ++k) {
                const int b = bidx[k];
                const Vec3 xib = pv(xi, boundary_positions[b]);
                const real rb = xib.length();
                const Vec3 gwb = grad_w(KW(i, b), xib, rb);
                d += boundary_masses[b] * (vi - boundary_velocities_[b]).dot(gwb);
                if (anchor) {
                    const real w = boundary_volume(b) * KW(i, b).poly6(rb);
                    gamma += w;
                    moment -= xib * w;
                }
            }
        real rate = d + delta_c * diffusion;
        const real Hi = K(i, i).h;
        const bool nominal_h = !adaptive_ || std::fabs(smoothing_lengths[i] - smoothing_length_of_level(levels[i])) <= 1e-3 * Hi;
        if (anchor && nominal_h && gamma > 0) {
            const real R = moment.length() / (Hi * gamma);
            if (R < r_max) {
                const size_t u = std::upper_bound(anchor_R_.begin(), anchor_R_.end(), R) - anchor_R_.begin();
                const real t = (R - anchor_R_[u - 1]) / (anchor_R_[u] - anchor_R_[u - 1]);
                const real fill = anchor_F_[u - 1] + t * (anchor_F_[u] - anchor_F_[u - 1]);
                const real geo = rest_densities[i] * gamma / (anchor_full_ * fill);  // density the spacing implies
                const real conf = (1 - smoothstep(0.25, 0.4, std::fabs(geo / rest_densities[i] - 1))) *
                                  (1 - smoothstep(0.85 * r_max, r_max, R));
                const real e = (densities[i] - geo) / rest_densities[i];
                const real a = std::fabs(e);
                const real f = a > 2 * tol ? a - 1.5 * tol : (a > tol ? (a - tol) * (a - tol) / (2 * tol) : 0);
                if (f > 0 && conf > 0) {
                    rate -= std::copysign(f, e) * rest_densities[i] * conf * c / (160 * Hi);
                    ++anchor_active;
                }
            }
        }
        density_rates[i] = rate;
    }
    last_anchor_active = anchor_active;
}

void Solver::compute_xsph() {
    const int n = num_of_particles();
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const real density_floor = params_.target_density * 0.1;
    const real max_correction = params_.velocity_limit * 0.5;
    const real eps = params_.xsph_epsilon;
    const bool shifting = shifting_velocity_.size() == static_cast<size_t>(n);

#pragma omp parallel for schedule(dynamic, 64)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        const Vec3 pi = positions[i];
        const Vec3 vi = velocities[i];
        Vec3 c{};
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const real w = K(i, j).poly6(pv(pi, positions[j]).length());
            c += (velocities[j] - vi) * (masses[j] * w / std::max(densities[j], density_floor));
        }
        c *= eps;
        const real mag2 = c.length_squared();
        if (mag2 > max_correction * max_correction) c *= max_correction / std::sqrt(mag2);
        if (shifting) c += shifting_velocity_[i];
        xsph_velocity_correction[i] = c;
    }
}

void Solver::compute_particle_shifting() {
    // Particle shifting (Lind et al. 2012, in the delta+-SPH form of Sun et al.
    // 2017), as a drift velocity so it is integrated INSIDE every integrator
    // (part of dx/dt like XSPH; Verlet's XSPH trapezoid covers it):
    //   du_i = -A U h_i sum_j V_j [1 + R (W_ij / W(dx_ij))^4] grad_i W_ij
    // sum_j V_j grad_i W_ij is the gradient of particle concentration; it points
    // toward crowding, so du moves particles toward a uniform distribution. The
    // R term (Monaghan 2000 anti-clumping) adds a repulsion between particles
    // much closer than the spacing. Walls count (no shifting into a wall).
    // Free surface: the concentration gradient points INTO the fluid there, so
    // the normal component of du is removed (Lind 2012), blended smoothly by
    // kernel coverage (smoothstep 0.75 -> 0.95, as the kernel correction) to
    // keep the integrators' order. U = the accuracy budget's speed scale, so
    // shifting also acts in still water (the delta+-SPH choice, Ma c).
    const int n = num_of_particles();
    if (active_.empty() || shifting_velocity_.size() != static_cast<size_t>(n)) shifting_velocity_.assign(n, Vec3{});
    const real A = params_.particle_shifting;
    const real U = accuracy_.speed_scale;
    const bool local_speed = params_.shifting_speed == ShiftingSpeed::LOCAL;
    // The free-surface proximity is also needed by the consistent interface
    // pressure, so it is computed even when shifting itself is off.
    const bool need_proximity = adaptive_ && params_.interface_pressure == InterfacePressure::CONSISTENT;
    const bool shifting_on = A > 0 && (local_speed || U > 0);
    if (!shifting_on && !need_proximity) {
        near_surface_.clear();
        return;
    }
    if (near_surface_.size() != static_cast<size_t>(n)) near_surface_.assign(n, 0);
    shifting_normal_.resize(n);
    surface_weight_.resize(n);
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const bool walls = boff.size() == static_cast<size_t>(n) + 1;
    const real density_floor = params_.target_density * 0.1;
    const real spacing_per_h = spec_.particle_spacing / spec_.smoothing_radius;
    constexpr real R = 0.2;
    auto grad_w = [](const KernelSet& k, const Vec3& xij, real r) { return r > 0 ? xij * (k.spiky_grad(r) / r) : Vec3{}; };
    auto anti_clump = [&](const KernelSet& k, real r) {
        const real w_dx = k.poly6(spacing_per_h * k.h);
        if (!(w_dx > 0)) return real(1);
        const real q = k.poly6(r) / w_dx;
        return 1 + R * q * q * q * q;
    };

#pragma omp parallel for schedule(dynamic, 64)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        const Vec3 xi = positions[i];
        Vec3 grad_c{}, shift{};
        real coverage = masses[i] / std::max(densities[i], density_floor) * K(i, i).poly6(0);
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const KernelSet kij = K(i, j);
            const Vec3 xij = pv(xi, positions[j]);
            const real r = xij.length();
            const real vj = masses[j] / std::max(densities[j], density_floor);
            const Vec3 gw = grad_w(kij, xij, r) * vj;
            grad_c += gw;
            shift += gw * anti_clump(kij, r);
            coverage += vj * kij.poly6(r);
        }
        if (walls)
            for (int k = boff[i]; k < boff[i + 1]; ++k) {
                const int b = bidx[k];
                const KernelSet kb = KW(i, b);
                const Vec3 xib = pv(xi, boundary_positions[b]);
                const real r = xib.length();
                const real vb = boundary_volume(b);
                const Vec3 gw = grad_w(kb, xib, r) * vb;
                grad_c += gw;
                shift += gw * anti_clump(kb, r);
                coverage += vb * kb.poly6(r);
            }
        const real Ui = local_speed ? velocities[i].length() : U;
        Vec3 du = shifting_on ? shift * (-A * Ui * smoothing_lengths[i]) : Vec3{};
        // Smooth cap at half the speed scale: the Spiky gradient stays large as
        // r -> 0, so colliding splash particles got shifts faster than their
        // own motion (measured: dam break at dial 25.0 diverged at t = 1.3 s
        // with A = 2; stable with A <= 1). du / sqrt(1 + (|du|/u_max)^2) is
        // smooth (keeps the integrators' order) and ~du when small.
        const real u_max = 0.5 * Ui + 1e-12;
        du = du / std::sqrt(1 + du.length_squared() / (u_max * u_max));
        shifting_velocity_[i] = du;
        shifting_normal_[i] = grad_c;
        surface_weight_[i] = 1 - smoothstep(0.75, 0.95, coverage);  // 1 = on the free surface
    }
    // Near-surface zone: within one kernel support of a surface particle the
    // concentration gradient is biased INTO the fluid by kernel truncation
    // alone (measured: shifting the normal component there inflated a still
    // column by 0.5 m). Proximity P_i = sum_j V_j W_ij s_j is smooth and
    // reaches 0 exactly one support below the surface layer.
#pragma omp parallel for schedule(dynamic, 64)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        real P = masses[i] / std::max(densities[i], density_floor) * K(i, i).poly6(0) * surface_weight_[i];
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            if (surface_weight_[j] == 0) continue;
            P += masses[j] / std::max(densities[j], density_floor) * K(i, j).poly6(pv(positions[i], positions[j]).length()) *
                 surface_weight_[j];
        }
        const real near_surface = smoothstep(0, 0.02, P);
        near_surface_[i] = near_surface;
        const Vec3 g = shifting_normal_[i];
        const real gl = g.length();
        if (near_surface > 0 && gl > 0) {
            const Vec3 nrm = g / gl;
            Vec3& du = shifting_velocity_[i];
            du -= nrm * (near_surface * du.dot(nrm));
        }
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

// The interaction field's acceleration on fluid particle i (zero when inactive).
// It is a body force like gravity, so the ADAMI wall pressure must include it.
Vec3 Solver::interaction_acceleration(int i) const {
    if (!interact_.active) return {};
    const real radius = spec_.smoothing_radius * params_.interact_radius_mult;
    const Vec3 diff = interact_.target - positions[i];
    const real d_sq = diff.length_squared();
    if (d_sq >= radius * radius || d_sq < 1e-8) return {};
    const real d = std::sqrt(d_sq);
    const real t = d / radius;
    real falloff = t < 0.7 ? 1.0 : 1.0 - smoothstep(0.7, 1.0, t);  // sharp plateau
    if (interact_.attract)
        falloff *= std::clamp(2.0 - densities[i] / params_.target_density, 0.0, 1.0);  // weaker when dense
    const real force_magnitude = interact_.attract ? params_.interact_force : -params_.interact_force;
    return diff / d * (force_magnitude * falloff);
}

// Penetration guard. ADAMI walls behave like more fluid: they keep water out
// only through the density rise of an approaching particle. A fast splash
// (interact tool, Mach ~0.2) could push a particle past the wall surface, the
// density diffused back to normal, and it then sat inside the wall layers as if
// in fluid, forever; enough of them made the tank collapse and blow up
// (2026-12-09). This force only acts closer than d0 = 0.3 s_i to the wall
// surface (the rest layer is at 0.5 s_i): a = K (1 - d/d0)^2, whose potential
// K d0 / 3 = v_lim^2 / 2 stops a particle at the velocity limit before d = 0.
void Solver::add_body_repulsion() {
    // See params.body_repulsion. Uses the fluid-boundary neighbour lists (r < h
    // covers r0 = 0.8 s). Smooth (C1 at r0), position-only; the body gets
    // -m_i a_i at the body particle (force and torque about its centre).
    last_body_guard = 0;
    if (!params_.body_repulsion || bodies_.empty()) return;
    const int n = num_of_particles();
    const auto& bidx = boundary_neighbors.neighbor_indices;
    const auto& boff = boundary_neighbors.neighbor_offsets;
    if (boff.size() != static_cast<size_t>(n) + 1) return;
    const real s0 = spec_.particle_spacing;
    const real vlim = params_.velocity_limit;
    const size_t nbodies = bodies_.size();
    int pushed = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : pushed)
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        const real r0 = 0.8 * s0 / static_cast<real>(1 << levels[i]);
        const real K = 1.5 * vlim * vlim / r0;  // K r0 / 3 = v_lim^2 / 2: stops a particle at the velocity limit
        Vec3 a{};
        for (int k = boff[i]; k < boff[i + 1]; ++k) {
            const int b = bidx[k];
            const int bk = boundary_body_[b];
            if (bk < 0) continue;  // container walls have their own guard
            const Vec3 xib = pv(positions[i], boundary_positions[b]);
            const real r = xib.length();
            if (!(r < r0) || r <= 0) continue;
            const real q = 1 - r / r0;
            const Vec3 ab = xib * (K * q * q / r);
            a += ab;
            const Vec3 F = ab * (-masses[i]);  // reaction on the body
            const size_t base = (static_cast<size_t>(tid) * nbodies + bk) * 3;
            body_tls_[base] += F;
            body_tls_[base + 2] += cross(boundary_positions[b] - bodies_[bk].x, F);
        }
        if (a.length_squared() > 0) {
            accelerations[i] += a;
            ++pushed;
        }
    }
    last_body_guard = pushed;
}

void Solver::compute_body_contacts(real dt) {
    // Rigid contact (see params.contact_friction): every base-level particle of
    // a FREE body against wall particles and other bodies' particles closer
    // than one lattice spacing s (on the shared lattice, touching = exactly s).
    // Per pair: overlap d = s - r, normal n; spring k and damper c per contact,
    // sized from the body's (or the pair's reduced) mass so the whole contact
    // has period T = 20 dt (stable for the explicit body update, sub-mm sag):
    //   k = m w^2 / N, c = 2 zeta m w / N, w = 2 pi / T, zeta = 0.7,
    // N = touching pairs of that body pair. Normal force >= 0 (no adhesion);
    // Coulomb friction, regularized by the damper at low sliding speed.
    for (Body& b : bodies_) {
        b.contact_force = b.contact_torque = Vec3{};
        b.contacts = 0;
    }
    if (bodies_.empty() || !(dt > 0)) return;
    const real s = spec_.particle_spacing;
    const real w = 2 * PI / (20 * dt), zeta = 0.7, mu = std::max(params_.contact_friction, real(0));
    struct Contact {
        int body, other;  // other: -1 wall, else body index
        size_t p, q;
        real overlap;
        Vec3 n;  // from q to p
    };
    std::vector<Contact> list;
    const int nb = static_cast<int>(bodies_.size());
    for (int k = 0; k < nb; ++k) {
        const Body& b = bodies_[k];
        if (b.spec.motion != BodyMotion::FREE) continue;
        for (size_t idx = b.first; idx < b.first + b.count; ++idx) {
            if (boundary_levels_[idx] != 0) continue;
            boundary_hash_.for_each_near(boundary_positions[idx], s, boundary_positions, [&](int32_t q) {
                const int other = boundary_body_[q];
                if (other == k || boundary_levels_[q] != 0) return;
                // FREE-FREE pairs once (k < other); walls and non-FREE bodies always.
                if (other >= 0 && bodies_[other].spec.motion == BodyMotion::FREE && other < k) return;
                const Vec3 d = pv(boundary_positions[idx], boundary_positions[q]);
                const real r = d.length();
                if (!(r < s) || r <= 0) return;
                list.push_back({k, other, idx, static_cast<size_t>(q), s - r, d / r});
            });
        }
    }
    if (list.empty()) return;
    // Contacts per body pair (stiffness is shared among them).
    std::map<std::pair<int, int>, int> pairs;
    for (const Contact& c : list) ++pairs[{c.body, c.other}];
    for (const Contact& c : list) {
        Body& b = bodies_[c.body];
        const bool other_free = c.other >= 0 && bodies_[c.other].spec.motion == BodyMotion::FREE;
        const real m = other_free ? b.mass * bodies_[c.other].mass / (b.mass + bodies_[c.other].mass) : b.mass;
        const real N = pairs[{c.body, c.other}];
        const real kc = m * w * w / N, cc = 2 * zeta * m * w / N;
        const Vec3 vp = boundary_velocities_[c.p];
        const Vec3 vq = c.other >= 0 ? boundary_velocities_[c.q] : Vec3{};
        const Vec3 vr = vp - vq;
        const real vn = vr.dot(c.n);
        const real Fn = std::max(real(0), kc * c.overlap - cc * vn);
        Vec3 F = c.n * Fn;
        const Vec3 vt = vr - c.n * vn;
        const real vtl = vt.length();
        if (vtl > 0 && mu > 0) F -= vt * (std::min(mu * Fn, cc * vtl) / vtl);
        b.contact_force += F;
        b.contact_torque += cross(boundary_positions[c.p] - b.x, F);
        ++b.contacts;
        if (other_free) {
            Body& o = bodies_[c.other];
            o.contact_force -= F;
            o.contact_torque -= cross(boundary_positions[c.q] - o.x, F);
            ++o.contacts;
        }
    }
}

void Solver::add_wall_repulsion() {
    last_wall_contacts = 0;
    if (!params_.wall_repulsion || boundary_positions.empty()) return;
    const int n = num_of_particles();
    const Vec3 lo = params_.boundary_pos - params_.boundary_dim * 0.5;
    const Vec3 hi = params_.boundary_pos + params_.boundary_dim * 0.5;
    const real s0 = spec_.particle_spacing;
    const real vlim = params_.velocity_limit;
    int contacts = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : contacts)
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        const real si = s0 / static_cast<real>(1 << levels[i]);
        const real d0 = 0.3 * si;
        const real K = 1.5 * vlim * vlim / d0;
        const Vec3 x = positions[i];
        Vec3 a{};
        auto push = [&](real d, int axis, real sign) {  // d = distance inside from the wall surface
            if (d >= d0) return;
            const real q = 1 - std::max(d, real(0)) / d0;
            a[axis] += sign * K * q * q;
        };
        if (periodic_.length[0] == 0) {  // no wall on a periodic face
            push(x.x - lo.x, 0, +1);
            push(hi.x - x.x, 0, -1);
        }
        if (periodic_.length[1] == 0) push(x.y - lo.y, 1, +1);  // floor; no ceiling
        if (periodic_.length[2] == 0) {
            push(x.z - lo.z, 2, +1);
            push(hi.z - x.z, 2, -1);
        }
        if (a.length_squared() > 0) {
            accelerations[i] += a;
            ++contacts;
        }
    }
    last_wall_contacts = contacts;
}

void Solver::attract_repulse_particles() {
    if (!interact_.active) return;
    const int n = num_of_particles();
#pragma omp parallel for schedule(dynamic, 64)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        accelerations[i] += interaction_acceleration(i);
    }
}

bool Solver::handle_bounds(int i) {
    Vec3 pos = positions[i];
    Vec3 vel = velocities[i];
    bool hit = false;
    const Vec3 origin = params_.boundary_pos;
    const Vec3 rel = pos - origin;
    const real r = spec_.inacurate_radius;
    // With boundary particles, THEY are the wall: the first fluid lattice layer
    // sits exactly at box edge + r, so a limit there fired on 10-24% of all
    // particles every step. That is a non-smooth bounce outside the integrator,
    // which made Verlet/RK4 first order and damped energy at the walls. The
    // backstop now sits at the first wall-particle layer (one spacing further
    // out) and only catches a particle that broke through the wall. Without
    // boundary particles it is the only wall and keeps the old limit.
    const real inset = boundary_positions.empty() ? r : r - spec_.particle_spacing;
    const Vec3 limits = params_.boundary_dim * 0.5 - Vec3{inset, inset, inset};
    const real damp = params_.dampMultiplier;

    for (int axis = 0; axis < 3; ++axis) {
        if (periodic_.length[axis] > 0) continue;  // no wall on a periodic face
        if (axis != 1 && rel[axis] > limits[axis]) {  // no ceiling on y
            const real pen = rel[axis] - limits[axis];
            pos[axis] = origin[axis] + limits[axis] - pen;
            vel[axis] *= -damp;
            hit = true;
        } else if (rel[axis] < -limits[axis]) {
            const real pen = -limits[axis] - rel[axis];
            pos[axis] = origin[axis] - limits[axis] + pen;
            vel[axis] *= -damp;
            hit = true;
        }
    }
    positions[i] = pos;
    velocities[i] = vel;
    return hit;
}

// ---------------------------------------------------------------------------
// Adaptive particle resolution

void Solver::compute_activity() {
    // a_i = |grad v|_F * h_i / U : how much the velocity changes across one
    // particle, relative to the flow's characteristic speed. Low = calm (merge),
    // high = active (split).
    const int n = num_of_particles();
    if (active_.empty() || activity_.size() != static_cast<size_t>(n)) activity_.assign(n, 0);
    const auto& idx = neighbors.neighbor_indices;
    const auto& off = neighbors.neighbor_offsets;
    const real density_floor = params_.target_density * 0.1;
    const real U = std::max(accuracy_.speed_scale, real(1e-9));
#pragma omp parallel for schedule(dynamic, 64)  // multirate: active particles cluster in index ranges
    for (int i = 0; i < n; ++i) {
        if (!act(i)) continue;  // multirate: inactive particles keep their last derivatives
        Mat3 G;
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            const Vec3 xij = pv(positions[i], positions[j]);
            const real r = xij.length();
            if (r <= 0) continue;
            const Vec3 gw = xij * (K(i, j).spiky_grad(r) / r);
            G += Mat3::outer(velocities[j] - velocities[i], gw) * (masses[j] / std::max(densities[j], density_floor));
        }
        real f2 = 0;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) f2 += G.m[a][b] * G.m[a][b];
        activity_[i] = std::sqrt(f2) * smoothing_lengths[i] / U;
    }
}

void Solver::split_particle(int i) {
    // 1 -> 8 children on a half-spacing cube inside the parent's cell. Mass /8,
    // same velocity and density: mass, momentum, centroid, angular momentum and
    // kinetic energy are all exactly conserved.
    // Children START with 0.9x the parent's h (Vacondio et al. 2013/2016), so
    // together they look like the parent to every neighbour. Their h then
    // relaxes toward the finer target over ~2 h0/U (apply_refinement): an
    // instant h/2 makes the new children "see" a suddenly packed neighbourhood
    // and blows up (measured).
    const int lv = levels[i];
    if (lv >= kMaxRefineLevel) return;
    const real q = 0.25 * spacing_of_level(lv);  // children sit at +-s/4
    const Vec3 x = positions[i];
    const real child_mass = masses[i] / 8;
    const real child_h = params_.split_h_factor * smoothing_lengths[i];
    // Copy the parent's state FIRST: add_particle() grows the arrays, which can
    // reallocate them and leave any reference into them dangling (passing
    // velocities[i] by reference gave children garbage velocities).
    const Vec3 v = velocities[i];
    const real rho = densities[i];
    const real p = pressures[i];
    bool first = true;
    for (int c = 0; c < 8; ++c) {
        const Vec3 off{(c & 1) ? q : -q, (c & 2) ? q : -q, (c & 4) ? q : -q};
        int k;
        if (first) {
            k = i;  // the first child reuses the parent's slot and id
            first = false;
        } else {
            k = add_particle(x + off, v, child_mass);
        }
        velocities[k] = v;
        densities[k] = rho;
        pressures[k] = p;
        positions[k] = x + off;
        prev_positions[k] = x + off;
        masses[k] = child_mass;
        rest_densities[k] = rest_densities[i];
        levels[k] = static_cast<uint8_t>(lv + 1);
        smoothing_lengths[k] = child_h;
        xsph_velocity_correction[k] = {};
    }
    ++total_splits;
}

void Solver::merge_particles() {
    // 8 -> 1, by nearest clusters. Each candidate (a particle that wants to be
    // one level coarser), in id order, gathers its 7 nearest unclaimed
    // candidates of the same level within one coarse spacing. If it finds 7,
    // the 8 merge into one particle at the mass-weighted centre with
    // momentum-weighted velocity: mass and momentum exact; the kinetic energy of
    // their relative motion is lost and counted.
    // (Grouping by fixed coarse grid cells almost never found 8 together once
    // particles had drifted: fine particles leaving a refined region never
    // merged and accumulated, measured.)
    const int n = num_of_particles();
    std::vector<char> remove(n, 0), claimed(n, 0);
    std::vector<int> order;
    for (int i = 0; i < n; ++i)
        if (merge_wanted_[i] && levels[i] > 0) order.push_back(i);
    if (order.empty()) return;
    std::sort(order.begin(), order.end(), [&](int a, int b) { return particle_ids[a] < particle_ids[b]; });
    fluid_hash_.build(positions, spec_.smoothing_radius);  // positions moved since the last evaluate
    std::vector<std::pair<real, int>> near;
    for (int i : order) {
        if (claimed[i]) continue;
        const int lv = levels[i];
        const real reach = spacing_of_level(lv - 1);  // one coarse spacing
        near.clear();
        fluid_hash_.for_each_near(positions[i], reach, positions, [&](int32_t j) {
            if (j != i && !claimed[j] && merge_wanted_[j] && levels[j] == lv)
                near.push_back({distance_squared(positions[i], positions[j]), j});
        });
        if (near.size() < 7) continue;
        std::partial_sort(near.begin(), near.begin() + 7, near.end());
        int group[8] = {i};
        for (int k = 0; k < 7; ++k) group[k + 1] = near[k].second;
        {
            real m = 0, ke_before = 0, hmax = 0;
            Vec3 mx{}, mv{};
            real mrho = 0, mrho0 = 0;
            int keep = group[0];
            for (int k = 0; k < 8; ++k) {
                const int j = group[k];
                m += masses[j];
                mx += positions[j] * masses[j];
                mv += velocities[j] * masses[j];
                mrho += densities[j] * masses[j];
                mrho0 += rest_densities[j] * masses[j];
                ke_before += 0.5 * masses[j] * velocities[j].length_squared();
                hmax = std::max(hmax, smoothing_lengths[j]);
                if (particle_ids[j] < particle_ids[keep]) keep = j;
            }
            const Vec3 v = mv / m;
            merge_kinetic_energy_loss += ke_before - 0.5 * m * v.length_squared();
            for (int k = 0; k < 8; ++k)
                if (group[k] != keep) remove[group[k]] = 1;
            positions[keep] = mx / m;
            prev_positions[keep] = positions[keep];
            velocities[keep] = v;
            masses[keep] = m;
            densities[keep] = mrho / m;
            rest_densities[keep] = mrho0 / m;
            pressures[keep] = pressure_from_density(densities[keep], rest_densities[keep]);
            levels[keep] = static_cast<uint8_t>(lv - 1);
            smoothing_lengths[keep] = hmax;  // relaxes up toward the coarser target
            xsph_velocity_correction[keep] = {};
            for (int k = 0; k < 8; ++k) claimed[group[k]] = 1;
            ++total_merges;
        }
    }
    // Orphans: a fine particle that wants to coarsen but has fewer than 7
    // same-level partners nearby can never form an 8-group, so it would stay
    // fine forever among coarse particles. Measured 2026-12-09: one drifted to
    // the free surface, went into tension (-18 kPa), its continuity density
    // collapsed 992 -> 445 in one frame and it was shot out at 10 m/s.
    // It is absorbed by its nearest coarser neighbour within one coarse
    // spacing: mass and momentum exact, mass-weighted position and density;
    // the relative kinetic energy is counted as merge loss.
    for (int i : order) {
        if (claimed[i]) continue;
        const int lv = levels[i];
        const real reach = spacing_of_level(lv - 1);
        int partners = 0, host = -1;
        real host_d2 = reach * reach;
        fluid_hash_.for_each_near(positions[i], reach, positions, [&](int32_t j) {
            if (j == i || claimed[j]) return;
            if (levels[j] == lv && merge_wanted_[j]) ++partners;
            const real d2 = distance_squared(positions[i], positions[j]);
            if (levels[j] < lv && d2 < host_d2) {
                host_d2 = d2;
                host = j;
            }
        });
        if (partners >= 7 || host < 0) continue;  // a group can still form, or nobody to join
        const real m = masses[i] + masses[host];
        const Vec3 v = (velocities[i] * masses[i] + velocities[host] * masses[host]) / m;
        merge_kinetic_energy_loss += 0.5 * masses[i] * velocities[i].length_squared() +
                                     0.5 * masses[host] * velocities[host].length_squared() -
                                     0.5 * m * v.length_squared();
        positions[host] = (positions[i] * masses[i] + positions[host] * masses[host]) / m;
        prev_positions[host] = positions[host];
        velocities[host] = v;
        densities[host] = (densities[i] * masses[i] + densities[host] * masses[host]) / m;
        rest_densities[host] = (rest_densities[i] * masses[i] + rest_densities[host] * masses[host]) / m;
        pressures[host] = pressure_from_density(densities[host], rest_densities[host]);
        masses[host] = m;
        remove[i] = 1;
        claimed[i] = claimed[host] = 1;
        ++total_absorbed;
    }
    // Compact: drop the merged-away particles from every per-particle array.
    size_t w = 0;
    for (int i = 0; i < n; ++i) {
        if (remove[i]) continue;
        if (static_cast<int>(w) != i) {
            positions[w] = positions[i];
            velocities[w] = velocities[i];
            densities[w] = densities[i];
            pressures[w] = pressures[i];
            masses[w] = masses[i];
            rest_densities[w] = rest_densities[i];
            prev_positions[w] = prev_positions[i];
            xsph_velocity_correction[w] = xsph_velocity_correction[i];
            particle_ids[w] = particle_ids[i];
            levels[w] = levels[i];
            smoothing_lengths[w] = smoothing_lengths[i];
        }
        ++w;
    }
    resize_state(w);
}

real Solver::target_smoothing_length(int i) const {
    const int lv = levels[i];
    const real h0 = spec_.smoothing_radius;
    real target = smoothing_length_of_level(lv);
    if (lv == 0 || params_.refine_regions.empty() || !(params_.refine_blend_width > 0)) return target;
    // Inside a region: blend from the base h at the region's edge to the
    // level's h one base-h inside it (no 2x jump across the boundary).
    real depth = -1;
    const Vec3 x = positions[i];
    for (const auto& r : params_.refine_regions) {
        if (r.level < lv) continue;
        const real d = std::min({x.x - r.lo.x, r.hi.x - x.x, x.y - r.lo.y, r.hi.y - x.y, x.z - r.lo.z, r.hi.z - x.z});
        depth = std::max(depth, d);
    }
    if (depth < 0) return target;  // refined by activity, not by a region
    return h0 + (target - h0) * smoothstep(0.0, params_.refine_blend_width * h0, depth);
}

void Solver::apply_refinement(real dt) {
    if (params_.max_refine_level <= 0 || positions.empty()) return;
    const int n = num_of_particles();
    const int max_level = params_.max_refine_level;
    const bool use_activity = params_.refine_activity > 0 && activity_.size() == static_cast<size_t>(n);
    const real h0 = spec_.smoothing_radius;
    const real s0 = spec_.particle_spacing;
    // Walls are refined only next to refine regions (build_container_walls):
    // elsewhere a fine particle within h0 + s0 of a wall would see too few
    // wall particles, so refinement there is allowed only up to the local
    // wall level.
    const Vec3 lo = params_.boundary_pos - params_.boundary_dim * 0.5 + Vec3{h0 + s0, h0 + s0, h0 + s0};
    const Vec3 hi = params_.boundary_pos + params_.boundary_dim * 0.5 - Vec3{h0 + s0, h0 + s0, h0 + s0};
    auto near_wall = [&](const Vec3& x) {
        if (boundary_positions.empty()) return false;
        return x.x < lo.x || x.z < lo.z || x.x > hi.x || x.z > hi.z || x.y < lo.y;  // no ceiling
    };
    auto region_level = [&](const Vec3& x, real margin) {
        int l = 0;
        for (const auto& r : params_.refine_regions)
            if (x.x >= r.lo.x - margin && x.y >= r.lo.y - margin && x.z >= r.lo.z - margin &&
                x.x <= r.hi.x + margin && x.y <= r.hi.y + margin && x.z <= r.hi.z + margin)
                l = std::max(l, r.level);
        return std::min(l, max_level);
    };

    std::vector<char> split(n, 0);
    merge_wanted_.assign(n, 0);
    for (int i = 0; i < n; ++i) {
        const int cur = levels[i];
        const Vec3 x = positions[i];
        const real a = use_activity ? activity_[i] : 0;
        // Refine: inside a region below its level, or active.
        int want_up = region_level(x, 0);
        if (use_activity && a > params_.refine_activity) want_up = std::max(want_up, cur + 1);
        if (want_up > cur && cur < max_level && !(near_wall(x) && cur + 1 > wall_view_level(x, cur + 1))) {
            split[i] = 1;
            continue;
        }
        // Coarsen: only outside every region (with a margin of h0: hysteresis)
        // and, with activity on, only when calm.
        int keep = region_level(x, h0);
        if (use_activity && a >= params_.coarsen_activity) keep = std::max(keep, cur);
        if (!use_activity && params_.refine_regions.empty()) keep = cur;  // nothing asks for coarsening
        if (keep < cur) merge_wanted_[i] = 1;
    }
    // Merges compact the arrays (indices shift), so record split targets by id first.
    std::vector<uint32_t> split_ids;
    for (int i = 0; i < n; ++i)
        if (split[i]) split_ids.push_back(particle_ids[i]);
    merge_particles();
    rebuild_id_index();
    for (uint32_t id : split_ids) {
        // Resource bound: a split adds 7 particles. Past max_particles the
        // region simply stays coarser (counted, so it shows in the stats).
        if (params_.max_particles > 0 && num_of_particles() + 7 > params_.max_particles) {
            ++total_capped_splits;
            continue;
        }
        const int i = index_of_id(id);
        if (i >= 0) split_particle(i);
    }
    rebuild_id_index();
    // Relax every h toward its target (smooth in time; time constant 2 h0 / U).
    const real tau = 2 * h0 / std::max(accuracy_.speed_scale, real(1e-9));
    const real k = std::min(real(1), dt / tau);
    const int m = num_of_particles();
#pragma omp parallel for schedule(static)
    for (int i = 0; i < m; ++i) {
        const real target = target_smoothing_length(i);
        smoothing_lengths[i] += (target - smoothing_lengths[i]) * k;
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
            case InteractionType::SELECT_AT_RAY: {
                const int idx = find_closest_particle_to_ray(it.ray_origin, it.ray_dir);
                interact_.selectedParticleIDX = idx;
                interact_.selected_id = idx >= 0 ? static_cast<long long>(particle_ids[idx]) : -1;
                break;
            }
            case InteractionType::CLEAR_SELECTION:
                interact_.selectedParticleIDX = -1;
                interact_.selected_id = -1;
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
        const real h = spec_.smoothing_radius;  // largest support (search radius)
        real sum_w = 0, rho = 0, p = 0;
        Vec3 v{}, first_moment{};
        auto visit = [&](int j) {
            const Vec3 d = pv(positions[j], x);
            const real r = d.length();
            const KernelSet kj(smoothing_lengths[j]);
            if (r >= kj.h) return;
            const real w = masses[j] / std::max(densities[j], density_floor) * kj.poly6(r);
            sum_w += w;
            rho += w * densities[j];
            p += w * pressures[j];
            v += velocities[j] * w;
            first_moment += d * w;
            ++s.particles;
        };
        if (fluid_hash_.size() == positions.size() && !positions.empty()) {
            // The hash was built this substep from the current positions.
            fluid_hash_.for_each_near(x, h, positions, [&](int32_t j) { visit(j); });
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
    } else if (spec.kind == ProbeKind::GAUGE) {
        // Wave gauge: the height on the vertical line through (x, z) where the
        // kernel-weighted fluid fraction c(y) = sum_j V_j W(x(y) - x_j) falls
        // through 1/2 (the smoothed free surface; a flat still surface sits at
        // c = 1/2 by kernel symmetry), scanned down from above the highest
        // nearby particle in quarter-spacing steps and interpolated linearly.
        // Robust where "highest particle in a thin column" drops out.
        const real h = spec_.smoothing_radius, s0 = spec_.particle_spacing;
        const real density_floor_g = params_.target_density * 0.1;
        std::vector<int> col;
        real ymax = -std::numeric_limits<real>::infinity();
        for (int j = 0; j < num_of_particles(); ++j) {
            const Vec3 d = pv(positions[j], Vec3{spec.position.x, positions[j].y, spec.position.z});
            if (d.x * d.x + d.z * d.z >= h * h) continue;
            col.push_back(j);
            ymax = std::max(ymax, positions[j].y);
        }
        s.particles = static_cast<int>(col.size());
        if (!col.empty()) {
            auto fill = [&](real y) {
                const Vec3 x{spec.position.x, y, spec.position.z};
                real c = 0;
                for (int j : col) {
                    const real r = pv(x, positions[j]).length();
                    c += masses[j] / std::max(densities[j], density_floor_g) * K(j, j).poly6(r);
                }
                return c;
            };
            const real dy = 0.25 * s0;
            real y = ymax + h, cprev = fill(y), surface = ymax;
            for (int k = 0; k < 4000; ++k) {
                const real y2 = y - dy, c2 = fill(y2);
                if (c2 >= 0.5) {
                    surface = y2 + (c2 - 0.5) / std::max(c2 - cprev, real(1e-12)) * dy;
                    break;
                }
                y = y2;
                cprev = c2;
            }
            s.elevation = surface - initial_surface_y_;
            s.coverage = fill(surface);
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
            s.reference = hydrostatic_pressure_at(spec.position.y);  // integrates a stratification
            break;
    }
    return s;
}

real Solver::kernel_density(int i) const {
    const int n = num_of_particles();
    if (i < 0 || i >= n) return 0;
    real s = masses[i] * K(i, i).poly6(0);
    const auto& off = neighbors.neighbor_offsets;
    const auto& idx = neighbors.neighbor_indices;
    if (off.size() == static_cast<size_t>(n) + 1)
        for (int k = off[i]; k < off[i + 1]; ++k) {
            const int j = idx[k];
            s += masses[j] * K(i, j).poly6(pv(positions[i], positions[j]).length());
        }
    const auto& boff = boundary_neighbors.neighbor_offsets;
    const auto& bidx = boundary_neighbors.neighbor_indices;
    if (boff.size() == static_cast<size_t>(n) + 1)
        for (int k = boff[i]; k < boff[i + 1]; ++k) {
            const int b = bidx[k];
            s += boundary_masses[b] * KW(i, b).poly6(pv(positions[i], boundary_positions[b]).length());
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
    real dsum = 0, psum = 0, max_rel = 0;
    s.top_y = -std::numeric_limits<real>::infinity();
    s.front_x = -std::numeric_limits<real>::infinity();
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
        const real r0 = rest_densities.size() == positions.size() ? rest_densities[i] : rho0;
        max_rel = std::max(max_rel, densities[i] / r0);
        if (densities[i] > r0 || params_.density_mode == DensityMode::CONTINUITY) {
            // e(rho) = B [ (rho^(g-1) - rho0^(g-1)) / ((g-1) rho0^g) + 1/rho - 1/rho0 ]  (per-particle rho0)
            const real r = densities[i];
            const real B = tait_B_ * r0 / rho0;
            s.internal_energy += masses[i] * B *
                                 ((std::pow(r, g - 1) - std::pow(r0, g - 1)) / ((g - 1) * std::pow(r0, g)) +
                                  1 / r - 1 / r0);
        }
        s.top_y = std::max(s.top_y, p.y);
        s.front_x = std::max(s.front_x, p.x);
    }
    s.avg_density = dsum / n;
    s.avg_pressure = psum / n;
    s.max_compression = max_rel - 1;  // relative to each particle's own rest density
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
    const real h = solver_.min_smoothing_length();  // the finest particles set the step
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
    // Multirate macro steps are 2 substeps of equal length: keep them inside one frame.
    if (p.multirate && p.max_refine_level > 0 && substeps % 2) ++substeps;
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

// Core test suite. Dependency-free: `sph_tests` runs everything and
// `sph_tests <name>` runs one test (each is registered with CTest separately).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <limits>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "sph/calibration.hpp"
#include "sph/runtime.hpp"
#include "sph/vehicle.hpp"
#include "sph/kernels.hpp"
#include "sph/neighbors.hpp"
#include "sph/params.hpp"
#include "sph/solver.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace sph;

namespace {

int g_failures = 0;

#define CHECK(cond)                                                                   \
    do {                                                                              \
        if (!(cond)) {                                                                \
            std::printf("  FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);             \
            ++g_failures;                                                             \
        }                                                                             \
    } while (0)

#define CHECK_NEAR(a, b, tol)                                                                          \
    do {                                                                                               \
        double _a = (a), _b = (b);                                                                     \
        if (!(std::fabs(_a - _b) <= (tol))) {                                                          \
            std::printf("  FAIL %s:%d: %s = %.12g, expected %.12g (tol %g)\n", __FILE__, __LINE__, #a, \
                        _a, _b, (double)(tol));                                                        \
            ++g_failures;                                                                              \
        }                                                                                              \
    } while (0)

// Composite Simpson integral of f over [a,b].
double simpson(const std::function<double(double)>& f, double a, double b, int n = 20000) {
    double hstep = (b - a) / n, s = f(a) + f(b);
    for (int i = 1; i < n; ++i) s += f(a + i * hstep) * (i % 2 ? 4 : 2);
    return s * hstep / 3;
}

// ---------------------------------------------------------------------------

void test_kernel_poly6_normalized() {
    for (double h : {0.1, 0.77, 2.5}) {
        KernelSet k(h);
        double integral = simpson([&](double r) { return 4 * PI * r * r * k.poly6(r); }, 0, h);
        CHECK_NEAR(integral, 1.0, 1e-9);
        CHECK(k.poly6(h) == 0 && k.poly6(h * 1.01) == 0);
    }
}

void test_kernel_spiky_gradient() {
    // Spiky kernel W(r) = 15/(pi h^6) (h-r)^3 is normalized, and spiky_grad is dW/dr.
    const double h = 0.77;
    KernelSet k(h);
    auto W = [&](double r) { return r >= h ? 0.0 : 15.0 / (PI * std::pow(h, 6)) * std::pow(h - r, 3); };
    CHECK_NEAR(simpson([&](double r) { return 4 * PI * r * r * W(r); }, 0, h), 1.0, 1e-9);
    for (double r : {0.05, 0.3, 0.6, 0.75}) {
        const double e = 1e-6;
        CHECK_NEAR(k.spiky_grad(r), (W(r + e) - W(r - e)) / (2 * e), 1e-5 * std::fabs(k.spiky_grad(r)) + 1e-9);
        CHECK(k.spiky_grad(r) < 0);
    }
}

void test_kernel_viscosity_laplacian() {
    // MÃ¼ller viscosity kernel; visc_laplacian must equal its 3D Laplacian W'' + 2W'/r.
    const double h = 0.77;
    KernelSet k(h);
    auto W = [&](double r) {
        return 15.0 / (2 * PI * h * h * h) * (-r * r * r / (2 * h * h * h) + r * r / (h * h) + h / (2 * r) - 1);
    };
    CHECK_NEAR(simpson([&](double r) { return 4 * PI * r * r * W(r); }, 1e-12, h, 200000), 1.0, 1e-6);
    for (double r : {0.1, 0.3, 0.6, 0.74}) {
        const double e = 1e-4;
        const double d1 = (W(r + e) - W(r - e)) / (2 * e);
        const double d2 = (W(r + e) - 2 * W(r) + W(r - e)) / (e * e);
        CHECK_NEAR(k.visc_laplacian(r), d2 + 2 * d1 / r, 1e-4 * k.visc_laplacian(r));
    }
}

void test_fluid_spec_matches_godot() {
    // Values printed by Fluid3D.gd under Godot 4.3 with the default scene.
    SimParams p;
    Solver s(p);
    CHECK(s.spec().inacurate_molecules_per_CubicMeter == 33);
    CHECK_NEAR(s.spec().inacurate_CubicMeter_per_molecule, 0.02989, 1e-12);
    // Godot snapped the radius to 0.1 mm (0.1925); the core no longer snaps (continuous dial).
    CHECK_NEAR(s.spec().inacurate_radius, 0.1925, 1e-4);
    CHECK_NEAR(s.smoothing_radius(), 0.77, 4e-4);
    CHECK_NEAR(std::pow(s.spec().particle_spacing, 3), 0.02989, 1e-12);
}

void test_accuracy_dial_continuous() {
    // Each -1 in order_of_inacuracy = 10x smaller particle volume, continuously,
    // including below 25 (Fluid3D.gd's hidden floor is gone).
    auto vol = [](double order) { return FluidSpec::water(order, 4).inacurate_CubicMeter_per_molecule; };
    CHECK_NEAR(vol(27), 0.02989, 1e-12);
    CHECK_NEAR(vol(25) / vol(26), 0.1, 1e-12);
    CHECK_NEAR(vol(23) / vol(24), 0.1, 1e-12);
    CHECK_NEAR(vol(25.5) / vol(25), std::sqrt(10.0), 1e-9);
    for (double o = 22; o < 31; o += 0.25) CHECK(vol(o) < vol(o + 0.25));
    const FluidSpec f = FluidSpec::water(24.3, 4);
    CHECK_NEAR(f.smoothing_radius / f.particle_spacing, 4 * std::cbrt(3 / (4 * PI)), 1e-12);  // h/spacing fixed
}

void test_lattice_fill_whole_particles() {
    // Particles per m^3 is exactly 1/V, and only whole cells are filled.
    SimParams p;
    p.boundary_dim = {20, 20, 20};
    p.boundary_pos = {0, 0, 0};
    Solver probe(p);
    const double s = probe.spec().particle_spacing, r = probe.spec().inacurate_radius;
    const Vec3 lo = p.boundary_pos - p.boundary_dim * 0.5 + Vec3{r, r, r} - Vec3{s, s, s} * 0.5;  // cell (0,0,0) corner
    for (double extra : {0.0, 0.5, 0.99}) {
        SimParams q = p;
        q.fluid_dim = Vec3{10 + extra, 5 + extra, 10 + extra} * s;
        q.fluid_pos = lo + q.fluid_dim * 0.5;
        Solver sv(q);
        sv.generate_water();
        CHECK(sv.num_of_particles() == 10 * 5 * 10);  // never a partial particle
    }
    SimParams d;
    Solver def(d);
    def.generate_water();
    CHECK(def.num_of_particles() == 14 * 4 * 14);  // default: 1.3 m of water over a 4.6 x 4.6 floor
    CHECK(!def.boundary_positions.empty());
    CHECK_NEAR(def.masses[0], def.particle_mass(), 0);
}

void test_rest_density_calibrated() {
    // SUMMATION mode: a resting lattice has density rho0 everywhere except within
    // h of the free surface, including particles right next to the walls.
    SimParams p;
    p.density_mode = DensityMode::SUMMATION;
    p.auto_knobs.density_mode = false;
    Solver s(p);
    s.generate_water();
    s.rebuild_neighbors();
    s.compute_densities();
    double top = -1e9;
    for (const Vec3& q : s.positions) top = std::max(top, q.y);
    int checked = 0;
    for (int i = 0; i < s.num_of_particles(); ++i) {
        if (s.positions[i].y > top - s.smoothing_radius()) continue;
        CHECK_NEAR(s.densities[i] / p.target_density, 1.0, 2e-3);
        ++checked;
    }
    CHECK(checked > 0);
    // Calibrated mass is within 1% of the physical rho0 * V.
    CHECK_NEAR(s.particle_mass() / (p.target_density * s.spec().inacurate_CubicMeter_per_molecule), 1.0, 0.01);
}

void test_viscosity_matches_formula() {
    // Two particles, no walls: dv_i must equal dt * (mu/rho_i) m_j (v_j - v_i)/rho_j lap W.
    SimParams p;
    p.dynamic_viscosity = 0.5;
    p.artificial_viscosity = 0;
    p.auto_knobs.artificial_viscosity = false;
    Solver s(p);
    const double m = s.particle_mass();
    s.add_particle({0, 0, 0}, {0, 0, 0}, m);
    s.add_particle({0.3, 0, 0}, {0, 2, 0}, m);
    s.rebuild_neighbors();
    s.compute_densities();
    const double rho_i = s.densities[0], rho_j = s.densities[1];
    const double expected = (p.dynamic_viscosity / rho_i) * m * 2.0 / rho_j * s.kernels().visc_laplacian(0.3);
    s.clear_derivatives();
    s.add_viscous_acceleration();
    CHECK_NEAR(s.accelerations[0].y, expected, 1e-12 * std::fabs(expected) + 1e-15);
    CHECK_NEAR(s.accelerations[0].x, 0.0, 1e-15);
    // Equal masses and densities: momentum is conserved.
    CHECK_NEAR(s.accelerations[0].y + s.accelerations[1].y, 0.0, 1e-12);
}

void test_hydrostatic_pressure() {
    // A settled water column must have p = rho0 * g * depth. Time-averaged over
    // 1 s, below 2h (above that the kernel is truncated by the free surface) and
    // away from the floor's 3 particle layers.
    // Known limitation: walls mirror the fluid particle's pressure instead of
    // extrapolating it (Adami et al. 2012). In a column only 5 particles wide,
    // where everything is within h of a side wall, the mean reads ~17% high.
    SimParams p;
    p.order_of_inacuracy = 25;  // 6.7 cm particles, h = 16.6 cm
    p.boundary_dim = {0.5, 2.0, 0.5};
    p.boundary_pos = {0, 0, 0};
    p.fluid_dim = {0.5, 1.3, 0.5};
    p.fluid_pos = {0, -0.35, 0};
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    const double dt = 1.0 / p.physics_hz;
    const double sp = s.spec().particle_spacing;
    const double floor_y = p.boundary_pos.y - p.boundary_dim.y * 0.5;
    double sum_p = 0, sum_e = 0;
    for (int f = 1; f <= 240; ++f) {
        d.tick(dt);
        if (f <= 180 || f % 5) continue;  // settle 3 s, then sample every 5 frames for 1 s
        double top = -1e9;
        for (const Vec3& q : s.positions) top = std::max(top, q.y);
        top += sp * 0.5;
        for (int i = 0; i < s.num_of_particles(); ++i) {
            const double depth = top - s.positions[i].y;
            if (depth < 2 * s.smoothing_radius() || s.positions[i].y - floor_y < 3 * sp) continue;
            sum_p += s.pressures[i];
            sum_e += p.target_density * p.gravConstant * depth;
        }
    }
    CHECK(sum_e > 0);
    const double ratio = sum_p / sum_e;
    std::printf("  mean p / (rho g d) = %.4f\n", ratio);
    CHECK_NEAR(ratio, 1.0, 0.1);
}

// Brute-force check of the hash-built neighbour lists for a point cloud.
bool neighbors_exact(const std::vector<Vec3>& pts, double h, size_t table_size) {
    SpatialHash hash;
    hash.build(pts, h, table_size);
    NeighborList nl;
    build_neighbor_lists(hash, pts, h, nl);
    if (nl.neighbor_offsets.size() != pts.size() + 1) return false;
    for (size_t i = 0; i < pts.size(); ++i) {
        std::vector<int> got(nl.neighbor_indices.begin() + nl.neighbor_offsets[i],
                             nl.neighbor_indices.begin() + nl.neighbor_offsets[i + 1]);
        std::vector<int> want;
        for (size_t j = 0; j < pts.size(); ++j)
            if (j != i && distance_squared(pts[i], pts[j]) < h * h) want.push_back(static_cast<int>(j));
        std::sort(got.begin(), got.end());
        if (std::adjacent_find(got.begin(), got.end()) != got.end() || got != want) {  // no duplicates, none missing
            std::printf("  neighbor mismatch at %zu: got %zu want %zu\n", i, got.size(), want.size());
            return false;
        }
    }
    return true;
}

void test_neighbors_match_bruteforce() {
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> U(-3, 3);  // includes negative coordinates
    std::vector<Vec3> pts(1500);
    for (auto& p : pts) p = {U(rng), U(rng), U(rng)};
    pts[7] = pts[3];  // an exactly coincident pair
    CHECK(neighbors_exact(pts, 0.5, 0));
}

void test_spatial_hash_unbounded_and_collisions() {
    // Infinite space: a cloud far from the origin, straddling negative
    // coordinates, and two clusters 100 km apart: still exact.
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> U(-1, 1);
    std::vector<Vec3> pts;
    for (int i = 0; i < 600; ++i) pts.push_back(Vec3{-5e6 + U(rng), 3e6 + U(rng), U(rng)});
    for (int i = 0; i < 600; ++i) pts.push_back(Vec3{1e5 + U(rng), -1e5 + U(rng), 2e5 + U(rng)});
    CHECK(neighbors_exact(pts, 0.3, 0));
    // Forced hash collisions: an 8-bucket table puts many cells in each bucket.
    // Results must still be exact (cells are compared, not just buckets).
    std::vector<Vec3> small(800);
    for (auto& p : small) p = {3 * U(rng), 3 * U(rng), 3 * U(rng)};
    CHECK(neighbors_exact(small, 0.4, 8));
}

void test_spatial_hash_aabb_query() {
    // A collision box asks "which particles are inside me?"
    std::mt19937_64 rng(3);
    std::uniform_real_distribution<double> U(-2, 2);
    std::vector<Vec3> pts(3000);
    for (auto& p : pts) p = {U(rng), U(rng), U(rng)};
    SpatialHash hash;
    hash.build(pts, 0.25);
    for (const auto& box : {std::pair<Vec3, Vec3>{{-0.3, -0.1, 0.2}, {0.4, 0.9, 0.7}},
                            std::pair<Vec3, Vec3>{{-5, -5, -5}, {5, 5, 5}},      // larger than the cloud
                            std::pair<Vec3, Vec3>{{1.9, 1.9, 1.9}, {1.95, 1.95, 1.95}}}) {
        std::vector<int> got, want;
        hash.for_each_in_aabb(box.first, box.second, pts, [&](int32_t j) { got.push_back(j); });
        for (int j = 0; j < (int)pts.size(); ++j) {
            const Vec3& q = pts[j];
            if (q.x >= box.first.x && q.y >= box.first.y && q.z >= box.first.z && q.x <= box.second.x &&
                q.y <= box.second.y && q.z <= box.second.z)
                want.push_back(j);
        }
        std::sort(got.begin(), got.end());
        CHECK(got == want);
    }
}

void test_particle_sort_keeps_identity() {
    // Reordering into the packed list must move every per-particle value with
    // its particle: ids stay unique and map back, and the physics doesn't care
    // about the order (mass, momentum, energy identical before/after a sort).
    SimParams p;
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    for (int f = 0; f < 20; ++f) d.tick(1.0 / 60);
    std::vector<std::pair<uint32_t, Vec3>> before;
    for (int i = 0; i < s.num_of_particles(); ++i) before.push_back({s.particle_ids[i], s.positions[i]});
    const SimStats st0 = s.compute_stats();
    s.sort_particles();
    const SimStats st1 = s.compute_stats();
    CHECK_NEAR(st1.kinetic_energy, st0.kinetic_energy, 1e-9 * std::fabs(st0.kinetic_energy) + 1e-12);
    CHECK_NEAR(st1.potential_energy, st0.potential_energy, 1e-9 * std::fabs(st0.potential_energy));
    std::vector<int> seen(s.num_of_particles(), 0);
    for (const auto& [id, pos] : before) {
        const int idx = s.index_of_id(id);
        CHECK(idx >= 0);
        if (idx < 0) return;
        CHECK(s.positions[idx] == pos);
        CHECK(s.particle_ids[idx] == id);
        ++seen[idx];
    }
    CHECK(std::all_of(seen.begin(), seen.end(), [](int c) { return c == 1; }));
    // Packed: particles of the same cell are now contiguous in memory.
    const auto& cells = s.fluid_hash().particle_cells();
    int runs = 1;
    for (size_t i = 1; i < cells.size(); ++i)
        if (cells[i] != cells[i - 1]) ++runs;
    std::set<std::tuple<int, int, int>> distinct;
    for (const auto& c : cells) distinct.insert({c.x, c.y, c.z});
    CHECK(runs <= static_cast<int>(distinct.size()) * 2);  // ~1 run per cell (bucket collisions may split a few)
}

void test_isolated_particle_density() {
    SimParams p;
    Solver s(p);
    s.add_particle({0, 0, 0}, {}, 1.0);
    s.add_particle({10, 0, 0}, {}, 2.0);  // far outside h
    s.rebuild_neighbors();
    s.compute_densities();
    const double w0 = s.kernels().poly6(0);
    CHECK(w0 > 0);
    CHECK_NEAR(s.densities[0], 1.0 * w0, 1e-12);  // own contribution included
    CHECK_NEAR(s.densities[1], 2.0 * w0, 1e-12);
}

void test_density_uses_per_particle_mass() {
    SimParams p;
    Solver a(p), b(p);
    a.generate_water();
    b.generate_water();
    a.clear_boundary();  // walls have their own masses; compare fluid only
    b.clear_boundary();
    for (auto& m : b.masses) m *= 2;
    a.rebuild_neighbors(); a.compute_densities();
    b.rebuild_neighbors(); b.compute_densities();
    for (int i = 0; i < a.num_of_particles(); ++i) CHECK_NEAR(b.densities[i], 2 * a.densities[i], 1e-9);
}

void test_velocity_clamped_by_magnitude() {
    SimParams p;
    p.velocity_limit = 10;
    Solver s(p);
    s.add_particle({0, 0, 0}, {20, 20, 0}, 1.0);
    s.clamp_velocities();
    CHECK_NEAR(s.velocities[0].length(), 10.0, 1e-12);
    CHECK_NEAR(s.velocities[0].x, s.velocities[0].y, 1e-12);  // direction preserved
}

void test_interaction_queue_coalesces_updates() {
    InteractionQueue q;
    q.push({InteractionType::ATTRACT_REPULSE_START, {0, 0, 0}, {0, 0, 1}, true});
    q.push({InteractionType::ATTRACT_REPULSE_UPDATE, {1, 0, 0}, {0, 0, 1}, true});
    q.push({InteractionType::ATTRACT_REPULSE_UPDATE, {2, 0, 0}, {0, 0, 1}, true});
    auto items = q.drain();
    CHECK(items.size() == 2);
    CHECK(items.size() == 2 && items[1].ray_origin.x == 2);
    CHECK(q.empty());
}

void test_attract_pulls_toward_target() {
    SimParams p;
    Solver s(p);
    s.add_particle({0.5, 0, 0}, {}, 1.0);
    s.rebuild_neighbors();
    s.compute_densities();
    // Camera at (0,0,5) looking down -z; Godot convention passes basis.z = +z.
    s.queue_interaction({InteractionType::ATTRACT_REPULSE_START, {0, 0, 5}, {0, 0, 1}, true});
    s.simulation_step(1.0 / 60);
    CHECK(s.interaction().active);
    CHECK(s.velocities[0].x < 0);  // pulled toward the target near x=0
}

void test_params_roundtrip() {
    SimParams p;
    p.boundary_dim = {1.25, 2.5, 3.75};
    p.speed_of_sound = 123.456;
    p.fluid_dim = {1, 2, 3};
    p.substep_mode = SubstepMode::QUALITY;
    p.seed = 99;
    const std::string path = "params_roundtrip_test.cfg";
    std::ofstream(path) << dump_params(p);
    SimParams q;
    std::string err;
    CHECK(load_params_file(q, path, &err));
    CHECK(dump_params(q) == dump_params(p));
    std::remove(path.c_str());
    CHECK(!set_param(q, "no_such_key", "1", &err));
    CHECK(!set_param(q, "target_density", "abc", &err));
}

void test_default_scene_stable() {
    // 10 s of still water: finite, nothing thrown out, inside the walls, calm.
    SimParams p;
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    const double dt = 1.0 / p.physics_hz;
    for (int f = 0; f < 600; ++f) d.tick(dt);
    SimStats st = s.compute_stats();
    CHECK(st.non_finite == 0);
    CHECK(st.above_domain == 0);
    CHECK(st.avg_density > 0.9 * p.target_density);
    CHECK(st.max_speed < 0.5 * p.velocity_limit);  // never pinned at the safety clamp
    const double r = s.spec().inacurate_radius;
    const Vec3 lo = p.boundary_pos - p.boundary_dim * 0.5;
    const Vec3 hi = p.boundary_pos + p.boundary_dim * 0.5;
    const double tol = p.velocity_limit * dt + r;  // one step of travel past the wall
    for (const Vec3& q : s.positions) {
        CHECK(q.x > lo.x - tol && q.x < hi.x + tol);
        CHECK(q.z > lo.z - tol && q.z < hi.z + tol);
        CHECK(q.y > lo.y - tol);
    }
    std::printf("  after 10 s: avg_density=%.2f avg_pressure=%.0f Pa max_speed=%.3f neighbors avg=%.1f\n",
                st.avg_density, st.avg_pressure, st.max_speed, st.avg_neighbors);
}

void test_deterministic_across_threads() {
    auto run = [](int threads) {
#ifdef _OPENMP
        omp_set_num_threads(threads);
#else
        (void)threads;
#endif
        SimParams p;
        Solver s(p);
        s.generate_water();
        RealtimeDriver d(s);
        for (int f = 0; f < 120; ++f) d.tick(1.0 / p.physics_hz);
        return s.positions;
    };
    int max_threads = 1;
#ifdef _OPENMP
    max_threads = omp_get_max_threads();
#endif
    auto a = run(1);
    auto b = run(std::max(max_threads, 4));
    CHECK(a.size() == b.size());
    CHECK(std::memcmp(a.data(), b.data(), a.size() * sizeof(Vec3)) == 0);  // bitwise identical
#ifdef _OPENMP
    omp_set_num_threads(max_threads);
#endif
}

void test_probe_spec_roundtrip() {
    ProbeSpec a;
    std::string err;
    CHECK(parse_probe_spec("bottom point 0 -0.6 0.25 rate=20 start=1.5 ref=hydrostatic", a, &err));
    CHECK(a.kind == ProbeKind::POINT && a.position.y == -0.6 && a.sample_rate_hz == 20 && a.stats_start_time == 1.5);
    CHECK(a.reference == ProbeReference::HYDROSTATIC);
    ProbeSpec b;
    CHECK(parse_probe_spec(format_probe_spec(a), b, &err));
    CHECK(format_probe_spec(a) == format_probe_spec(b));
    ProbeSpec c;
    CHECK(parse_probe_spec("tank box 1 0 1 -1 -0.8 -1 ref_density=1000", c, &err));
    CHECK(c.kind == ProbeKind::BOX && c.box_min.x == -1 && c.box_max.y == 0);
    CHECK(c.reference == ProbeReference::CONSTANT && c.reference_field == ProbeField::DENSITY);
    CHECK(!parse_probe_spec("bad cone 0 0 0", c, &err));
    CHECK(!parse_probe_spec("p point 0 0", c, &err));
    // Through the config parser: repeatable, names unique.
    SimParams p;
    CHECK(set_param(p, "probe", "a point 0 0 0", &err));
    CHECK(set_param(p, "probe", "b point 1 0 0", &err));
    CHECK(!set_param(p, "probe", "a point 2 0 0", &err));
    CHECK(p.probes.size() == 2);
}

void test_running_stat() {
    RunningStat s;
    for (double x : {2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0}) s.add(x);
    CHECK(s.n == 8);
    CHECK_NEAR(s.mean, 5.0, 1e-12);
    CHECK_NEAR(s.variance(), 32.0 / 7.0, 1e-12);  // sample variance
    CHECK(s.min == 2.0 && s.max == 9.0);
    CHECK_NEAR(s.std_error(), std::sqrt(32.0 / 7.0) / std::sqrt(8.0), 1e-12);
}

void test_point_probe_interpolation() {
    // Inside a resting lattice the Shepard estimate must return rest density,
    // full kernel coverage and a symmetric neighbourhood (consistency ~ 0).
    // SUMMATION: the density field comes from compute_densities() with the
    // lattice-calibrated mass.
    SimParams p;
    p.density_mode = DensityMode::SUMMATION;
    p.auto_knobs.density_mode = false;
    p.boundary_dim = {12, 12, 12};
    p.boundary_pos = {0, 0, 0};
    p.fluid_dim = {12, 12, 12};
    p.fluid_pos = {0, 0, 0};
    p.gravConstant = 0;
    Solver s(p);
    s.generate_water();
    s.rebuild_neighbors();
    s.compute_densities();
    ProbeSpec spec;
    spec.position = {0.05, -0.02, 0.03};  // off-lattice on purpose
    ProbeSample m = s.sample_probe(spec);
    CHECK_NEAR(m.density / p.target_density, 1.0, 1e-3);
    CHECK_NEAR(m.coverage, 1.0, 0.01);
    CHECK(m.consistency < 0.01);
    CHECK(m.particles > 20);
    // Outside the water: no particles, zero coverage.
    spec.position = {0, 50, 0};
    m = s.sample_probe(spec);
    CHECK(m.particles == 0 && m.coverage == 0);
}

void test_probe_sampling_rate_and_reference() {
    SimParams p;
    std::string err;
    CHECK(set_param(p, "probe", "deep point 0 -0.5 0 rate=30 ref=hydrostatic", &err));
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    for (int f = 0; f < 60; ++f) d.tick(1.0 / 60);  // 1 s
    const Probe* pr = s.probes.find("deep");
    CHECK(pr != nullptr);
    if (!pr) return;
    CHECK(pr->pressure.n >= 29 && pr->pressure.n <= 31);  // 30 Hz for 1 s
    CHECK(pr->last.has_reference);
    const double depth = s.initial_surface_y() - (-0.5);
    CHECK_NEAR(pr->last.reference, p.target_density * p.gravConstant * depth, 1e-9);
    CHECK(s.probes.find("missing") == nullptr);
}

void test_accuracy_auto_knobs() {
    // Auto knobs get resolved from the dial; manual ones are kept as set.
    SimParams p;
    Solver s(p);
    const AccuracyBudget& b = s.accuracy_budget();
    CHECK(s.params().speed_of_sound > 0 && s.params().speed_of_sound <= 1480);
    CHECK(s.params().cfl_safety > 0 && s.params().cfl_safety <= 0.4);
    CHECK(s.params().artificial_viscosity > 0);
    CHECK(b.total_estimate > 0);
    CHECK(!b.report().empty());
    // Mach <= 0.1 (weakly-compressible limit) is always enforced on the auto c.
    CHECK(b.speed_scale / s.params().speed_of_sound <= 0.1 + 1e-12);

    std::string err;
    SimParams q;
    CHECK(set_param(q, "speed_of_sound", "123", &err));
    CHECK(!q.auto_knobs.speed_of_sound);
    Solver sq(q);
    CHECK(sq.params().speed_of_sound == 123);
    CHECK(set_param(q, "speed_of_sound", "auto", &err));
    CHECK(q.auto_knobs.speed_of_sound);
    // "auto" survives a dump/load round trip.
    CHECK(dump_params(q).find("speed_of_sound = auto") != std::string::npos);

    // An uncalibrated time model never tightens dt below the stability value;
    // a calibrated one may (fine dial -> smaller cfl).
    SimParams fine;
    fine.order_of_inacuracy = 22;
    Solver uncal(fine);
    CHECK_NEAR(uncal.params().cfl_safety, 0.4, 1e-12);
    CHECK(uncal.params().integrator == Integrator::SYMPLECTIC_EULER);
    fine.error_model.time_calibrated = true;
    Solver cal(fine);
    // Calibrated: a higher-order integrator at a big step beats Euler at a tiny one.
    CHECK(cal.params().integrator != Integrator::SYMPLECTIC_EULER);
    // ...unless the user pins Euler: then the step shrinks instead.
    fine.integrator = Integrator::SYMPLECTIC_EULER;
    fine.auto_knobs.integrator = false;
    Solver pinned(fine);
    CHECK(pinned.params().cfl_safety < 0.4);
}

void test_integrators_agree_and_converge() {
    // A short dam-break-like slump: all three integrators must stay finite and
    // agree closely at a small step; Verlet and RK4 must be closer to the
    // RK4-at-half-step reference than Euler is.
    auto run = [](Integrator it, double cfl) {
        SimParams p;
        p.order_of_inacuracy = 26;
        p.boundary_dim = {1.0, 1.0, 0.5};
        p.boundary_pos = {0, 0, 0};
        p.fluid_dim = {0.5, 0.6, 0.5};
        p.fluid_pos = {-0.25, -0.2, 0};
        p.integrator = it;
        p.auto_knobs.integrator = false;
        p.cfl_safety = cfl;
        p.auto_knobs.cfl_safety = false;
        p.max_substeps = 100000;
        Solver s(p);
        s.generate_water();
        RealtimeDriver d(s);
        for (int f = 0; f < 12; ++f) d.tick(1.0 / 60);  // 0.2 s
        // Particle data is reordered every step: compare particles by stable id.
        std::vector<Vec3> by_id(s.num_of_particles());
        for (int i = 0; i < s.num_of_particles(); ++i) by_id[s.particle_ids[i]] = s.positions[i];
        return by_id;
    };
    const auto ref = run(Integrator::RK4, 0.1);
    auto err = [&](const std::vector<Vec3>& x) {
        double e = 0;
        for (size_t i = 0; i < x.size(); ++i) e = std::max(e, distance(x[i], ref[i]));
        return e;
    };
    const double e_euler = err(run(Integrator::SYMPLECTIC_EULER, 0.2));
    const double e_verlet = err(run(Integrator::VERLET, 0.2));
    const double e_rk4 = err(run(Integrator::RK4, 0.2));
    std::printf("  max position difference vs RK4(cfl 0.1) after 0.2 s: Euler %.3g m, Verlet %.3g m, RK4 %.3g m\n",
                e_euler, e_verlet, e_rk4);
    CHECK(std::isfinite(e_euler) && std::isfinite(e_verlet) && std::isfinite(e_rk4));
    CHECK(e_verlet < e_euler);
    CHECK(e_rk4 < e_euler);
}

void test_accuracy_budget_balanced() {
    // Every auto knob keeps its estimated error <= balance_fraction * spatial error,
    // unless a hard limit (stability, Mach 0.1, real water) binds it.
    for (double dial : {27.0, 25.0, 22.0, 18.0}) {
        SimParams p;
        p.order_of_inacuracy = dial;
        Solver s(p);
        const AccuracyBudget& b = s.accuracy_budget();
        double spatial = -1;
        for (const auto& e : b.sources)
            if (e.knob == "order_of_inacuracy") spatial = e.estimate;
        CHECK(spatial > 0);
        for (const auto& e : b.sources) {
            if (!e.automatic || e.estimate < 0) continue;
            const bool limited = e.setting.find("limit") != std::string::npos ||
                                 e.setting.find("capped") != std::string::npos ||
                                 e.setting.find("floor") != std::string::npos;
            if (!limited) CHECK(e.estimate <= p.balance_fraction * spatial * (1 + 1e-9));
        }
    }
    // A finer dial never gives a larger estimated total error.
    double prev = 1e300;
    for (double dial = 28; dial >= 20; dial -= 0.5) {
        SimParams p;
        p.order_of_inacuracy = dial;
        Solver s(p);
        CHECK(s.accuracy_budget().total_estimate <= prev * (1 + 1e-12));
        prev = s.accuracy_budget().total_estimate;
    }
}

void test_surface_tension_laplace() {
    // A spherical droplet (zero gravity, no walls). CSF force density is
    // sigma * kappa * grad(c); integrated over the droplet, its inward radial
    // part is sigma * (2/R) * 4 pi R^2 = 8 pi sigma R (Laplace's law). Every
    // surface particle must be pulled inward, never pushed out.
    SimParams p;
    p.order_of_inacuracy = 26;
    p.gravConstant = 0;
    p.surface_tension = 5.0;  // large, so the CSF part dominates the check
    p.auto_knobs.surface_tension = false;
    Solver s(p);
    const double sp = s.spec().particle_spacing;
    const double R = 12 * sp;
    for (int i = -14; i <= 14; ++i)
        for (int j = -14; j <= 14; ++j)
            for (int k = -14; k <= 14; ++k) {
                const Vec3 x{i * sp, j * sp, k * sp};
                if (x.length() <= R) s.add_particle(x, {}, s.particle_mass());
            }
    s.rebuild_neighbors();
    s.compute_densities();
    for (auto& d : s.densities) d = p.target_density;  // isolate CSF from the surface density deficit
    s.clear_derivatives();
    s.add_surface_tension_acceleration();
    double inward = 0;
    int outward_pushed = 0, active = 0;
    for (int i = 0; i < s.num_of_particles(); ++i) {
        const Vec3 a = s.accelerations[i];
        if (a.length() == 0) continue;
        ++active;
        const double radial = a.dot(s.positions[i].normalized());
        inward += -radial * s.masses[i];
        if (radial > 0) ++outward_pushed;
    }
    const double expected = 8 * PI * p.surface_tension * R;
    std::printf("  droplet R=%.3f m (%d particles, %d at the surface): inward force %.4g N, Laplace 8 pi sigma R = %.4g N (%.0f%%)\n",
                R, s.num_of_particles(), active, inward, expected, 100 * inward / expected);
    CHECK(active > 0);
    CHECK(outward_pushed == 0);
    // Measured +8% (curvature +20%, one-sided area -10%); guard against regressions.
    CHECK_NEAR(inward / expected, 1.0, 0.2);
}

SimParams dam_break_params() {
    SimParams p;
    p.order_of_inacuracy = 25.8;
    p.boundary_dim = {2.0, 1.2, 0.5};
    p.boundary_pos = {0, 0, 0};
    p.fluid_dim = {0.6, 0.6, 0.5};
    p.fluid_pos = {-0.7, -0.3, 0};
    p.max_substeps = 100000;
    return p;
}

void test_wall_backstop_idle() {
    // With boundary particles, the boundary particles are the wall: the
    // handle_bounds backstop must never fire in normal operation. (It used to
    // fire on 10-24% of particles every step, which capped Verlet/RK4 at
    // first order and distorted the near-wall physics.)
    SimParams p = dam_break_params();
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    int still_contacts = 0, max_contacts = 0;
    s.evaluate();
    still_contacts = s.last_wall_contacts;  // still water at t = 0: the wall guard must be idle
    for (int f = 0; f < 60; ++f) {  // 1 s of a dam break: the surge hits the far wall
        d.tick(1.0 / 60);
        max_contacts = std::max(max_contacts, s.last_wall_contacts);
    }
    std::printf("  backstop hits %lld, velocity clamp hits %lld over 1 s; wall guard: %d at rest, max %d in the surge\n",
                s.total_backstop_hits, s.total_clamp_hits, still_contacts, max_contacts);
    CHECK(still_contacts == 0);
    CHECK(s.total_backstop_hits == 0);
    CHECK(s.total_clamp_hits == 0);
}

// A tank periodic along x and z: a 6 x 6 spacing patch of an infinite layer.
SimParams periodic_params(int depth_cells) {
    SimParams p;
    p.order_of_inacuracy = 25.0;  // spacing ~0.067 m, h ~0.165 m
    const double s = FluidSpec::water(p.order_of_inacuracy, p.smoothing_rad_mult).particle_spacing;
    const double r = FluidSpec::water(p.order_of_inacuracy, p.smoothing_rad_mult).inacurate_radius;
    const int cells = 6;  // period 6 s = 0.40 m > 2 h
    const double w = (cells - 1) * s + 2 * r + 1e-6;  // lattice_extent gives cells points
    p.boundary_dim = {w, 1.0, w};
    p.boundary_pos = {0, 0, 0};
    p.fluid_dim = {w, depth_cells * s + 1e-6, w};
    p.fluid_pos = {0, -0.5 + r - 0.5 * s + 0.5 * depth_cells * s, 0};
    p.periodic_x = p.periodic_z = true;
    p.max_substeps = 100000;
    return p;
}

void test_periodic_translation_invariance() {
    // Shifting every fluid particle by whole lattice cells along a periodic axis
    // (wrapping around) maps the system onto itself, floor included: every
    // particle must feel the same force. Catches any pair that misses the
    // minimum image or any neighbour missed across a face.
    SimParams p = periodic_params(5);
    p.body_force = {0.5, 0, 0.3};
    Solver s(p);
    s.generate_water();
    CHECK(s.periodicity().length[0] > 0 && s.periodicity().length[2] > 0);
    RealtimeDriver d(s);
    for (int f = 0; f < 20; ++f) d.tick(1.0 / 60);  // a flowing, disordered state
    s.evaluate();
    std::vector<Vec3> a0(s.num_of_particles());
    std::vector<real> r0(s.num_of_particles());
    for (int i = 0; i < s.num_of_particles(); ++i) {
        a0[s.particle_ids[i]] = s.accelerations[i];
        r0[s.particle_ids[i]] = s.density_rates[i];
    }
    const double sp = s.spec().particle_spacing;
    for (auto& x : s.positions) x = s.periodicity().wrap(x + Vec3{3 * sp, 0, 2 * sp});
    s.evaluate();
    double worst = 0, scale = 0, worst_rate = 0;
    for (int i = 0; i < s.num_of_particles(); ++i) {
        const uint32_t id = s.particle_ids[i];
        worst = std::max(worst, (s.accelerations[i] - a0[id]).length());
        worst_rate = std::max(worst_rate, std::fabs(s.density_rates[i] - r0[id]));
        scale = std::max(scale, a0[id].length());
    }
    std::printf("  %d particles, period %.3f x %.3f m: max force change after the shift %.3g m/s^2 (of %.3g), "
                "density rate %.3g\n",
                s.num_of_particles(), s.periodicity().length[0], s.periodicity().length[2], worst, scale, worst_rate);
    CHECK(worst < 1e-8 * std::max(scale, 1.0));
    CHECK(worst_rate < 1e-6);
}

void test_periodic_still_water() {
    // Periodic still water: stays still, nothing escapes, every particle stays
    // in the period, and the wall safety nets are idle.
    SimParams p = periodic_params(6);
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    for (int f = 0; f < 120; ++f) d.tick(1.0 / 60);
    const SimStats st = s.compute_stats();
    const Periodicity& per = s.periodicity();
    int outside = 0;
    for (const auto& x : s.positions)
        for (int a : {0, 2})
            if (x[a] < per.lo[a] || x[a] >= per.lo[a] + per.length[a]) ++outside;
    std::printf("  2 s: KE %.3g J, max speed %.3g m/s, outside the period %d, backstop %lld, wall guard %d\n",
                st.kinetic_energy, st.max_speed, outside, s.total_backstop_hits, s.last_wall_contacts);
    CHECK(outside == 0);
    CHECK(s.total_backstop_hits == 0);
    CHECK(st.max_speed < 0.05);
}

void test_periodic_channel_flow() {
    // Open-channel flow: an infinite layer of depth H on a no-slip floor,
    // driven along x by a body force f (periodic x and z, free surface on top).
    // Steady laminar solution: u(y) = f / (2 nu) * y (2H - y), y from the wall.
    // Checks the profile's SHAPE; the fitted amplitude gives the effective
    // viscosity, real plus artificial (printed: what roadmap item 7 measures).
    SimParams p = periodic_params(6);
    p.dynamic_viscosity = 50;  // nu = 0.05 m^2/s: laminar, steady within a few s
    const double nu = p.dynamic_viscosity / p.target_density;
    p.body_force = {0.03, 0, 0};
    Solver s(p);
    s.generate_water();
    const double sp = s.spec().particle_spacing;
    double y_lo = 1e9, y_hi = -1e9;
    for (const auto& x : s.positions) {
        y_lo = std::min(y_lo, x.y);
        y_hi = std::max(y_hi, x.y);
    }
    const double y_wall = y_lo - 0.5 * sp, H = y_hi + 0.5 * sp - y_wall;
    RealtimeDriver d(s);
    for (int f = 0; f < 360; ++f) d.tick(1.0 / 60);  // 6 s ~ 6 slowest-mode decay times
    // Fit u = A phi(y), phi = y (2H - y), then the RMS misfit relative to u_max.
    double num = 0, den = 0;
    for (int i = 0; i < s.num_of_particles(); ++i) {
        const double y = s.positions[i].y - y_wall, phi = y * (2 * H - y);
        num += s.velocities[i].x * phi;
        den += phi * phi;
    }
    const double A = num / den, u_max = A * H * H;
    double mis = 0, vz = 0;
    for (int i = 0; i < s.num_of_particles(); ++i) {
        const double y = s.positions[i].y - y_wall;
        mis += std::pow(s.velocities[i].x - A * y * (2 * H - y), 2);
        vz += s.velocities[i].z * s.velocities[i].z;
    }
    mis = std::sqrt(mis / s.num_of_particles()) / u_max;
    vz = std::sqrt(vz / s.num_of_particles());  // RMS cross-flow velocity (particle noise)
    {
        std::vector<double> su(64, 0), sy(64, 0);
        std::vector<int> cnt(64, 0);
        for (int i = 0; i < s.num_of_particles(); ++i) {
            const double y = s.positions[i].y - y_wall;
            const int k = std::clamp(static_cast<int>(y / sp), 0, 63);
            su[k] += s.velocities[i].x;
            sy[k] += y;
            ++cnt[k];
        }
        for (int k = 0; k < 64; ++k)
            if (cnt[k])
                std::printf("    layer y=%.3f  u=%.4f  analytic(real nu)=%.4f  n=%d\n", sy[k] / cnt[k], su[k] / cnt[k],
                            p.body_force.x / (2 * nu) * (sy[k] / cnt[k]) * (2 * H - sy[k] / cnt[k]), cnt[k]);
    }
    const double nu_eff = p.body_force.x / (2 * A);
    std::printf("  depth %.3f m: u_max %.4f m/s (analytic with real nu %.4f); profile misfit %.1f%% of u_max; "
                "effective nu %.4f = %.2f x real (artificial viscosity adds the rest); RMS |w| %.2g\n",
                H, u_max, p.body_force.x * H * H / (2 * nu), 100 * mis, nu_eff, nu_eff / nu, vz);
    CHECK(u_max > 0);
    CHECK(mis < 0.10);
    CHECK(nu_eff > 0.9 * nu);  // can't be less viscous than the real fluid
    CHECK(vz < 0.1 * u_max);
}

// A water block on the floor, under weak gravity, relaxes into a spherical cap whose
// edge angle is the contact angle: tan(theta / 2) = cap height / base radius.
// Returns the measured angle [degrees].
double settled_contact_angle(double theta_deg, double seconds, bool verbose) {
    SimParams p;
    p.order_of_inacuracy = 25.0;  // spacing ~0.067 m
    p.boundary_dim = {2.4, 1.6, 2.4};
    p.boundary_pos = {0, 0, 0};
    p.fluid_dim = {0.8, 0.4, 0.8};
    p.fluid_pos = {0, -0.6, 0};  // on the floor (y = -0.8)
    // Weak gravity keeps a non-wetting drop on the floor (with g = 0 it bounces
    // off: surface energy released into motion). Bond rho g R^2 / sigma ~ 0.2:
    // the cap stays close to spherical.
    p.gravConstant = 0.05;
    p.auto_knobs.surface_tension = false;
    p.surface_tension = 20;       // N/m: capillary time ~1 s at this size
    p.dynamic_viscosity = 50;     // overdamped: creeps into equilibrium instead of bouncing
    p.characteristic_speed = 1.0;
    p.contact_angle = theta_deg;
    p.calibrate_time_error = false;
    p.max_substeps = 100000;
    Solver s(p);
    s.generate_water();
    const double sp = s.spec().particle_spacing;
    double y_floor = 1e9;
    for (const auto& x : s.positions) y_floor = std::min(y_floor, x.y);
    y_floor -= 0.5 * sp;  // wall surface
    RealtimeDriver d(s);
    for (int f = 0; f < static_cast<int>(seconds * 60); ++f) d.tick(1.0 / 60);
    // Cap height: top of the highest particle. Base radius: horizontal extent of
    // the particles in the first layer, from the centroid (+ half a spacing).
    Vec3 c{};
    for (const auto& x : s.positions) c += x;
    c = c / s.num_of_particles();
    double top = -1e9, base = 0;
    for (const auto& x : s.positions) {
        top = std::max(top, x.y + 0.5 * sp);
        if (x.y < y_floor + sp) base = std::max(base, std::hypot(x.x - c.x, x.z - c.z) + 0.5 * sp);
    }
    const double hcap = top - y_floor;
    const double measured = 2 * std::atan(hcap / base) * 180 / PI;
    if (verbose)
        std::printf("  theta %5.1f: cap height %.3f m, base radius %.3f m -> measured %.1f deg (KE %.3g J)\n", theta_deg,
                    hcap, base, measured, s.compute_stats().kinetic_energy);
    return measured;
}

void test_contact_angle_droplet() {
    // Wetting: lower contact angles spread the water, higher ones bead it up.
    // Measured sweep at this size (cap ~6 particles high), set -> settled:
    // 0 -> 31, 30 -> 36, 60 -> 60, 90 -> 82, 120 -> 100, 150 -> 83, 180 -> 80.
    // Faithful 30-90 deg; low angles limited by the one-particle film; above
    // ~120 deg it saturates (strongly non-wetting surfaces not reproduced).
    const double a60 = settled_contact_angle(60, 6, true);
    const double a120 = settled_contact_angle(120, 6, true);
    CHECK(std::fabs(a60 - 60) < 10);
    CHECK(a120 > a60 + 25);
    CHECK(std::fabs(a120 - 120) < 25);
}

// 2D Taylor-Green vortex in a fully periodic box (no walls, g = 0):
//   u = U sin(kx) cos(ky), v = -U cos(kx) sin(ky), k = 2 pi / L,
// kinetic energy decays as exp(-4 nu k^2 t). The fitted rate gives the
// scheme's EFFECTIVE viscosity: real + artificial + any other dissipation.
double taylor_green_nu_eff(double vc, bool verbose) {
    SimParams p;
    p.order_of_inacuracy = 25.0;  // spacing ~0.067 m
    const FluidSpec fs = FluidSpec::water(p.order_of_inacuracy, p.smoothing_rad_mult);
    const int cells = 12;  // L = 12 spacings ~0.8 m (> 2 h)
    const double w = (cells - 1) * fs.particle_spacing + 2 * fs.inacurate_radius + 1e-6;
    p.boundary_dim = {w, w, w};
    p.boundary_pos = {0, 0, 0};
    p.fluid_dim = {w, w, w};
    p.fluid_pos = {0, 0, 0};
    p.periodic_x = p.periodic_y = p.periodic_z = true;
    p.gravConstant = 0;
    p.dynamic_viscosity = 1.0;  // nu 1e-3
    const double U = 0.1;
    p.characteristic_speed = U;
    p.vorticity_confinement = vc;
    p.calibrate_time_error = false;
    p.max_substeps = 100000;
    Solver s(p);
    s.generate_water();
    const Periodicity& per = s.periodicity();
    const double L = per.length[0], k = 2 * PI / L;
    for (int i = 0; i < s.num_of_particles(); ++i) {
        const double x = s.positions[i].x - per.lo[0], y = s.positions[i].y - per.lo[1];
        s.velocities[i] = {U * std::sin(k * x) * std::cos(k * y), -U * std::cos(k * x) * std::sin(k * y), 0};
        // matching pressure field, so the start is free of acoustic transients
        const double pr = p.target_density * U * U / 4 * (std::cos(2 * k * x) + std::cos(2 * k * y));
        s.densities[i] = s.density_from_pressure(pr);
    }
    RealtimeDriver d(s);
    auto ke_at = [&](double t) {
        while (s.time < t - 1e-9) d.tick(1.0 / 60);
        return s.compute_stats().kinetic_energy;
    };
    const double t1 = 0.5, t2 = 2.0;
    const double e1 = ke_at(t1), e2 = ke_at(t2);
    const double nu_eff = std::log(e1 / e2) / (4 * k * k * (t2 - t1));
    const double nu = p.dynamic_viscosity / p.target_density;
    if (verbose)
        std::printf("  vorticity_confinement %.2f: KE %.4g -> %.4g J over %.1f s; effective nu %.3g = %.2f x real (%d particles)\n",
                    vc, e1, e2, t2 - t1, nu_eff, nu_eff / nu, s.num_of_particles());
    return nu_eff / nu;
}

void test_taylor_green_dissipation() {
    // Measures numerical dissipation (artificial viscosity etc.) on the standard
    // benchmark, and that vorticity confinement counteracts it.
    // Measured (dial 25, 12^3, auto alpha), effective nu / real for eps
    // 0 / 0.005 / 0.01 / 0.02 / 0.05 / 0.1 / 0.5: 1.33 / 1.31 / 1.29 / 1.26 /
    // 1.14 / 0.88 / -0.62 (energy grows). The open channel gives 1.35 at eps 0.
    const double off = taylor_green_nu_eff(0, true);
    const double on = taylor_green_nu_eff(0.05, true);
    CHECK(off > 0.9);           // never less dissipative than the real fluid
    CHECK(off < 10);            // and the vortex is not destroyed
    CHECK(on < off - 0.1);      // confinement puts energy back
    CHECK(on > 0.5);            // ... without spinning the flow up
}

// Fully periodic box of still water, g = 0: lx x ly x lz cells.
SimParams periodic_box_params(int lx, int ly, int lz) {
    SimParams p;
    p.order_of_inacuracy = 25.0;  // spacing ~0.067 m
    const FluidSpec fs = FluidSpec::water(p.order_of_inacuracy, p.smoothing_rad_mult);
    auto len = [&](int n) { return (n - 1) * fs.particle_spacing + 2 * fs.inacurate_radius + 1e-6; };
    p.boundary_dim = {len(lx), len(ly), len(lz)};
    p.boundary_pos = {0, 0, 0};
    p.fluid_dim = p.boundary_dim;
    p.fluid_pos = {0, 0, 0};
    p.periodic_x = p.periodic_y = p.periodic_z = true;
    p.gravConstant = 0;
    p.calibrate_time_error = false;
    p.max_substeps = 100000;
    return p;
}

void test_thruster_momentum_exact() {
    // In a fully periodic box with no gravity the thruster is the only external
    // force: the fluid's total momentum must be exactly -T t along the axis
    // (every other force acts in equal and opposite pairs).
    SimParams p = periodic_box_params(12, 8, 8);
    p.characteristic_speed = 0.5;
    ThrusterSpec t;
    t.name = "prop";
    t.center = {0, 0, 0};
    t.axis = {1, 0, 0};
    t.radius = 0.15;
    t.thrust = 2.0;
    t.torque = 0.1;
    p.thrusters.push_back(t);
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    for (int f = 0; f < 30; ++f) d.tick(1.0 / 60);
    Vec3 P{}, Lx{};
    for (int i = 0; i < s.num_of_particles(); ++i) P += s.velocities[i] * s.masses[i];
    const ActuatorDisk& a = s.thrusters()[0];
    const double expected = -t.thrust * s.time;
    std::printf("  t = %.3f s: fluid momentum (%.6f, %.2g, %.2g) kg m/s, expected (%.6f, 0, 0); disk: %d particles, "
                "immersion %.3f, delivered %.3f N, inflow %.3f m/s\n",
                s.time, P.x, P.y, P.z, expected, a.particles, a.immersion, a.thrust_applied, a.inflow);
    CHECK(a.particles > 0);
    CHECK_NEAR(a.immersion, 1.0, 1e-12);
    CHECK_NEAR(P.x, expected, 1e-6 * std::fabs(expected));
    CHECK(std::fabs(P.y) < 1e-6 * std::fabs(expected) && std::fabs(P.z) < 1e-6 * std::fabs(expected));
    CHECK(a.inflow > 0);  // fluid driven through the disk along -axis
}

void test_thruster_bollard_momentum_theory() {
    // Bollard pull: a disk of area A pushing T into still water induces
    // v = sqrt(T / (2 rho A)) through itself (Rankine-Froude momentum theory,
    // infinite fluid; the far wake reaches 2 v). Periodic domain: a row of
    // disks 1.2 m apart (9% blockage), measured before the wake wraps around.
    SimParams p = periodic_box_params(45, 18, 18);  // 3.0 x 1.2 x 1.2 m
    p.characteristic_speed = 0.5;
    ThrusterSpec t;
    t.name = "prop";
    t.center = {-0.9, 0, 0};
    t.axis = {-1, 0, 0};  // pushes the vehicle -x, the jet goes +x
    t.radius = 0.2;
    t.thrust = 10.0;
    p.thrusters.push_back(t);
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    const double A = PI * t.radius * t.radius;
    const double v_theory = std::sqrt(t.thrust / (2 * p.target_density * A));
    double inflow = 0;
    int samples = 0;
    while (s.time < 3.0 - 1e-9) {
        d.tick(1.0 / 60);
        if (s.time > 2.0) {  // the disk flow has developed (~5 disk diameters of fluid passed)
            inflow += s.thrusters()[0].inflow;
            ++samples;
        }
    }
    inflow /= samples;
    std::printf("  %d particles, disk radius %.2f m (%.1f spacings): induced velocity %.4f m/s, momentum theory %.4f "
                "(%+.0f%%)\n",
                s.num_of_particles(), t.radius, t.radius / s.spec().particle_spacing, inflow, v_theory,
                100 * (inflow / v_theory - 1));
    CHECK(std::fabs(inflow / v_theory - 1) < 0.35);
}

void test_thruster_drives_free_body() {
    // A neutrally buoyant free box with a thruster behind it, g = 0, periodic
    // box: the reaction pushes the box forward, the jet pushes the water back,
    // and body + fluid momentum stays ~0 (the fluid/body coupling is a
    // first-order splitting, so not to round-off).
    SimParams p = periodic_box_params(24, 12, 12);
    p.characteristic_speed = 0.5;
    BodySpec b;
    b.name = "hull";
    b.shape = BodyShape::BOX;
    b.center = {0.2, 0, 0};
    b.half = {0.2, 0.1, 0.1};
    b.motion = BodyMotion::FREE;
    b.density = 1000;
    p.bodies.push_back(b);
    ThrusterSpec t;
    t.name = "stern";
    t.center = {-0.25, 0, 0};
    t.axis = {1, 0, 0};
    t.radius = 0.12;
    t.thrust = 2.0;
    t.body = "hull";
    p.thrusters.push_back(t);
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    const Vec3 x0 = s.bodies()[0].x;
    for (int f = 0; f < 60; ++f) d.tick(1.0 / 60);
    const Body& body = s.bodies()[0];
    Vec3 Pf{};
    for (int i = 0; i < s.num_of_particles(); ++i) Pf += s.velocities[i] * s.masses[i];
    const Vec3 Pb = body.v_com * body.mass;
    const double impulse = t.thrust * s.time;
    std::printf("  1 s: hull moved %.4f m, velocity %.4f m/s; momentum hull %.3f + fluid %.3f = %.3f kg m/s "
                "(thrust impulse %.2f); disk %d particles, delivered %.3f N\n",
                body.x.x - x0.x, body.v.x, Pb.x, Pf.x, Pb.x + Pf.x, impulse, s.thrusters()[0].particles,
                s.thrusters()[0].thrust_applied);
    CHECK(body.v.x > 0 && body.x.x > x0.x);
    CHECK(std::fabs(Pb.x + Pf.x) < 0.1 * impulse);
    // The thruster moved with the hull (its pose is from the last evaluation,
    // one substep before the body's final move, so compare the lever arm).
    CHECK_NEAR((s.thrusters()[0].center - body.x).length(), (t.center - x0).length(), 2e-3);
}

void test_propeller_curve_parsing() {
    // Open-water table: interpolation between points, flat beyond the ends; and
    // the linear form a + b J with its zero-thrust advance ratio.
    const char* path = "propeller_curve_test.txt";
    {
        std::ofstream f(path);
        f << "# J KT KQ\n0.0 0.40 0.050\n0.5 0.25 0.035\n1.0 0.05 0.015\n";
    }
    ThrusterSpec s;
    std::string err;
    CHECK(parse_thruster_spec(std::string("p 0 0 0 1 0 0 radius=0.1 rpm=600 curve=") + path, s, &err));
    std::remove(path);
    CHECK(s.propeller() && s.propeller_curve.table.size() == 3);
    real KT = 0, KQ = 0, lo = 0, hi = 0;
    s.propeller_curve.coefficients(0.25, &KT, &KQ);
    CHECK_NEAR(KT, 0.325, 1e-12);
    CHECK_NEAR(KQ, 0.0425, 1e-12);
    s.propeller_curve.coefficients(2.0, &KT, &KQ);
    CHECK_NEAR(KT, 0.05, 1e-12);
    s.propeller_curve.j_range(&lo, &hi);
    CHECK(lo == 0 && hi == 1.0);
    ThrusterSpec l;
    CHECK(parse_thruster_spec("p 0 0 0 1 0 0 radius=0.1 rpm=600 kt=0.4,-0.4 kq=0.05,-0.04", l, &err));
    l.propeller_curve.coefficients(0.5, &KT, &KQ);
    CHECK_NEAR(KT, 0.2, 1e-12);
    CHECK_NEAR(KQ, 0.03, 1e-12);
    l.propeller_curve.j_range(&lo, &hi);
    CHECK_NEAR(hi, 1.0, 1e-12);
    ThrusterSpec back;  // round trip through the config format
    CHECK(parse_thruster_spec(format_thruster_spec(l), back, &err));
    CHECK(back.propeller() && back.rpm == 600 && back.propeller_curve.kt[1] == -0.4);
    // Thrust allocation inverts the curve.
    for (double va : {0.0, 0.2, 0.5}) {
        const double rpm = l.propeller_curve.rpm_for_thrust(1000, 0.2, 3.0, va, 3000);
        CHECK_NEAR(l.propeller_curve.evaluate(1000, 0.2, rpm / 60, va).thrust, 3.0, 1e-6);
    }
    CHECK(l.propeller_curve.rpm_for_thrust(1000, 0.2, -3.0, 0, 3000) < 0);
    CHECK_NEAR(l.propeller_curve.rpm_for_thrust(1000, 0.2, 1e6, 0, 3000), 3000, 1e-9);  // saturates
}

// A propeller (D = 0.3 m, K_T = 0.4 - 0.4 J, K_Q = 0.05 - 0.04 J) at fixed rpm
// in a fully periodic box whose water flows past it at U along -axis (the
// propeller "advancing" at U). Returns {estimated V_a, mean current, J, thrust}.
std::array<double, 4> propeller_in_current(double U, double rpm, double seconds) {
    SimParams p = periodic_box_params(16, 10, 10);
    p.characteristic_speed = 1.0;
    ThrusterSpec t;
    std::string err;
    char line[256];
    std::snprintf(line, sizeof line, "prop 0 0 0 1 0 0 radius=0.15 rpm=%g kt=0.4,-0.4 kq=0.05,-0.04", rpm);
    if (!parse_thruster_spec(line, t, &err)) std::printf("%s\n", err.c_str());
    p.thrusters.push_back(t);
    Solver s(p);
    s.generate_water();
    for (auto& v : s.velocities) v = {-U, 0, 0};
    RealtimeDriver d(s);
    while (s.time < seconds - 1e-9) d.tick(1.0 / 60);
    double mean = 0;
    for (const auto& v : s.velocities) mean += -v.x;
    mean /= s.num_of_particles();
    const ActuatorDisk& a = s.thrusters()[0];
    return {a.advance_speed, mean, a.J, a.thrust_applied};
}

void test_propeller_open_water() {
    const double rpm = 120, n = rpm / 60, D = 0.3;
    const double scale = 1000 * n * n * std::pow(D, 4);  // rho n^2 D^4
    // Bollard: no current, J must come out ~0 and the thrust ~rho n^2 D^4 K_T(0).
    const auto b = propeller_in_current(0, rpm, 1.5);
    // Advancing at U = 0.3 m/s: J = U / (n D) = 0.5, K_T = 0.2.
    const auto c = propeller_in_current(0.3, rpm, 1.5);
    std::printf("  bollard: V_a %.3f m/s, J %.3f, thrust %.3f N (curve at J=0: %.3f N)\n", b[0], b[2], b[3], scale * 0.4);
    std::printf("  current %.3f m/s: V_a %.3f m/s (%+.0f%%), J %.3f (nominal %.3f), thrust %.3f N (curve at nominal J: %.3f N)\n",
                c[1], c[0], 100 * (c[0] / c[1] - 1), c[2], c[1] / (n * D), c[3], scale * (0.4 - 0.4 * c[1] / (n * D)));
    CHECK(b[2] < 0.15);
    CHECK(std::fabs(c[0] / c[1] - 1) < 0.2);
    CHECK(c[3] < b[3]);  // advancing unloads the propeller
}

void test_vehicle_propeller_rpm() {
    // Fossen backend: the stern propeller at a fixed rpm settles at the surge
    // speed U where its open-water thrust at J = U / (n D) equals the hull's
    // surge damping, rho n^2 D^4 (a + b J) = d1 U + d2 U^2. And its shaft
    // torque reacts on the hull (rolls it the other way).
    VehicleSpec v;
    v.name = "hull";
    v.hull_mass = 36.7;
    v.trim_mass = 1;
    v.volume = 0.0377;
    v.hull_cg = {0, -0.02, 0};
    v.hull_inertia = Mat3::identity() * 0.5;
    v.linear_damping[0] = 2;
    v.quadratic_damping[0] = 8;
    v.added_mass[0] = 3.8;
    for (int a = 1; a < 6; ++a) v.linear_damping[a] = 20;
    Thruster t;
    t.position = {-0.6, 0, 0};
    t.direction = {1, 0, 0};
    t.radius = 0.04;
    t.max_rpm = 3000;
    t.propeller.kt[0] = 0.4;
    t.propeller.kt[1] = -0.4;
    t.propeller.kq[0] = 0.05;
    t.propeller.kq[1] = -0.04;
    v.thrusters.push_back(t);
    const double rpm = 1500, n = rpm / 60, D = 0.08;
    // Analytic steady speed (bisection on thrust - drag).
    auto excess = [&](double U) {
        return 1000 * n * n * std::pow(D, 4) * (0.4 - 0.4 * U / (n * D)) - (2 * U + 8 * U * U);
    };
    double lo = 0, hi = n * D;
    for (int k = 0; k < 80; ++k) (excess(0.5 * (lo + hi)) > 0 ? lo : hi) = 0.5 * (lo + hi);
    const double U_theory = 0.5 * (lo + hi);
    FossenVehicle f(v, 10);  // deep: surface far away
    ActuatorCommand c;
    c.thrust.assign(1, 0);
    c.rpm.assign(1, rpm);
    f.command(c);
    for (int k = 0; k < 6000; ++k) f.step(0.01);  // 60 s
    const SensorReadings s = f.sense();
    std::printf("  1500 rpm: surge %.4f m/s, analytic steady %.4f m/s; roll rate %.2g rad/s (shaft torque reaction)\n",
                s.velocity_body.x, U_theory, s.angular_rate.x);
    CHECK_NEAR(s.velocity_body.x, U_theory, 0.005 * U_theory);
    CHECK(f.nu[3] != 0 || std::fabs(euler_from_rotation(s.orientation).x) > 1e-6);  // torque reaction acts
    // The thrust allocation helper reproduces the steady point: the rpm for the
    // steady drag at U_theory is 1500.
    CHECK_NEAR(thruster_rpm_for_thrust(v, 0, 2 * U_theory + 8 * U_theory * U_theory, U_theory), rpm, 0.5);
}

void test_sph_vehicle_rpm_reaches_disk() {
    // SPH backend: an rpm-driven vehicle thruster becomes an actuator disk on the
    // hull with the same curve, and the rpm command reaches it.
    SimParams p = periodic_box_params(16, 8, 8);
    p.characteristic_speed = 0.5;
    BodySpec b;
    b.name = "hull";
    b.shape = BodyShape::BOX;
    b.center = {0.2, 0, 0};
    b.half = {0.2, 0.1, 0.1};
    b.motion = BodyMotion::FREE;
    p.bodies.push_back(b);
    VehicleSpec v;
    v.name = "hull";
    v.gravity = 0;
    Thruster t;
    t.position = {-0.45, 0, 0};
    t.direction = {1, 0, 0};
    t.radius = 0.12;
    t.max_rpm = 150;
    t.propeller.kt[0] = 0.4;
    t.propeller.kt[1] = -0.4;
    t.propeller.kq[0] = 0.05;
    t.propeller.kq[1] = -0.04;
    v.thrusters.push_back(t);
    add_vehicle_actuator_disks(v, p);
    CHECK(p.thrusters.size() == 1 && p.thrusters[0].propeller());
    Solver s(p);
    s.generate_water();
    SphVehicle sv(s, v);
    ActuatorCommand c;
    c.thrust.assign(1, 0);
    c.rpm.assign(1, 200);  // clamped to max_rpm
    sv.command(c);
    for (int k = 0; k < 10; ++k) sv.step(1.0 / 60);
    const ActuatorDisk& a = s.thrusters()[0];
    std::printf("  disk rpm %.0f (command 200, max 150), J %.3f, thrust %.3f N, hull surge %.4f m/s\n", a.spec.rpm, a.J,
                a.thrust_applied, s.bodies()[0].v.x);
    CHECK_NEAR(a.spec.rpm, 150, 1e-9);
    CHECK(a.thrust_applied > 0 && s.bodies()[0].v.x > 0);
}

void test_water_presets() {
    // Table points come back exactly; in between, density is linear and
    // viscosity log-linear in temperature; salinity blends fresh -> 35 g/kg.
    WaterProperties w = water_properties(20, 0);
    CHECK_NEAR(w.density, 998.21, 1e-9);
    CHECK_NEAR(w.viscosity, 1.0016e-3, 1e-12);
    w = water_properties(15, 35);
    CHECK_NEAR(w.density, 1026, 1e-9);
    CHECK_NEAR(w.viscosity, 1.22e-3, 1e-12);
    const WaterProperties half = water_properties(15, 17.5), fresh = water_properties(15, 0);
    CHECK_NEAR(half.density, 0.5 * (fresh.density + 1026), 1e-9);
    const double v5 = water_properties(5, 0).viscosity;  // between the 0.01 and 10 C rows, log-linear
    CHECK(v5 < 1.7914e-3 && v5 > 1.3060e-3 && v5 < 0.5 * (1.7914e-3 + 1.3060e-3));
    CHECK(water_properties(5, 35).density > water_properties(25, 35).density);  // colder = denser
    // The preset reaches the solver (and the accuracy balance that sizes c).
    SimParams p = dam_break_params();
    std::string err;
    CHECK(set_param(p, "water", "SEA", &err) && set_param(p, "water_temperature", "10", &err));
    Solver s(p);
    std::printf("  SEA 10 C: rho0 %.2f kg/m^3, mu %.4g Pa s; FRESH 20 C: %.2f, %.4g\n", s.params().target_density,
                s.params().dynamic_viscosity, water_properties(20, 0).density, water_properties(20, 0).viscosity);
    CHECK_NEAR(s.params().target_density, 1027, 1e-9);
    CHECK_NEAR(s.params().dynamic_viscosity, 1.41e-3, 1e-12);
}

// Two-layer tank: 1030 kg/m^3 below y = -0.2, 1000 above (a sharp halocline),
// water from the floor (y = -0.8) to y = 0.4.
SimParams two_layer_params() {
    SimParams p;
    p.order_of_inacuracy = 25.5;  // spacing ~0.1 m
    p.boundary_dim = {1.0, 1.6, 0.6};
    p.boundary_pos = {0, 0, 0};
    p.fluid_dim = {1.0, 1.2, 0.6};
    p.fluid_pos = {0, -0.2, 0};
    std::string err;
    set_param(p, "density_profile", "-0.25 1030  -0.15 1000", &err);
    p.calibrate_time_error = false;
    p.max_substeps = 100000;
    return p;
}

void test_stratified_still_water() {
    // Stratified still water stays still and stratified: no numerical mixing
    // across the interface, and the deep pressure follows the integrated
    // density profile (not rho0 g depth).
    SimParams p = two_layer_params();
    Solver s(p);
    s.generate_water();
    CHECK(s.stratified());
    int heavy = 0;
    for (int i = 0; i < s.num_of_particles(); ++i) heavy += s.rest_densities[i] > 1015;
    RealtimeDriver d(s);
    for (int f = 0; f < 180; ++f) d.tick(1.0 / 60);  // 3 s
    const double sp = s.spec().particle_spacing;
    int heavy_high = 0, light_low = 0, band = 0;
    double pband = 0;
    for (int i = 0; i < s.num_of_particles(); ++i) {
        const double y = s.positions[i].y;
        if (s.rest_densities[i] > 1015 && y > -0.2 + sp) ++heavy_high;
        if (s.rest_densities[i] < 1015 && y < -0.2 - sp) ++light_low;
        if (std::fabs(y + 0.6) < 0.06) {
            pband += s.pressures[i];
            ++band;
        }
    }
    pband /= std::max(band, 1);
    const double ref = s.hydrostatic_pressure_at(-0.6);
    const SimStats st = s.compute_stats();
    std::printf("  3 s: %d heavy particles, %d above the interface, %d light below it; pressure at y=-0.6: %.0f Pa vs "
                "integrated profile %.0f (%+.1f%%); KE %.3g J, max speed %.3f m/s\n",
                heavy, heavy_high, light_low, pband, ref, 100 * (pband / ref - 1), st.kinetic_energy, st.max_speed);
    CHECK(heavy > 0);
    CHECK(heavy_high == 0 && light_low == 0);
    CHECK(std::fabs(pband / ref - 1) < 0.05);
    CHECK(st.max_speed < 0.1);
}

void test_neutral_buoyancy_at_interface() {
    // A free body denser than the upper layer and lighter than the lower one,
    // released in the upper layer, sinks and stops at the interface, where it
    // is neutrally buoyant (what a submersible meets at a thermocline).
    // Exaggerated contrast (1000 / 1100, body 1050): a body's buoyant volume is
    // quantized to lattice cells (~2% here), so smaller contrasts need finer
    // particles. The body is >= 4 particles thick: thinner bodies leak fluid.
    SimParams p;
    p.order_of_inacuracy = 25.2;  // spacing ~0.08 m
    p.boundary_dim = {1.2, 2.0, 1.2};
    p.boundary_pos = {0, 0, 0};  // floor at y = -1
    p.fluid_dim = {1.2, 1.8, 1.2};
    p.fluid_pos = {0, -0.1, 0};  // water up to y = 0.8
    std::string err;
    set_param(p, "density_profile", "-0.05 1100  0.05 1000", &err);
    p.calibrate_time_error = false;
    p.max_substeps = 100000;
    BodySpec b;
    b.name = "probe";
    b.shape = BodyShape::BOX;
    b.center = {0, 0.4, 0};
    b.half = {0.16, 0.16, 0.16};
    b.motion = BodyMotion::FREE;
    b.density = 1050;
    p.bodies.push_back(b);
    p.dynamic_viscosity = 20;  // damps the settling (internal-wave) oscillation
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    const double y0 = s.bodies()[0].x.y;
    double ymin = y0;
    for (int f = 0; f < 600; ++f) {  // 10 s
        d.tick(1.0 / 60);
        ymin = std::min(ymin, s.bodies()[0].x.y);
    }
    const Body& body = s.bodies()[0];
    // Water around the body: mean rest density in a shell one spacing thick
    // around it, and where the interface is far from it.
    double shell = 0, far_y = 0;
    int ns = 0, nf = 0;
    const double sp = s.spec().particle_spacing;
    for (int i = 0; i < s.num_of_particles(); ++i) {
        const Vec3 d = s.positions[i] - body.x;
        const double m = std::max({std::fabs(d.x), std::fabs(d.y), std::fabs(d.z)});
        if (m < 0.16 + 1.5 * sp) {
            shell += s.rest_densities[i];
            ++ns;
        }
        if (std::hypot(d.x, d.z) > 0.45 && std::fabs(s.rest_densities[i] - 1050) < 30) {
            far_y += s.positions[i].y;
            ++nf;
        }
    }
    std::printf("  water around the body: mean rest density %.0f kg/m^3 (%d particles); far-field interface at y=%.3f\n",
                shell / std::max(ns, 1), ns, nf ? far_y / nf : 0.0);
    std::printf("  body (1050 kg/m^3) released at y=%.3f: after 10 s at y=%.3f (lowest %.3f), v_y %.4f m/s; "
                "interface at y=0 (1100 below, 1000 above), floor at y=-1\n",
                y0, body.x.y, ymin, body.v.y);
    CHECK(body.x.y < y0 - 0.2);                       // it sank out of the light layer
    CHECK(std::fabs(body.x.y) < 0.2 && ymin > -0.5);  // and settled at the interface, far above the floor
    // It is neutral relative to the water around it. (Measured 2026-12-10: it
    // keeps creeping down to ~-0.23 by 30 s because, at this deliberately high
    // viscosity, it drags light water down with it: the shell around it then
    // averages ~1047 kg/m^3 while the far-field interface stays at y ~ 0.)
    CHECK(std::fabs(shell / std::max(ns, 1) - 1050) < 30);
    CHECK(std::fabs(nf ? far_y / nf : 1.0) < 0.1);
}
// Body penetration guard contract: a fluid particle that got closer than 0.8
// spacing to a body particle is pushed back out along the pair, and the body
// receives exactly the opposite force (momentum conserved). (The original
// leak, a thin free box whose fluid force collapsed, was a chaotic event that
// no longer reproduces after round-off changes; with continuity density a
// fast particle aimed at a gap is already repelled by its own rising pressure
// before it arrives, at 5-40 m/s, guard or not.)
void test_body_guard_contract() {
    auto run = [](bool guard, Vec3* accel, Vec3* body_force, int* pushed) {
        SimParams p;
        p.order_of_inacuracy = 25.5;
        const FluidSpec fs = FluidSpec::water(p.order_of_inacuracy, p.smoothing_rad_mult);
        const double s = fs.particle_spacing, r = fs.inacurate_radius;
        p.boundary_dim = {1.0, 1.6, 1.0};
        p.boundary_pos = {0, 0, 0};
        p.fluid_dim = {0, 0, 0};
        p.gravConstant = 0;
        p.characteristic_speed = 1;
        const Vec3 o{-0.5 + r, -0.8 + r, -0.5 + r};
        const double y_plate = o.y + 8 * s;
        BodySpec plate;
        plate.name = "plate";
        plate.shape = BodyShape::BOX;
        plate.center = {0, y_plate, 0};
        plate.half = {0.5, 0.4 * s, 0.5};
        p.bodies.push_back(plate);
        p.body_repulsion = guard;
        p.calibrate_time_error = false;
        Solver sv(p);
        sv.generate_water();
        // 0.3 spacing above a plate particle: inside the guard range (0.8 s).
        sv.add_particle({o.x + 5 * s, y_plate + 0.3 * s, o.z + 5 * s}, {}, sv.particle_mass());
        sv.evaluate();
        *accel = sv.accelerations[0];
        *body_force = sv.bodies()[0].force_pressure;
        *pushed = sv.last_body_guard;
    };
    Vec3 a_on, f_on, a_off, f_off;
    int n_on = 0, n_off = 0;
    run(true, &a_on, &f_on, &n_on);
    run(false, &a_off, &f_off, &n_off);
    const double m = FluidSpec::water(25.5, 4).inacurate_CubicMeter_per_molecule * 1000;
    const Vec3 da = a_on - a_off, df = f_on - f_off;
    std::printf("  particle 0.3 s above a plate particle: guard adds %.1f m/s^2 (up), body gets %.3f N (expected %.3f); "
                "guard counted %d particle(s)\n",
                da.y, df.y, -m * da.y, n_on);
    CHECK(n_on == 1 && n_off == 0);
    CHECK(da.y > 0 && std::fabs(da.x) < 1e-9 * da.y && std::fabs(da.z) < 1e-9 * da.y);  // straight out
    CHECK_NEAR(df.y, -m * da.y, 1e-9 * m * da.y);                                        // exact reaction
}
void test_body_guard_idle_at_rest() {
    // Still water around a submerged FIXED body: the guard must not act (it
    // would bias buoyancy), and a resting FREE body has no contacts.
    SimParams p = dam_break_params();
    p.fluid_dim = p.boundary_dim;
    p.fluid_dim.y = 0.8;
    p.fluid_pos = {0, -0.2, 0};
    BodySpec b;
    b.name = "block";
    b.shape = BodyShape::BOX;
    b.center = {0, -0.3, 0};
    b.half = {0.2, 0.15, 0.15};
    p.bodies.push_back(b);
    Solver s(p);
    s.generate_water();
    s.evaluate();
    std::printf("  still water around a body: guard active on %d particles\n", s.last_body_guard);
    CHECK(s.last_body_guard == 0);
}

// Dense FREE boxes dropped in a water tank (spacing ~0.08 m, boxes 4 particles
// thick). Returns the final centre heights; floor surface at y = -1.
std::vector<double> drop_boxes(const std::vector<Vec3>& centers, double seconds, bool verbose) {
    SimParams p;
    p.order_of_inacuracy = 25.2;
    p.boundary_dim = {1.2, 2.0, 1.2};
    p.boundary_pos = {0, 0, 0};
    p.fluid_dim = {1.2, 1.2, 1.2};
    p.fluid_pos = {0, -0.4, 0};
    p.calibrate_time_error = false;
    p.max_substeps = 100000;
    for (size_t k = 0; k < centers.size(); ++k) {
        BodySpec b;
        b.name = "box" + std::to_string(k);
        b.shape = BodyShape::BOX;
        b.center = centers[k];
        b.half = {0.16, 0.16, 0.16};
        b.motion = BodyMotion::FREE;
        b.density = 2500;
        p.bodies.push_back(b);
    }
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    double ymin = 1e9;
    while (s.time < seconds - 1e-9) {
        d.tick(1.0 / 60);
        for (const Body& b : s.bodies()) ymin = std::min(ymin, b.x.y);
    }
    std::vector<double> out;
    for (const Body& b : s.bodies()) {
        out.push_back(b.x.y);
        if (verbose)
            std::printf("  %s: y %.3f, v %.4f m/s, contacts %d, contact force %.1f N, fluid force %.1f N (pressure %.1f, "
                        "viscous %.1f), weight %.1f N (lowest y seen %.3f)\n",
                        b.spec.name.c_str(), b.x.y, b.v.length(), b.contacts, b.contact_force.y,
                        (b.force_pressure + b.force_viscous).y, b.force_pressure.y, b.force_viscous.y,
                        b.mass * p.gravConstant, ymin);
    }
    return out;
}

void test_body_rests_on_floor() {
    // A box of density 2500 sinks, lands on the floor and stays there: it
    // neither passes through (it used to fall forever) nor bounces away.
    const auto y = drop_boxes({{0, 0.1, 0}}, 4.0, true);
    const double floor_y = -1.0, half = 0.16, s = 0.08;
    CHECK(y[0] > floor_y + half - s && y[0] < floor_y + half + 1.5 * s);
}

void test_bodies_stack() {
    // Two dense boxes dropped one above the other end up stacked.
    const auto y = drop_boxes({{0, -0.25, 0}, {0, 0.15, 0}}, 5.0, true);
    const double floor_y = -1.0, half = 0.16, s = 0.08;
    CHECK(y[0] > floor_y + half - s && y[0] < floor_y + half + 1.5 * s);
    CHECK(std::fabs(y[1] - y[0] - 2 * half) < 1.5 * s);
}

void test_prescribed_oscillation() {
    // The oscillation option: after the ramp the body follows A sin(w t), and
    // the reported velocity/acceleration are the derivatives of that motion.
    BodySpec b;
    b.motion = BodyMotion::PRESCRIBED;
    b.oscillation = {0.04, 0, 0};
    b.oscillation_period = 1.2;
    b.ramp_time = 2.4;
    const double w = 2 * PI / 1.2;
    for (double t : {3.0, 3.3, 4.1}) {
        CHECK_NEAR(prescribed_velocity(b, t).x, 0.04 * w * std::cos(w * t), 1e-12);
        CHECK_NEAR(prescribed_acceleration(b, t).x, -0.04 * w * w * std::sin(w * t), 1e-12);
    }
    // During the ramp: velocity is the derivative of the displacement (finite difference).
    auto disp = [&](double t) {
        const double u = std::min(1.0, t / 2.4);
        return 0.04 * u * u * (3 - 2 * u) * std::sin(w * t);
    };
    for (double t : {0.5, 1.3, 2.0}) {
        const double fd = (disp(t + 1e-6) - disp(t - 1e-6)) / 2e-6;
        CHECK_NEAR(prescribed_velocity(b, t).x, fd, 1e-6);
    }
    std::string err;
    BodySpec parsed;
    CHECK(parse_body_spec("p box 0 0 0 0.1 0.5 0.2 motion=PRESCRIBED oscillation=0.04,0,0 period=1.2 ramp=2.4", parsed, &err));
    CHECK(parsed.oscillation.x == 0.04 && parsed.oscillation_period == 1.2);
    BodySpec back;
    CHECK(parse_body_spec(format_body_spec(parsed), back, &err) && back.oscillation_period == 1.2);
}

void test_wave_flume_linear_theory() {
    // Piston wave maker in a 0.5 m deep flume (configs/wave_flume.cfg): the
    // waves' period, phase speed and wavelength follow linear theory
    // (w^2 = g k tanh(k h): wavelength 2.04 m, phase speed 1.70 m/s), and the
    // height at a gauge 1.3 m away is Biesel's 0.114 m minus the predicted
    // artificial-viscosity decay (measured 0.089 m).
    SimParams p;
    std::string err;
    CHECK(load_params_file(p, std::string(SPH_SOURCE_DIR) + "/configs/wave_flume.cfg", &err));
    if (!err.empty()) std::printf("  %s\n", err.c_str());
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    std::vector<std::pair<double, double>> g1, g2;
    while (s.time < 8.0 - 1e-9) {
        d.tick(1.0 / 60);
        if (s.time >= 4.0) {
            g1.emplace_back(s.time, s.probes.find("g1")->last.elevation);
            g2.emplace_back(s.time, s.probes.find("g2")->last.elevation);
        }
    }
    auto upcross = [](const std::vector<std::pair<double, double>>& g) {
        std::vector<double> u;
        for (size_t k = 1; k < g.size(); ++k)
            if (g[k - 1].second < 0 && g[k].second >= 0)
                u.push_back(g[k - 1].first + (0 - g[k - 1].second) / (g[k].second - g[k - 1].second) *
                                                 (g[k].first - g[k - 1].first));
        return u;
    };
    const auto u1 = upcross(g1), u2 = upcross(g2);
    CHECK(u1.size() >= 3 && u2.size() >= 2);
    if (u1.size() < 3 || u2.size() < 2) return;
    const double T = (u1.back() - u1.front()) / (u1.size() - 1);
    double lag = 0;
    int nl = 0;
    for (double a : u1)
        for (double b : u2)
            if (b > a) { lag += b - a; ++nl; break; }
    lag /= std::max(nl, 1);
    const double c = 0.5 / lag;
    double m = 0, m2 = 0;
    for (const auto& e : g1) { m += e.second; m2 += e.second * e.second; }
    m /= g1.size();
    const double H = 2 * std::sqrt(2.0) * std::sqrt(std::max(0.0, m2 / g1.size() - m * m));
    std::printf("  period %.3f s (paddle 1.2), phase speed %.3f m/s (theory 1.700), wavelength %.3f m (2.040); "
                "H at 1.3 m %.4f m (Biesel 0.114, damped by artificial viscosity)\n",
                T, c, c * T, H);
    CHECK(std::fabs(T / 1.2 - 1) < 0.02);
    CHECK(std::fabs(c / 1.70 - 1) < 0.05);
    CHECK(H > 0.6 * 0.114 && H < 1.1 * 0.114);
}

void test_wave_absorber() {
    // The flume's sponge (last 2 m) absorbs the waves: after the time the
    // far-wall reflection would be back at the gauges, the wave height there
    // stays that of the incident wave (without it: 0.81 / 1.14, a partial
    // standing wave). Also: parse/dump round trip of the sponge line.
    SimParams p;
    std::string err;
    CHECK(load_params_file(p, std::string(SPH_SOURCE_DIR) + "/configs/wave_flume.cfg", &err));
    CHECK(p.sponges.size() == 1 && p.sponges[0].axis == 0 && p.sponges[0].sign == 1);
    SimParams back;
    std::istringstream dumped(dump_params(p));
    for (std::string line; std::getline(dumped, line);) {
        const size_t eq = line.find('=');
        if (line.rfind("sponge", 0) == 0 && eq != std::string::npos)
            CHECK(set_param(back, "sponge", line.substr(eq + 1), &err));
    }
    CHECK(back.sponges.size() == 1 && back.sponges[0].strength == 5);
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    RunningStat a1, a2, b1, b2;
    while (s.time < 13.0 - 1e-9) {
        d.tick(1.0 / 60);
        const double e1 = s.probes.find("g1")->last.elevation, e2 = s.probes.find("g2")->last.elevation;
        if (s.time >= 4 && s.time < 8) { a1.add(e1); a2.add(e2); }
        if (s.time >= 10) { b1.add(e1); b2.add(e2); }
    }
    const double r1 = b1.stddev() / a1.stddev(), r2 = b2.stddev() / a2.stddev();
    std::printf("  wave height after / before the reflection time: g1 %.2f, g2 %.2f (no sponge: 0.81, 1.14)\n", r1, r2);
    CHECK(std::fabs(r1 - 1) < 0.08 && std::fabs(r2 - 1) < 0.08);
}

void test_integrator_orders() {
    // Each integrator must reach (about) its textbook order on a moving scene.
    // Verlet was stuck at 1.0 before velocity-dependent forces, XSPH and the
    // continuity density got second-order treatment.
    SimParams p = dam_break_params();
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    for (int f = 0; f < 3; ++f) d.tick(1.0 / 60);
    const double dt = d.stability_dt();
    const double ve = measure_time_error(s, Integrator::VERLET, dt, 0.05).observed_order;
    const double rk = measure_time_error(s, Integrator::RK4, dt, 0.05).observed_order;
    std::printf("  observed order: Verlet %.2f, RK4 %.2f\n", ve, rk);
    CHECK(ve > 1.8);
    // 2.9-3.6 depending on resolution (4.0 with artificial viscosity off): its
    // on/off switch is the remaining kink. Guard: clearly beyond second order.
    CHECK(rk > 2.5 && rk > ve + 0.5);
}

void test_variable_h_neighbors() {
    // j is a neighbour of i iff r < (h_i + h_j)/2: exact and symmetric.
    std::mt19937_64 rng(11);
    std::uniform_real_distribution<double> U(-2, 2);
    std::uniform_int_distribution<int> L(0, 2);
    const double h0 = 0.4;
    std::vector<Vec3> pts(1200);
    std::vector<double> h(pts.size());
    for (size_t i = 0; i < pts.size(); ++i) {
        pts[i] = {U(rng), U(rng), U(rng)};
        h[i] = h0 / (1 << L(rng));
    }
    SpatialHash hash;
    hash.build(pts, h0);
    NeighborList nl;
    build_neighbor_lists_variable(hash, pts, h, h0, nl);
    std::set<std::pair<int, int>> pairs;
    for (size_t i = 0; i < pts.size(); ++i) {
        std::vector<int> got(nl.neighbor_indices.begin() + nl.neighbor_offsets[i],
                             nl.neighbor_indices.begin() + nl.neighbor_offsets[i + 1]);
        std::vector<int> want;
        for (size_t j = 0; j < pts.size(); ++j) {
            const double hij = 0.5 * (h[i] + h[j]);
            if (j != i && distance_squared(pts[i], pts[j]) < hij * hij) want.push_back(static_cast<int>(j));
        }
        std::sort(got.begin(), got.end());
        if (got != want) {
            std::printf("  mismatch at %zu\n", i);
            ++g_failures;
            return;
        }
        for (int j : got) pairs.insert({static_cast<int>(i), j});
    }
    for (const auto& [i, j] : pairs) CHECK(pairs.count({j, i}) == 1);  // symmetric
}

void test_body_spec_roundtrip() {
    BodySpec a;
    std::string err;
    CHECK(parse_body_spec("hull cylinder 0 -0.5 0.25 0.1 0.6 axis=z motion=PRESCRIBED velocity=0.2,0,0 ramp=0.3", a, &err));
    CHECK(a.shape == BodyShape::CYLINDER && a.axis == 2 && a.motion == BodyMotion::PRESCRIBED);
    BodySpec b;
    CHECK(parse_body_spec(format_body_spec(a), b, &err));
    CHECK(b.name == "hull" && b.radius == a.radius && b.half_length == a.half_length && b.velocity == a.velocity &&
          b.ramp_time == a.ramp_time && b.center == a.center);
    CHECK(!parse_body_spec("x cone 0 0 0 1", b, &err));
    CHECK(std::abs(body_volume(a) - 3.14159265358979 * 0.01 * 1.2) < 1e-12);
    // Towing profile: C1 ramp to the target velocity.
    CHECK(prescribed_velocity(a, 0).length() == 0 && prescribed_velocity(a, 1) == a.velocity);
}

void test_body_buoyancy() {
    // A fixed box fully submerged in still water feels rho g V straight up
    // (Archimedes), V = the lattice cells it displaces.
    SimParams p;
    p.order_of_inacuracy = 25.7;
    p.boundary_dim = {1.6, 1.6, 1.6};
    p.fluid_dim = {1.6, 1.4, 1.6};
    p.fluid_pos = {0, -0.1, 0};
    p.calibrate_time_error = false;
    p.body_stats_start = 0.5;
    std::string err;
    CHECK(set_param(p, "body", "block box 0 -0.2 0 0.2288 0.2288 0.2288", &err));
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    for (int f = 0; f < 90; ++f) d.tick(1.0 / 60);
    const Body& b = s.bodies()[0];
    const double expected = p.target_density * p.gravConstant * std::pow(4 * s.spec().particle_spacing, 3);
    const Vec3 F = b.mean_force();
    std::printf("  buoyancy %.1f N (expected %.1f N), sideways %.2f N\n", F.y, expected, std::hypot(F.x, F.z));
    CHECK(std::abs(F.y / expected - 1) < 0.03);
    CHECK(std::hypot(F.x, F.z) < 0.01 * expected);
}

VehicleSpec test_vehicle() {
    // A 1.2 m, 0.2 m diameter neutrally buoyant tube with a 1 kg sliding weight.
    VehicleSpec v;
    v.volume = 3.14159265358979 * 0.1 * 0.1 * 1.2;
    const real m = v.water_density * v.volume;
    v.trim_mass = 1;
    v.hull_mass = m - v.trim_mass;
    v.hull_cg = {0, -0.02, 0};  // CG below the CB: pendulum-stable
    v.hull_inertia = Mat3::identity() * 0;
    v.hull_inertia.m[0][0] = 0.5 * v.hull_mass * 0.01;
    v.hull_inertia.m[1][1] = v.hull_inertia.m[2][2] = v.hull_mass * (3 * 0.01 + 1.44) / 12;
    v.added_mass[1] = v.added_mass[2] = m;  // slender body: ~displaced mass sideways
    for (int a = 0; a < 6; ++a) { v.linear_damping[a] = 2; v.quadratic_damping[a] = 10; }
    Thruster t;
    t.position = {-0.6, 0, 0};
    t.direction = {1, 0, 0};
    t.max_thrust = 20;
    v.thrusters.push_back(t);
    return v;
}

void test_vehicle_restoring_and_trim() {
    // Level: CG below CB rights a 10 degree pitch. Trim: moving the weight to
    // x_w pitches the vehicle until the CG is under the CB: tan(theta) = x_g / y_g.
    VehicleSpec spec = test_vehicle();
    FossenVehicle v(spec, 5.0);
    const real a = 10 * 3.14159265358979 / 180;
    Mat3 Rz = Mat3::identity();
    Rz.m[0][0] = std::cos(a); Rz.m[0][1] = -std::sin(a); Rz.m[1][0] = std::sin(a); Rz.m[1][1] = std::cos(a);
    v.R = Rz;
    for (int k = 0; k < 6000; ++k) v.step(0.01);
    const Vec3 e0 = euler_from_rotation(v.R);
    std::printf("  from 10 deg: pitch %.3f deg after 60 s\n", e0.z * 180 / 3.14159265358979);
    CHECK(std::fabs(e0.z) < 0.01);
    ActuatorCommand c;
    c.thrust = {0};
    c.trim_position = 0.15;
    v.command(c);
    for (int k = 0; k < 12000; ++k) v.step(0.01);
    const Vec3 cg = vehicle_cg(spec, 0.15);
    const real expected = std::atan(cg.x / cg.y);  // y_g < 0: weight forward -> nose down
    const Vec3 e1 = euler_from_rotation(v.R);
    std::printf("  trim 0.15 m: pitch %.3f deg (expected %.3f deg), trim at %.3f m\n", e1.z * 180 / 3.14159265358979,
                expected * 180 / 3.14159265358979, v.sense().trim_position);
    CHECK(std::fabs(e1.z - expected) < 0.01 * std::fabs(expected) + 1e-4);
}

void test_vehicle_thrust_speed() {
    // Constant thrust T against damping d_l u + d_q u^2 reaches u* with
    // d_q u*^2 + d_l u* = T. Sensors: DVL reads u*, the IMU reads +g up when level.
    VehicleSpec spec = test_vehicle();
    // Thrust line through the CG, so thrust doesn't pitch the vehicle (on the
    // hull axis, 2 cm above the CG, it pitched ~10 degrees nose down).
    spec.thrusters[0].position.y = vehicle_cg(spec, 0).y;
    FossenVehicle v(spec, 5.0);
    ActuatorCommand c;
    c.thrust = {8};
    v.command(c);
    for (int k = 0; k < 6000; ++k) v.step(0.01);
    const real dl = spec.linear_damping[0], dq = spec.quadratic_damping[0];
    const real u = (-dl + std::sqrt(dl * dl + 4 * dq * 8)) / (2 * dq);
    const SensorReadings s = v.sense();
    std::printf("  surge %.4f m/s (expected %.4f), IMU (%.3f %.3f %.3f)\n", s.velocity_body.x, u, s.specific_force.x,
                s.specific_force.y, s.specific_force.z);
    CHECK(std::fabs(s.velocity_body.x - u) < 1e-3 * u);
    CHECK(std::fabs(s.specific_force.y - spec.gravity) < 0.05);
}

void write_box_stl(const std::string& path, Vec3 lo, Vec3 hi) {
    // 12 outward-facing triangles, binary STL.
    const Vec3 v[8] = {{lo.x, lo.y, lo.z}, {hi.x, lo.y, lo.z}, {hi.x, hi.y, lo.z}, {lo.x, hi.y, lo.z},
                       {lo.x, lo.y, hi.z}, {hi.x, lo.y, hi.z}, {hi.x, hi.y, hi.z}, {lo.x, hi.y, hi.z}};
    const int f[12][3] = {{0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
                          {3, 6, 2}, {3, 7, 6}, {0, 4, 7}, {0, 7, 3}, {1, 2, 6}, {1, 6, 5}};
    std::ofstream o(path, std::ios::binary);
    char header[80] = {};
    o.write(header, 80);
    const uint32_t n = 12;
    o.write(reinterpret_cast<const char*>(&n), 4);
    for (const auto& t : f) {
        const float zero[3] = {0, 0, 0};
        o.write(reinterpret_cast<const char*>(zero), 12);
        for (int k = 0; k < 3; ++k) {
            const float p[3] = {static_cast<float>(v[t[k]].x), static_cast<float>(v[t[k]].y), static_cast<float>(v[t[k]].z)};
            o.write(reinterpret_cast<const char*>(p), 12);
        }
        const uint16_t attr = 0;
        o.write(reinterpret_cast<const char*>(&attr), 2);
    }
}

void test_mesh_body() {
    // An STL box (in mm, scale 0.001) must match the analytic BOX body: mass
    // properties, depth, and the buoyancy it feels in still water.
    const std::string path = "test_box_mesh.stl";
    const double h = 0.2288;
    write_box_stl(path, {-h * 1000, -h * 1000, -h * 1000}, {h * 1000, h * 1000, h * 1000});
    TriangleMesh m;
    std::string err;
    CHECK(load_stl(path, 0.001, m, &err));
    CHECK(m.triangle_count() == 12 && m.vertices.size() == 8);
    CHECK(std::abs(m.volume - 8 * h * h * h) < 1e-6);
    CHECK(m.centroid.length() < 1e-6);
    CHECK(std::abs(m.unit_inertia.m[0][0] - (h * h + h * h) / 3) < 1e-6);
    CHECK(m.contains({0.1, -0.1, 0.05}) && !m.contains({0.3, 0, 0}));
    CHECK(std::abs(m.signed_depth({0.1, 0, 0}) - (h - 0.1)) < 1e-5);
    CHECK(std::abs(m.projected_area({1, 0, 0}) - 4 * h * h) < 1e-6);

    SimParams p;
    p.order_of_inacuracy = 25.7;
    p.boundary_dim = {1.6, 1.6, 1.6};
    p.fluid_dim = {1.6, 1.4, 1.6};
    p.fluid_pos = {0, -0.1, 0};
    p.calibrate_time_error = false;
    p.body_stats_start = 0.5;
    CHECK(set_param(p, "body", "block mesh 0 -0.2 0 file=" + path + " scale=0.001", &err));
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    for (int f = 0; f < 90; ++f) d.tick(1.0 / 60);
    const double expected = p.target_density * p.gravConstant * std::pow(4 * s.spec().particle_spacing, 3);
    const Vec3 F = s.bodies()[0].mean_force();
    std::printf("  mesh box buoyancy %.1f N (expected %.1f N)\n", F.y, expected);
    CHECK(std::abs(F.y / expected - 1) < 0.03);
    std::remove(path.c_str());
}

void test_noisy_sensors() {
    // Depth noise ~ depth_std (quantized), readings held between updates,
    // gyro bias random-walks ~ walk * sqrt(T), deterministic per seed.
    SensorNoise n;
    NoisySensors a(n), b(n);
    SensorReadings ideal;
    ideal.depth = 2.0;
    ideal.pressure = 1000 * 9.81 * 2.0;
    double sum = 0, sum2 = 0;
    int updates = 0;
    double last = -1;
    for (int k = 0; k < 20000; ++k) {  // 200 s at 100 Hz
        ideal.time = k * 0.01;
        const SensorReadings r = a.read(ideal);
        const SensorReadings r2 = b.read(ideal);
        CHECK(r.depth == r2.depth);
        if (r.depth != last) ++updates;
        last = r.depth;
        sum += r.depth;
        sum2 += r.depth * r.depth;
    }
    const double mean = sum / 20000, sd = std::sqrt(sum2 / 20000 - mean * mean);
    std::printf("  depth mean %.4f sd %.4f (std %.3f), %d changes in 200 s at 20 Hz, gyro bias %.2e rad/s\n", mean, sd,
                n.depth_std, updates, a.gyro_bias().length());
    CHECK(std::abs(mean - 2.0) < 0.002);
    CHECK(sd > 0.6 * n.depth_std && sd < 1.6 * n.depth_std);
    CHECK(updates <= 4001);  // never faster than depth_rate
    CHECK(a.gyro_bias().length() < 6 * n.gyro_bias_walk * std::sqrt(200.0));
}

void test_hash_extreme_positions() {
    // A diverged particle (huge or infinite position) must not hang the cell
    // loops: cells clamp to +-2^30, so ++x can never overflow (it hung a run).
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<Vec3> pts = {{0, 0, 0}, {1e300, -1e300, 0}, {inf, inf, -inf}, {2e9, 0, 0}};
    SpatialHash hash;
    hash.build(pts, 0.1);
    int found = 0;
    for (const auto& p : pts) hash.for_each_near(p, 0.5, pts, [&](int32_t) { ++found; });
    CHECK(found >= 1);  // reached: every query terminated
    hash.for_each_in_aabb({-1, -1, -1}, {1, 1, 1}, pts, [&](int32_t) {});
}

void test_leveled_neighbors() {
    // The level-keyed hash must give exactly the brute-force variable-h lists,
    // including h that differs inside one level (relaxing children), and the
    // cross (wall -> fluid) version too.
    std::mt19937 rng(11);
    std::uniform_real_distribution<double> U(-2, 2), J(0.85, 1.0);
    std::uniform_int_distribution<int> L(0, 3);
    const double h0 = 0.4;
    std::vector<Vec3> pts(1500);
    std::vector<double> h(pts.size());
    std::vector<uint8_t> lv(pts.size());
    for (size_t i = 0; i < pts.size(); ++i) {
        pts[i] = {U(rng), U(rng), U(rng)};
        lv[i] = static_cast<uint8_t>(L(rng));
        h[i] = h0 / (1 << lv[i]) * J(rng);
    }
    SpatialHash hash;
    hash.build_levels(pts, lv, h);
    NeighborList nl;
    build_neighbor_lists_leveled(hash, pts, h, nl);
    for (size_t i = 0; i < pts.size(); ++i) {
        std::vector<int> got(nl.neighbor_indices.begin() + nl.neighbor_offsets[i],
                             nl.neighbor_indices.begin() + nl.neighbor_offsets[i + 1]);
        std::vector<int> want;
        for (size_t j = 0; j < pts.size(); ++j) {
            const double hij = 0.5 * (h[i] + h[j]);
            if (j != i && distance_squared(pts[i], pts[j]) < hij * hij) want.push_back(static_cast<int>(j));
        }
        std::sort(got.begin(), got.end());
        if (got != want) {
            std::printf("  leveled mismatch at %zu (%zu vs %zu)\n", i, got.size(), want.size());
            ++g_failures;
            return;
        }
    }
    std::vector<Vec3> q(300);
    std::vector<double> hq(q.size(), h0);
    for (auto& x : q) x = {U(rng), U(rng), U(rng)};
    NeighborList cl;
    build_cross_neighbor_lists_leveled(hash, pts, h, q, hq, cl);
    for (size_t i = 0; i < q.size(); ++i) {
        std::vector<int> got(cl.neighbor_indices.begin() + cl.neighbor_offsets[i],
                             cl.neighbor_indices.begin() + cl.neighbor_offsets[i + 1]);
        std::vector<int> want;
        for (size_t j = 0; j < pts.size(); ++j) {
            const double hij = 0.5 * (hq[i] + h[j]);
            if (distance_squared(q[i], pts[j]) < hij * hij) want.push_back(static_cast<int>(j));
        }
        std::sort(got.begin(), got.end());
        if (got != want) {
            std::printf("  leveled cross mismatch at %zu\n", i);
            ++g_failures;
            return;
        }
    }
}

void test_split_merge_conservation() {
    // Splitting and merging must conserve mass and momentum exactly; splitting
    // also conserves the centroid and kinetic energy.
    SimParams p;
    p.max_refine_level = 2;
    Solver s(p);
    s.generate_water();
    for (int i = 0; i < s.num_of_particles(); ++i) s.velocities[i] = {0.1 * (i % 7), -0.05 * (i % 3), 0.02 * (i % 5)};
    auto totals = [&](double& m, Vec3& mom, Vec3& mx, double& ke) {
        m = 0; mom = {}; mx = {}; ke = 0;
        for (int i = 0; i < s.num_of_particles(); ++i) {
            m += s.masses[i];
            mom += s.velocities[i] * s.masses[i];
            mx += s.positions[i] * s.masses[i];
            ke += 0.5 * s.masses[i] * s.velocities[i].length_squared();
        }
    };
    double m0, ke0, m1, ke1;
    Vec3 p0, x0, p1, x1;
    totals(m0, p0, x0, ke0);
    const int n0 = s.num_of_particles();
    for (int i = 0; i < 40; ++i) s.split_particle(i);
    totals(m1, p1, x1, ke1);
    CHECK(s.num_of_particles() == n0 + 40 * 7);
    CHECK_NEAR(m1, m0, 1e-9 * m0);
    CHECK_NEAR((p1 - p0).length(), 0.0, 1e-9 * (1 + p0.length()));
    CHECK_NEAR((x1 - x0).length(), 0.0, 1e-9 * (1 + x0.length()));
    CHECK_NEAR(ke1, ke0, 1e-9 * ke0);
    // ids stay unique
    std::set<uint32_t> ids(s.particle_ids.begin(), s.particle_ids.end());
    CHECK(ids.size() == static_cast<size_t>(s.num_of_particles()));
    // Merge everything back: a refinement step with no regions and activity
    // off would keep levels, so drive merging through a region-free activity
    // setting that marks every fine particle calm.
    SimParams q = p;
    q.refine_activity = 1e9;      // never refine
    q.coarsen_activity = 1e9;     // always calm -> coarsen
    Solver t(q);
    t.generate_water();
    for (int i = 0; i < t.num_of_particles(); ++i) t.velocities[i] = s.velocities[i % s.num_of_particles()];
    for (int i = 0; i < 40; ++i) t.split_particle(i);
    double mt0, ket0;
    Vec3 pt0, xt0;
    {
        double& m = mt0; Vec3& mom = pt0; Vec3& mx = xt0; double& ke = ket0;
        m = 0; mom = {}; mx = {}; ke = 0;
        for (int i = 0; i < t.num_of_particles(); ++i) {
            m += t.masses[i]; mom += t.velocities[i] * t.masses[i]; ke += 0.5 * t.masses[i] * t.velocities[i].length_squared();
        }
    }
    t.evaluate();  // activity is computed here
    t.apply_refinement(1e-4);
    double mt1 = 0, ket1 = 0;
    Vec3 pt1{};
    for (int i = 0; i < t.num_of_particles(); ++i) {
        mt1 += t.masses[i]; pt1 += t.velocities[i] * t.masses[i]; ket1 += 0.5 * t.masses[i] * t.velocities[i].length_squared();
    }
    std::printf("  split 40 -> %d particles; merges %lld, KE lost %.3g J of %.3g J\n", s.num_of_particles(),
                t.total_merges, t.merge_kinetic_energy_loss, ket0);
    CHECK(t.total_merges > 0);
    CHECK_NEAR(mt1, mt0, 1e-9 * mt0);
    CHECK_NEAR((pt1 - pt0).length(), 0.0, 1e-9 * (1 + pt0.length()));
    CHECK(ket1 <= ket0 * (1 + 1e-12));  // merging can only remove kinetic energy
    CHECK_NEAR(ket0 - ket1, t.merge_kinetic_energy_loss, 1e-9 * (1 + ket0));
}

void test_time_error_measurement() {
    // Trajectory Richardson on a moving scene: symplectic Euler must show
    // first order, and higher-order integrators a smaller error.
    SimParams p = dam_break_params();
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    for (int f = 0; f < 3; ++f) d.tick(1.0 / 60);
    const double dt = d.stability_dt();
    const TimeErrorMeasurement e = measure_time_error(s, Integrator::SYMPLECTIC_EULER, dt, 0.05);
    const TimeErrorMeasurement r = measure_time_error(s, Integrator::RK4, dt, 0.05);
    std::printf("  Euler order %.2f err %.3g | RK4 order %.2f err %.3g (relative, per flow time)\n",
                e.observed_order, e.relative_error, r.observed_order, r.relative_error);
    CHECK(e.resolved);
    CHECK_NEAR(e.observed_order, 1.0, 0.3);
    CHECK(r.relative_error < e.relative_error);
    CHECK(e.model.coeff > 0);
}

void test_planner_meets_goals() {
    // Fixed machine speed (no benchmark) so the plan is deterministic.
    CostModel cm;
    cm.seconds_per_particle_eval = 1e-6;
    cm.seconds_per_evaluation_fixed = 5e-4;
    {
        SimParams p = dam_break_params();
        p.balance_mode = BalanceMode::TARGET_ERROR;
        p.target_error = 0.2;
        const PlanResult r = plan_accuracy(p, cm);
        CHECK(r.ok);
        CHECK(r.predicted_error <= 0.2);
        // Cheapest-ness: one dial step coarser must miss the target.
        SimParams coarser = p;
        coarser.order_of_inacuracy += 0.1;
        Solver sc(coarser);
        CHECK(sc.accuracy_budget().total_estimate > 0.2 * 0.95);
    }
    {
        SimParams p = dam_break_params();
        p.balance_mode = BalanceMode::TARGET_COMPUTE;
        p.target_compute_time = 30;
        p.sim_duration = 10;
        const PlanResult r = plan_accuracy(p, cm);
        CHECK(r.ok);
        CHECK(r.predicted_cost_per_sim_second <= 3.0 + 1e-9);
        // More budget never gives a worse plan.
        SimParams q = dam_break_params();
        q.balance_mode = BalanceMode::TARGET_COMPUTE;
        q.target_compute_time = 300;
        q.sim_duration = 10;
        const PlanResult r2 = plan_accuracy(q, cm);
        CHECK(r2.predicted_error <= r.predicted_error);
    }
    {
        SimParams p = dam_break_params();
        const double dial = p.order_of_inacuracy;
        const PlanResult r = plan_accuracy(p, cm);  // DIAL: no-op
        CHECK(r.ok && p.order_of_inacuracy == dial);
    }
}

struct TestCase {
    const char* name;
    void (*fn)();
};

const TestCase kTests[] = {
    {"kernel_poly6_normalized", test_kernel_poly6_normalized},
    {"kernel_spiky_gradient", test_kernel_spiky_gradient},
    {"kernel_viscosity_laplacian", test_kernel_viscosity_laplacian},
    {"fluid_spec_matches_godot", test_fluid_spec_matches_godot},
    {"accuracy_dial_continuous", test_accuracy_dial_continuous},
    {"accuracy_auto_knobs", test_accuracy_auto_knobs},
    {"accuracy_budget_balanced", test_accuracy_budget_balanced},
    {"integrators_agree_and_converge", test_integrators_agree_and_converge},
    {"surface_tension_laplace", test_surface_tension_laplace},
    {"wall_backstop_idle", test_wall_backstop_idle},
    {"integrator_orders", test_integrator_orders},
    {"periodic_translation_invariance", test_periodic_translation_invariance},
    {"periodic_still_water", test_periodic_still_water},
    {"periodic_channel_flow", test_periodic_channel_flow},
    {"contact_angle_droplet", test_contact_angle_droplet},
    {"taylor_green_dissipation", test_taylor_green_dissipation},
    {"thruster_momentum_exact", test_thruster_momentum_exact},
    {"thruster_bollard_momentum_theory", test_thruster_bollard_momentum_theory},
    {"thruster_drives_free_body", test_thruster_drives_free_body},
    {"propeller_curve_parsing", test_propeller_curve_parsing},
    {"propeller_open_water", test_propeller_open_water},
    {"vehicle_propeller_rpm", test_vehicle_propeller_rpm},
    {"sph_vehicle_rpm_reaches_disk", test_sph_vehicle_rpm_reaches_disk},
    {"water_presets", test_water_presets},
    {"stratified_still_water", test_stratified_still_water},
    {"neutral_buoyancy_at_interface", test_neutral_buoyancy_at_interface},
    {"body_guard_contract", test_body_guard_contract},
    {"body_guard_idle_at_rest", test_body_guard_idle_at_rest},
    {"body_rests_on_floor", test_body_rests_on_floor},
    {"bodies_stack", test_bodies_stack},
    {"prescribed_oscillation", test_prescribed_oscillation},
    {"wave_flume_linear_theory", test_wave_flume_linear_theory},
    {"wave_absorber", test_wave_absorber},
    {"variable_h_neighbors", test_variable_h_neighbors},
    {"leveled_neighbors", test_leveled_neighbors},
    {"hash_extreme_positions", test_hash_extreme_positions},
    {"body_spec_roundtrip", test_body_spec_roundtrip},
    {"body_buoyancy", test_body_buoyancy},
    {"mesh_body", test_mesh_body},
    {"vehicle_restoring_and_trim", test_vehicle_restoring_and_trim},
    {"vehicle_thrust_speed", test_vehicle_thrust_speed},
    {"noisy_sensors", test_noisy_sensors},
    {"split_merge_conservation", test_split_merge_conservation},
    {"time_error_measurement", test_time_error_measurement},
    {"planner_meets_goals", test_planner_meets_goals},
    {"lattice_fill_whole_particles", test_lattice_fill_whole_particles},
    {"rest_density_calibrated", test_rest_density_calibrated},
    {"viscosity_matches_formula", test_viscosity_matches_formula},
    {"hydrostatic_pressure", test_hydrostatic_pressure},
    {"neighbors_match_bruteforce", test_neighbors_match_bruteforce},
    {"spatial_hash_unbounded_and_collisions", test_spatial_hash_unbounded_and_collisions},
    {"spatial_hash_aabb_query", test_spatial_hash_aabb_query},
    {"particle_sort_keeps_identity", test_particle_sort_keeps_identity},
    {"isolated_particle_density", test_isolated_particle_density},
    {"density_uses_per_particle_mass", test_density_uses_per_particle_mass},
    {"velocity_clamped_by_magnitude", test_velocity_clamped_by_magnitude},
    {"interaction_queue_coalesces_updates", test_interaction_queue_coalesces_updates},
    {"attract_pulls_toward_target", test_attract_pulls_toward_target},
    {"params_roundtrip", test_params_roundtrip},
    {"probe_spec_roundtrip", test_probe_spec_roundtrip},
    {"running_stat", test_running_stat},
    {"point_probe_interpolation", test_point_probe_interpolation},
    {"probe_sampling_rate_and_reference", test_probe_sampling_rate_and_reference},
    {"default_scene_stable", test_default_scene_stable},
    {"deterministic_across_threads", test_deterministic_across_threads},
};

}  // namespace

int main(int argc, char** argv) {
    std::printf("runtime: %s\n", apply_runtime_defaults(0, true).c_str());
    const char* only = argc > 1 ? argv[1] : nullptr;
    int ran = 0;
    for (const auto& t : kTests) {
        if (only && std::strcmp(only, t.name) != 0) continue;
        const int before = g_failures;
        std::printf("[ RUN  ] %s\n", t.name);
        t.fn();
        std::printf("[ %s ] %s\n", g_failures == before ? " OK " : "FAIL", t.name);
        ++ran;
    }
    if (ran == 0) {
        std::printf("no test named '%s'\n", only ? only : "");
        return 1;
    }
    std::printf("%d test(s), %d failure(s)\n", ran, g_failures);
    return g_failures ? 1 : 0;
}

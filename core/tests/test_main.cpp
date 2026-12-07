// Core test suite. Dependency-free: `sph_tests` runs everything and
// `sph_tests <name>` runs one test (each is registered with CTest separately).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <random>
#include <set>
#include <string>
#include <vector>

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
    // Müller viscosity kernel; visc_laplacian must equal its 3D Laplacian W'' + 2W'/r.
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
    CHECK_NEAR(s.spec().inacurate_radius, 0.1925, 1e-12);
    CHECK_NEAR(s.smoothing_radius(), 0.77, 1e-12);
    s.generate_water();
    CHECK(s.num_of_particles() == 198);  // "grid: 7x3x7 = 147, remainder placed randomly: 51"
}

void test_neighbors_match_bruteforce() {
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> U(-3, 3);  // includes negative coordinates
    std::vector<Vec3> pts(1500);
    for (auto& p : pts) p = {U(rng), U(rng), U(rng)};
    pts[7] = pts[3];  // an exactly coincident pair
    const double h = 0.5;
    NeighborGrid grid;
    grid.build(pts, h);
    NeighborList nl;
    build_neighbor_lists(grid, pts, h, nl);
    CHECK(nl.neighbor_offsets.size() == pts.size() + 1);
    for (size_t i = 0; i < pts.size(); ++i) {
        std::vector<int> got(nl.neighbor_indices.begin() + nl.neighbor_offsets[i],
                             nl.neighbor_indices.begin() + nl.neighbor_offsets[i + 1]);
        std::vector<int> want;
        for (size_t j = 0; j < pts.size(); ++j)
            if (j != i && distance_squared(pts[i], pts[j]) < h * h) want.push_back(static_cast<int>(j));
        std::sort(got.begin(), got.end());
        CHECK(std::adjacent_find(got.begin(), got.end()) == got.end());  // no duplicates
        if (got != want) {
            std::printf("  neighbor mismatch at %zu: got %zu want %zu\n", i, got.size(), want.size());
            ++g_failures;
            return;
        }
    }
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
    p.pressureMultiplier = 123.456;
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
    // 10 s of the default scene: finite, inside the side walls/floor, speed limited.
    SimParams p;
    Solver s(p);
    s.generate_water();
    RealtimeDriver d(s);
    const double dt = 1.0 / p.physics_hz;
    for (int f = 0; f < 600; ++f) d.tick(dt);
    SimStats st = s.compute_stats();
    CHECK(st.non_finite == 0);
    CHECK(st.avg_density > 0);
    // velocity_limit plus at most one gravity kick and one attract kick after the clamp
    CHECK(st.max_speed <= p.velocity_limit + p.gravConstant * dt + 1e-9);
    const double r = s.spec().inacurate_radius;
    const Vec3 lo = p.boundary_pos - p.boundary_dim * 0.5;
    const Vec3 hi = p.boundary_pos + p.boundary_dim * 0.5;
    const double tol = p.velocity_limit * dt + r;  // one step of travel past the wall
    for (const Vec3& q : s.positions) {
        CHECK(q.x > lo.x - tol && q.x < hi.x + tol);
        CHECK(q.z > lo.z - tol && q.z < hi.z + tol);
        CHECK(q.y > lo.y - tol);
    }
    std::printf("  after 10 s: avg_density=%.4f max_speed=%.4f above_domain=%d neighbors avg=%.2f\n",
                st.avg_density, st.max_speed, st.above_domain, st.avg_neighbors);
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

struct TestCase {
    const char* name;
    void (*fn)();
};

const TestCase kTests[] = {
    {"kernel_poly6_normalized", test_kernel_poly6_normalized},
    {"kernel_spiky_gradient", test_kernel_spiky_gradient},
    {"kernel_viscosity_laplacian", test_kernel_viscosity_laplacian},
    {"fluid_spec_matches_godot", test_fluid_spec_matches_godot},
    {"neighbors_match_bruteforce", test_neighbors_match_bruteforce},
    {"isolated_particle_density", test_isolated_particle_density},
    {"density_uses_per_particle_mass", test_density_uses_per_particle_mass},
    {"velocity_clamped_by_magnitude", test_velocity_clamped_by_magnitude},
    {"interaction_queue_coalesces_updates", test_interaction_queue_coalesces_updates},
    {"attract_pulls_toward_target", test_attract_pulls_toward_target},
    {"params_roundtrip", test_params_roundtrip},
    {"default_scene_stable", test_default_scene_stable},
    {"deterministic_across_threads", test_deterministic_across_threads},
};

}  // namespace

int main(int argc, char** argv) {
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

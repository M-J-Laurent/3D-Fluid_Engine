// sph_run: headless SPH runner for local runs and HPC batch jobs.
//
//   sph_run --config configs/default.cfg --frames 600 --out runs/test --every 10
//
// Advances `frames` fixed frames of 1/physics_hz seconds, using the same CFL
// substepping as the realtime driver. With --out it writes the effective
// config (params.cfg), per-frame stats (stats.csv) and particle snapshots
// (frame_XXXXXX.csv). Exit code: 0 ok, 1 usage/config error, 2 non-finite state.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>

#include "sph/calibration.hpp"
#include "sph/runtime.hpp"
#include "sph/io.hpp"
#include "sph/params.hpp"
#include "sph/solver.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace fs = std::filesystem;

namespace {

void usage() {
    std::puts(
        "usage: sph_run [options]\n"
        "  --config FILE      load 'key = value' parameters (see configs/default.cfg)\n"
        "  --set KEY=VALUE    override one parameter (repeatable, applied after --config)\n"
        "  --frames N         frames to simulate (default 600 = 10 s at 60 Hz)\n"
        "  --out DIR          write params.cfg, stats.csv and particle frames to DIR\n"
        "  --every K          write a particle frame every K frames (default 1; 0 = none)\n"
        "  --log-every K      print a stats line every K frames (default physics_hz)\n"
        "  --threads N        OpenMP threads (default: OMP_NUM_THREADS, else all but 2)\n"
        "  --priority P       low (default: keeps the desktop responsive) | normal\n"
        "  --dump-params      print the effective parameters and exit\n"
        "  --accuracy         print the accuracy dial's error budget (auto knobs resolved) and exit\n"
        "  --quiet            only print the summary\n");
}

}  // namespace

int main(int argc, char** argv) {
    sph::SimParams params;
    long long frames = 600;
    long long every = 1;
    long long log_every = -1;
    std::string out_dir;
    bool quiet = false, dump = false, accuracy_only = false;
    int threads_requested = 0;
    bool low_priority = true;
    std::string err;

    for (int a = 1; a < argc; ++a) {
        std::string arg = argv[a];
        auto next = [&](const char* what) -> std::string {
            if (a + 1 >= argc) {
                std::fprintf(stderr, "missing value for %s\n", what);
                std::exit(1);
            }
            return argv[++a];
        };
        if (arg == "--help" || arg == "-h") { usage(); return 0; }
        else if (arg == "--config") {
            if (!sph::load_params_file(params, next("--config"), &err)) { std::fprintf(stderr, "%s\n", err.c_str()); return 1; }
        } else if (arg == "--set") {
            std::string kv = next("--set");
            size_t eq = kv.find('=');
            if (eq == std::string::npos || !sph::set_param(params, kv.substr(0, eq), kv.substr(eq + 1), &err)) {
                std::fprintf(stderr, "--set %s: %s\n", kv.c_str(), eq == std::string::npos ? "expected KEY=VALUE" : err.c_str());
                return 1;
            }
        } else if (arg == "--frames") frames = std::atoll(next("--frames").c_str());
        else if (arg == "--out") out_dir = next("--out");
        else if (arg == "--every") every = std::atoll(next("--every").c_str());
        else if (arg == "--log-every") log_every = std::atoll(next("--log-every").c_str());
        else if (arg == "--threads") threads_requested = std::atoi(next("--threads").c_str());
        else if (arg == "--priority") {
            const std::string v = next("--priority");
            if (v != "low" && v != "normal") { std::fprintf(stderr, "--priority expects low|normal\n"); return 1; }
            low_priority = v == "low";
        } else if (arg == "--dump-params") dump = true;
        else if (arg == "--accuracy") accuracy_only = true;
        else if (arg == "--quiet") quiet = true;
        else { std::fprintf(stderr, "unknown option '%s'\n", arg.c_str()); usage(); return 1; }
    }

    const std::string runtime = sph::apply_runtime_defaults(threads_requested, low_priority);
    if (dump) { std::fputs(sph::dump_params(params).c_str(), stdout); return 0; }
    if (!quiet) std::printf("runtime: %s\n", runtime.c_str());
    if (log_every < 0) log_every = params.physics_hz;

    // Measure this machine / this scene and plan the knobs for balance_mode.
    std::fputs(sph::prepare_accuracy(params).c_str(), stdout);
    sph::Solver solver(params);
    solver.generate_water();
    sph::RealtimeDriver driver(solver);
    const double frame_dt = 1.0 / params.physics_hz;

    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    const auto& spec = solver.spec();
    std::printf("sph_run: %d particles (%.4g m^3 of fluid)  spacing=%.6g m  h=%.6g m  mass=%.6g kg (rho0*V=%.6g)\n"
                "         wall particles=%zu  c=%.4g m/s  B=%.6g Pa  frame_dt=%.6g s  substeps/frame=%d  threads=%d\n",
                solver.num_of_particles(), solver.num_of_particles() * spec.inacurate_CubicMeter_per_molecule,
                spec.particle_spacing, spec.smoothing_radius, solver.particle_mass(),
                params.target_density * spec.inacurate_CubicMeter_per_molecule, solver.boundary_positions.size(),
                solver.params().speed_of_sound,
                solver.tait_B(), frame_dt, driver.compute_substeps(frame_dt), threads);
    if (frame_dt / driver.compute_substeps(frame_dt) > driver.stability_dt() * (1 + 1e-9)) {
        std::fprintf(stderr,
                     "WARNING: max_substeps=%d caps the step at %.3g s but the CFL limit is %.3g s. The run will be\n"
                     "         unstable/inaccurate. Use --set max_substeps=%d (or more).\n",
                     solver.params().max_substeps, frame_dt / driver.compute_substeps(frame_dt), driver.stability_dt(),
                     static_cast<int>(std::ceil(frame_dt / driver.stability_dt())));
    }
    std::fputs(solver.accuracy_budget().report().c_str(), stdout);
    if (params.seconds_per_particle_eval > 0) {
        sph::CostModel cm;
        cm.seconds_per_particle_eval = params.seconds_per_particle_eval;
        cm.seconds_per_evaluation_fixed = params.seconds_per_evaluation_fixed;
        const double per_sim_s = sph::estimate_cost_per_sim_second(solver.params(), solver.spec(), cm);
        std::printf("estimated compute: %.3g s per simulated second -> %.4g s for %lld frames (%.3g s simulated)\n",
                    per_sim_s, per_sim_s * frames * frame_dt, frames, frames * frame_dt);
    }
    if (accuracy_only) return 0;

    std::ofstream stats_file, bodies_file;
    if (!out_dir.empty()) {
        std::error_code ec;
        fs::create_directories(out_dir, ec);
        if (ec) { std::fprintf(stderr, "cannot create '%s': %s\n", out_dir.c_str(), ec.message().c_str()); return 1; }
        std::ofstream(fs::path(out_dir) / "params.cfg") << sph::dump_params(params);
        std::ofstream(fs::path(out_dir) / "accuracy.txt") << solver.accuracy_budget().report();
        stats_file.open(fs::path(out_dir) / "stats.csv");
        stats_file << sph::stats_csv_header() << "\n";
        if (!solver.bodies().empty()) {
            bodies_file.open(fs::path(out_dir) / "bodies.csv");
            bodies_file << "frame,time,body,x,y,z,vx,vy,vz,ax,ay,az,wx,wy,wz,"
                           "fpx,fpy,fpz,fvx,fvy,fvz,tx,ty,tz\n";
        }
    }
    auto write_bodies = [&](long long f) {
        if (!bodies_file) return;
        for (const sph::Body& b : solver.bodies()) {
            char buf[512];
            std::snprintf(buf, sizeof buf,
                          "%lld,%.9g,%s,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,"
                          "%.9g,%.9g,%.9g,%.9g\n",
                          f, solver.time, b.spec.name.c_str(), b.x.x, b.x.y, b.x.z, b.v.x, b.v.y, b.v.z, b.a.x, b.a.y,
                          b.a.z, b.w.x, b.w.y, b.w.z, b.force_pressure.x, b.force_pressure.y, b.force_pressure.z,
                          b.force_viscous.x, b.force_viscous.y, b.force_viscous.z, b.torque.x, b.torque.y, b.torque.z);
            bodies_file << buf;
        }
    };
    auto write_frame = [&](long long f) {
        if (out_dir.empty() || every <= 0 || f % every != 0) return true;
        char name[64];
        std::snprintf(name, sizeof name, "frame_%06lld.csv", f);
        if (!sph::write_frame_csv(solver, (fs::path(out_dir) / name).string(), &err)) {
            std::fprintf(stderr, "%s\n", err.c_str());
            return false;
        }
        return true;
    };

    if (!write_frame(0)) return 1;
    if (!quiet) std::printf("%s\n", sph::stats_csv_header().c_str());

    const auto t_start = std::chrono::steady_clock::now();
    long long total_substeps = 0;
    sph::SimStats s = solver.compute_stats();
    const double e0 = s.kinetic_energy + s.potential_energy + s.internal_energy;
    const double top0 = s.top_y;
    // Divergence: the velocity clamp is a safety net that must stay idle (it
    // breaks the integrators). Firing for half a second of sim time means the
    // run has left its valid regime: stop and say so instead of grinding on.
    const long long diverge_frames = std::max(1, params.physics_hz / 2);
    long long clamp_streak = 0, clamps_before = solver.total_clamp_hits;
    for (long long f = 1; f <= frames; ++f) {
        const int sub = driver.tick(frame_dt);
        total_substeps += sub;
        s = solver.compute_stats();
        const std::string row = sph::stats_csv_row(f, solver.time, sub, driver.cfl_ratio, s);
        if (stats_file) stats_file << row << "\n";
        write_bodies(f);
        if (!quiet && log_every > 0 && (f % log_every == 0 || f == frames)) {
            std::printf("%s\n", row.c_str());
            std::fflush(stdout);  // a killed run keeps its log
        }
        if (!write_frame(f)) return 1;
        if (s.non_finite > 0) {
            std::fprintf(stderr, "non-finite state at frame %lld (%d particles), stopping\n", f, s.non_finite);
            return 2;
        }
        clamp_streak = solver.total_clamp_hits > clamps_before ? clamp_streak + 1 : 0;
        clamps_before = solver.total_clamp_hits;
        if (clamp_streak >= diverge_frames) {
            std::fprintf(stderr,
                         "DIVERGED at frame %lld (t = %.4g s): the velocity clamp fired every frame for %lld frames "
                         "(max speed %.3g m/s, KE %.4g J); stopping\n",
                         f, solver.time, clamp_streak, s.max_speed, s.kinetic_energy);
            return 3;
        }
    }
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::printf("done: %lld frames, %lld substeps, sim time %.4g s, wall %.4g s (%.3g ms/substep), above_domain=%d\n",
                frames, total_substeps, solver.time, wall, total_substeps ? 1000.0 * wall / total_substeps : 0.0,
                s.above_domain);
    const double e1 = s.kinetic_energy + s.potential_energy + s.internal_energy;
    std::printf("model-error indicators: max compression %.3g%%  Mach %.3g  surface rise %+.4g m\n"
                "  energy (kinetic+potential+elastic) %.6g J -> %.6g J  change %+.4g J (%s)\n",
                100.0 * s.max_compression, s.mach_number, s.top_y - top0, e0, e1, e1 - e0,
                e1 > e0 ? "GAINED: numerical energy injection" : "lost: dissipation, as expected");

    for (const auto& pr : solver.probes.all()) std::printf("%s\n", sph::probe_summary_text(pr).c_str());
    for (const sph::Body& b : solver.bodies()) {
        const sph::Vec3 F = b.mean_force(), T = b.mean_torque();
        std::printf("body %-12s %s %s  mean force (%.4g, %.4g, %.4g) N  torque (%.4g, %.4g, %.4g) N m  over %.3g s\n",
                    b.spec.name.c_str(), sph::to_string(b.spec.shape), sph::to_string(b.spec.motion), F.x, F.y, F.z,
                    T.x, T.y, T.z, b.avg_time);
        if (b.spec.motion == sph::BodyMotion::PRESCRIBED && b.spec.velocity.length() > 0) {
            const sph::Vec3 dir = b.spec.velocity.normalized();
            const double U = b.spec.velocity.length();
            const double A = sph::body_frontal_area(b.spec, dir);
            const double drag = -F.dot(dir);
            std::printf("     drag %.4g N  Cd = %.4g  (U %.4g m/s, frontal area %.4g m^2, Re = %.4g)\n", drag,
                        drag / (0.5 * params.target_density * U * U * A), U, A,
                        params.target_density * U * 2 * std::sqrt(A / 3.14159265358979) / params.dynamic_viscosity);
        }
        if (b.spec.motion == sph::BodyMotion::FREE)
            std::printf("     final position (%.4g, %.4g, %.4g)  velocity (%.4g, %.4g, %.4g)\n", b.x.x, b.x.y, b.x.z,
                        b.v.x, b.v.y, b.v.z);
    }
    if (!out_dir.empty() && !solver.probes.empty()) {
        std::error_code ec;
        fs::create_directories(fs::path(out_dir) / "probes", ec);
        std::ofstream summary(fs::path(out_dir) / "probes_summary.csv");
        summary << sph::probe_summary_header() << "\n";
        for (const auto& pr : solver.probes.all()) {
            summary << sph::probe_summary_row(pr) << "\n";
            if (!sph::write_probe_csv(pr, (fs::path(out_dir) / "probes" / (pr.spec.name + ".csv")).string(), &err))
                std::fprintf(stderr, "%s\n", err.c_str());
        }
    }
    return 0;
}

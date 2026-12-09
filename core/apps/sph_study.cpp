// sph_study: measure how the simulation error scales with a knob.
//
//   sph_study --config configs/hydrostatic_column.cfg --vary order_of_inacuracy=25.6,25.3,25 --frames 240
//   sph_study --config configs/hydrostatic_column.cfg --vary cfl_safety=0.4,0.2,0.1
//
// Runs the scene once per value of the varied parameter (everything else equal,
// with max_substeps uncapped so the CFL limit is always honored) and reports,
// for every probe:
//   - the measured mean and its standard error (statistical noise of the run),
//   - the error against the probe's reference (theory or experiment), if it has one,
//   - the OBSERVED CONVERGENCE ORDER p: error ~ (measure)^p, where measure is the
//     particle spacing if it changed between runs, otherwise the substep dt,
//     otherwise the varied value itself.
//     With a reference: p from consecutive pairs, ln(e1/e2) / ln(m1/m2).
//     Without one: Richardson extrapolation from consecutive triples, so no exact
//     answer is needed, only a convergent sequence.
// Differences smaller than ~2 standard errors are flagged as "noise": the run
// was too short or too noisy to resolve the trend.

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "sph/io.hpp"
#include "sph/runtime.hpp"
#include "sph/params.hpp"
#include "sph/solver.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct ProbeResult {
    std::string name;
    bool has_ref = false;
    double mean = 0, sem = 0, ref = 0, err = 0, err_sem = 0;
};

struct RunResult {
    std::string value;
    int particles = 0;
    double spacing = 0, h = 0, dt = 0, wall = 0;
    double max_compression = 0, mach = 0, energy_change = 0;
    std::vector<ProbeResult> probes;
};

void usage() {
    std::puts(
        "usage: sph_study --config FILE --vary KEY=v1,v2,... [options]\n"
        "  --set KEY=VALUE   fixed override (repeatable)\n"
        "  --frames N        frames per run (default 240 = 4 s at 60 Hz)\n"
        "  --threads N       OpenMP threads (default: OMP_NUM_THREADS, else all but 2)\n"
        "  --priority P      low (default: keeps the desktop responsive) | normal\n"
        "  --out FILE        also write the table as CSV\n"
        "The config needs at least one probe; give probes a reference (ref=hydrostatic or\n"
        "ref_pressure=...) to measure error against theory/experiment, and start= to skip settling.");
}

std::vector<std::string> split(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    for (std::string t; std::getline(ss, t, sep);)
        if (!t.empty()) out.push_back(t);
    return out;
}

double field_mean(const sph::Probe& p) {
    switch (p.spec.reference_field) {
        case sph::ProbeField::DENSITY: return p.density.mean;
        case sph::ProbeField::SPEED: return p.speed.mean;
        case sph::ProbeField::PRESSURE: default: return p.pressure.mean;
    }
}
double field_sem(const sph::Probe& p) {
    switch (p.spec.reference_field) {
        case sph::ProbeField::DENSITY: return p.density.std_error();
        case sph::ProbeField::SPEED: return p.speed.std_error();
        case sph::ProbeField::PRESSURE: default: return p.pressure.std_error();
    }
}

}  // namespace

int main(int argc, char** argv) {
    sph::SimParams base;
    std::string vary_key, out_csv, err;
    std::vector<std::string> values;
    long long frames = 240;
    int threads_requested = 0;
    bool low_priority = true;

    for (int a = 1; a < argc; ++a) {
        std::string arg = argv[a];
        auto next = [&]() -> std::string {
            if (a + 1 >= argc) { std::fprintf(stderr, "missing value for %s\n", arg.c_str()); std::exit(1); }
            return argv[++a];
        };
        if (arg == "--help" || arg == "-h") { usage(); return 0; }
        else if (arg == "--config") {
            if (!sph::load_params_file(base, next(), &err)) { std::fprintf(stderr, "%s\n", err.c_str()); return 1; }
        } else if (arg == "--set") {
            std::string kv = next();
            size_t eq = kv.find('=');
            if (eq == std::string::npos || !sph::set_param(base, kv.substr(0, eq), kv.substr(eq + 1), &err)) {
                std::fprintf(stderr, "--set %s: %s\n", kv.c_str(), err.c_str());
                return 1;
            }
        } else if (arg == "--vary") {
            std::string kv = next();
            size_t eq = kv.find('=');
            if (eq == std::string::npos) { std::fprintf(stderr, "--vary expects KEY=v1,v2,...\n"); return 1; }
            vary_key = kv.substr(0, eq);
            values = split(kv.substr(eq + 1), ',');
        } else if (arg == "--frames") frames = std::atoll(next().c_str());
        else if (arg == "--out") out_csv = next();
        else if (arg == "--threads") threads_requested = std::atoi(next().c_str());
        else if (arg == "--priority") {
            const std::string v = next();
            if (v != "low" && v != "normal") { std::fprintf(stderr, "--priority expects low|normal\n"); return 1; }
            low_priority = v == "low";
        } else { std::fprintf(stderr, "unknown option '%s'\n", arg.c_str()); usage(); return 1; }
    }
    std::printf("runtime: %s\n", sph::apply_runtime_defaults(threads_requested, low_priority).c_str());
    if (vary_key.empty() || values.size() < 2) { usage(); return 1; }
    if (base.probes.empty() && base.bodies.empty()) {
        std::fprintf(stderr, "the config has no probes or bodies to measure\n");
        return 1;
    }

    std::vector<RunResult> runs;
    for (const std::string& v : values) {
        sph::SimParams p = base;
        if (!sph::set_param(p, vary_key, v, &err)) { std::fprintf(stderr, "%s\n", err.c_str()); return 1; }
        p.max_substeps = std::numeric_limits<int>::max() / 2;  // never violate CFL in a study

        sph::Solver solver(p);
        solver.generate_water();
        sph::RealtimeDriver driver(solver);
        const double frame_dt = 1.0 / p.physics_hz;
        const sph::SimStats s0 = solver.compute_stats();
        std::printf("run %s=%s: %d particles, spacing %.4g m, %d substeps/frame ...\n", vary_key.c_str(), v.c_str(),
                    solver.num_of_particles(), solver.spec().particle_spacing, driver.compute_substeps(frame_dt));
        std::fflush(stdout);

        const auto t0 = std::chrono::steady_clock::now();
        sph::SimStats s;
        for (long long f = 0; f < frames; ++f) driver.tick(frame_dt);
        s = solver.compute_stats();

        RunResult r;
        r.value = v;
        r.particles = solver.num_of_particles();
        r.spacing = solver.spec().particle_spacing;
        r.h = solver.smoothing_radius();
        r.dt = driver.last_substep_dt;
        r.wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        r.max_compression = s.max_compression;
        r.mach = s.mach_number;
        r.energy_change = (s.kinetic_energy + s.potential_energy) - (s0.kinetic_energy + s0.potential_energy);
        for (const auto& pr : solver.probes.all()) {
            ProbeResult q;
            q.name = pr.spec.name;
            q.mean = field_mean(pr);
            q.sem = field_sem(pr);
            q.has_ref = pr.error.n > 0;
            if (q.has_ref) {
                q.err = pr.error.mean;
                q.err_sem = pr.error.std_error();
                q.ref = q.mean - q.err;
            }
            r.probes.push_back(q);
        }
        // Bodies: towed bodies report the drag coefficient (reference: the
        // body's ref_cd=, e.g. a standard drag curve or an experiment), the
        // others the mean vertical force (buoyancy) without a reference.
        for (const sph::Body& b : solver.bodies()) {
            ProbeResult q;
            const sph::Vec3 F = b.mean_force();
            if (b.spec.motion == sph::BodyMotion::PRESCRIBED && b.spec.velocity.length() > 0) {
                const sph::Vec3 dir = b.spec.velocity.normalized();
                const double U = b.spec.velocity.length();
                q.name = "Cd:" + b.spec.name;
                q.mean = -F.dot(dir) / (0.5 * p.target_density * U * U * sph::body_frontal_area(b.spec, dir));
                if (b.spec.ref_cd > 0) {
                    q.has_ref = true;
                    q.ref = b.spec.ref_cd;
                    q.err = q.mean - q.ref;
                }
            } else {
                q.name = "Fy:" + b.spec.name;
                q.mean = F.y;
            }
            r.probes.push_back(q);
        }
        runs.push_back(r);
    }

    // Which refinement measure changed?
    auto changed = [&](double RunResult::*m) {
        for (size_t i = 1; i < runs.size(); ++i)
            if (std::fabs(runs[i].*m - runs[0].*m) > 1e-12 * std::fabs(runs[0].*m)) return true;
        return false;
    };
    std::string measure_name;
    std::vector<double> measure(runs.size());
    if (changed(&RunResult::spacing)) {
        measure_name = "spacing";
        for (size_t i = 0; i < runs.size(); ++i) measure[i] = runs[i].spacing;
    } else if (changed(&RunResult::dt)) {
        measure_name = "dt";
        for (size_t i = 0; i < runs.size(); ++i) measure[i] = runs[i].dt;
    } else {
        measure_name = vary_key;
        for (size_t i = 0; i < runs.size(); ++i) measure[i] = std::atof(runs[i].value.c_str());
    }

    std::printf("\n=== varying %s (convergence measured against %s) ===\n", vary_key.c_str(), measure_name.c_str());
    std::printf("%-10s %9s %10s %11s %8s %9s %7s %12s\n", "value", "particles", "spacing_m", "substep_dt", "wall_s",
                "max_comp%", "Mach", "energy_dJ");
    for (const auto& r : runs)
        std::printf("%-10s %9d %10.4g %11.4g %8.2f %9.3f %7.4f %12.5g\n", r.value.c_str(), r.particles, r.spacing, r.dt,
                    r.wall, 100 * r.max_compression, r.mach, r.energy_change);

    std::ofstream csv;
    if (!out_csv.empty()) {
        csv.open(out_csv);
        csv << "probe,value,particles,spacing,dt,mean,sem,reference,error,error_sem,relative_error,observed_order\n";
    }

    const size_t np = runs[0].probes.size();
    for (size_t k = 0; k < np; ++k) {
        const bool ref = runs[0].probes[k].has_ref;
        std::printf("\nprobe '%s'%s\n", runs[0].probes[k].name.c_str(), ref ? "  (error vs reference)" : "  (no reference: Richardson)");
        std::printf("%-10s %14s %10s %14s %12s %9s %10s\n", "value", "mean", "sem", "reference", "error", "rel_err%",
                    "order p");
        for (size_t i = 0; i < runs.size(); ++i) {
            const ProbeResult& q = runs[i].probes[k];
            std::string order = "";
            if (ref && i > 0) {
                const ProbeResult& a = runs[i - 1].probes[k];
                const double noise = 2 * std::sqrt(a.err_sem * a.err_sem + q.err_sem * q.err_sem);
                if (std::fabs(a.err - q.err) < noise || q.err == 0) order = "noise";
                else {
                    char b[32];
                    std::snprintf(b, sizeof b, "%.2f",
                                  std::log(std::fabs(a.err) / std::fabs(q.err)) / std::log(measure[i - 1] / measure[i]));
                    order = b;
                }
            } else if (!ref && i > 1) {
                const ProbeResult& a = runs[i - 2].probes[k];
                const ProbeResult& b2 = runs[i - 1].probes[k];
                const double d1 = std::fabs(a.mean - b2.mean), d2 = std::fabs(b2.mean - q.mean);
                const double noise = 2 * std::sqrt(b2.sem * b2.sem + q.sem * q.sem);
                if (d2 < noise || d2 == 0) order = "noise";
                else {
                    char b[32];
                    std::snprintf(b, sizeof b, "%.2f", std::log(d1 / d2) / std::log(measure[i - 1] / measure[i]));
                    order = b;
                }
            }
            const double rel = ref && q.ref != 0 ? 100 * q.err / std::fabs(q.ref) : 0;
            if (ref)
                std::printf("%-10s %14.6g %10.3g %14.6g %+12.4g %+9.3f %10s\n", runs[i].value.c_str(), q.mean, q.sem,
                            q.ref, q.err, rel, order.c_str());
            else
                std::printf("%-10s %14.6g %10.3g %14s %12s %9s %10s\n", runs[i].value.c_str(), q.mean, q.sem, "-", "-",
                            "-", order.c_str());
            if (csv)
                csv << q.name << "," << runs[i].value << "," << runs[i].particles << "," << runs[i].spacing << ","
                    << runs[i].dt << "," << q.mean << "," << q.sem << "," << (ref ? q.ref : 0) << ","
                    << (ref ? q.err : 0) << "," << (ref ? q.err_sem : 0) << "," << rel / 100 << "," << order << "\n";
        }
    }
    std::puts("\norder p: error ~ measure^p. p ~ 1 first order, ~2 second order. 'noise' = change below 2 standard\n"
              "errors (run longer or average more probes). Standard errors assume independent samples (lower bound).");
    return 0;
}

// sph_replay: replay a recorded FluidSim (Godot) session headlessly, exactly.
//
// FluidSim writes the session when its `interaction_log` property is set
// (fluid_sim.tscn: ../runs/interaction_log.txt): the resolved parameters to
// <log>.cfg and every interaction command, pause/resume, step and reset keyed
// by the physics tick it was issued before. This tool rebuilds the solver from
// <log>.cfg, applies each event before the same tick and advances 1/physics_hz
// per tick through the same RealtimeDriver, so a bug seen in Godot can be
// traced without the editor or the renderer.
//
// usage: sph_replay <log> [--every TICKS] [--until TICK] [--threads N]
// Prints one health line every TICKS ticks (default 600 = 10 s at 60 Hz).
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "sph/params.hpp"
#include "sph/runtime.hpp"
#include "sph/solver.hpp"

namespace {

struct Event {
    long long tick = 0;
    std::string kind;  // cmd, pause, resume, step, reset
    sph::Interaction it{};
    int count = 0;
};

// Interior volume consistency: median over particles away from the free
// surface of (kernel-sum density)/(continuity density), relative to the
// initial state. 1.00 = the water occupies the volume its density says;
// < 1 = spread out (expanded), > 1 = packed (compressed).
double interior_ratio(const sph::Solver& s) {
    const auto& ns = s.near_surface();
    std::vector<double> r;
    for (int i = 0; i < s.num_of_particles(); ++i) {
        if (static_cast<size_t>(i) < ns.size() && ns[i] > 0.5) continue;
        r.push_back(s.kernel_density(i) / std::max(s.densities[i], sph::real(1)));
    }
    if (r.empty()) return 0;
    std::nth_element(r.begin(), r.begin() + r.size() / 2, r.end());
    return r[r.size() / 2];
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: sph_replay <log> [--every TICKS] [--until TICK] [--threads N]\n");
        return 1;
    }
    const std::string log_path = argv[1];
    long long every = 600, until = -1;
    int threads = 0;
    for (int a = 2; a < argc; ++a) {
        const std::string k = argv[a];
        auto next = [&]() { return a + 1 < argc ? std::string(argv[++a]) : std::string(); };
        if (k == "--every") every = std::max(1LL, std::atoll(next().c_str()));
        else if (k == "--until") until = std::atoll(next().c_str());
        else if (k == "--threads") threads = std::atoi(next().c_str());
    }
    std::printf("runtime: %s\n", sph::apply_runtime_defaults(threads, true).c_str());

    sph::SimParams p;
    std::string err;
    if (!sph::load_params_file(p, log_path + ".cfg", &err)) {
        std::fprintf(stderr, "%s\n", err.c_str());
        return 1;
    }

    std::vector<Event> events;
    long long last_tick = 0;
    {
        std::ifstream in(log_path);
        if (!in) { std::fprintf(stderr, "cannot read %s\n", log_path.c_str()); return 1; }
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream ss(line);
            Event e;
            ss >> e.kind >> e.tick;
            last_tick = std::max(last_tick, e.tick);
            if (e.kind == "cmd") {
                int type = 0, attract = 1;
                ss >> type >> e.it.ray_origin.x >> e.it.ray_origin.y >> e.it.ray_origin.z >> e.it.ray_dir.x >>
                    e.it.ray_dir.y >> e.it.ray_dir.z >> attract;
                e.it.type = static_cast<sph::InteractionType>(type);
                e.it.attract = attract != 0;
            } else if (e.kind == "step") {
                ss >> e.count;
            } else if (e.kind == "tick" || e.kind == "end") {
                continue;  // heartbeat / session end: only marks how long the session ran
            }
            events.push_back(e);
        }
    }
    if (until < 0) until = last_tick;
    std::printf("replaying %zu events over %lld ticks (%.1f s at %d Hz)\n", events.size(), until,
                static_cast<double>(until) / p.physics_hz, p.physics_hz);

    auto solver = std::make_unique<sph::Solver>(p);
    solver->generate_water();
    auto driver = std::make_unique<sph::RealtimeDriver>(*solver);
    const double dt = 1.0 / p.physics_hz;
    const sph::Vec3 lo = p.boundary_pos - p.boundary_dim * 0.5, hi = p.boundary_pos + p.boundary_dim * 0.5;

    auto report = [&](long long tick) {
        const sph::SimStats st = solver->compute_stats();
        int outside = 0;
        for (const auto& x : solver->positions)
            if (!(x.x > lo.x && x.x < hi.x && x.z > lo.z && x.z < hi.z && x.y > lo.y)) ++outside;
        std::printf("tick %7lld  t=%7.2f %s  KE=%9.1f  top=%6.2f  vmax=%5.2f  outside=%d  wall_guard=%d  "
                    "rho[%.0f,%.0f]  interior_volume_ratio=%.3f%s\n",
                    tick, solver->time, driver->play_state == sph::RealtimeDriver::PlayState::PAUSED ? "P" : " ",
                    st.kinetic_energy, st.top_y, st.max_speed, outside, solver->last_wall_contacts, st.min_density,
                    st.max_density, interior_ratio(*solver), st.non_finite ? "  NON-FINITE" : "");
        std::fflush(stdout);
        return st.non_finite == 0;
    };

    size_t ev = 0;
    std::sort(events.begin(), events.end(), [](const Event& a, const Event& b) { return a.tick < b.tick; });
    report(0);
    for (long long tick = 0; tick < until; ++tick) {
        for (; ev < events.size() && events[ev].tick == tick; ++ev) {
            const Event& e = events[ev];
            if (e.kind == "cmd") solver->queue_interaction(e.it);
            else if (e.kind == "pause") driver->pause();
            else if (e.kind == "resume") driver->resume();
            else if (e.kind == "step") driver->step(e.count);
            else if (e.kind == "reset") {
                const bool paused = driver->play_state == sph::RealtimeDriver::PlayState::PAUSED;
                solver = std::make_unique<sph::Solver>(p);
                solver->generate_water();
                driver = std::make_unique<sph::RealtimeDriver>(*solver);
                if (paused) driver->pause();
                std::printf("tick %7lld  -- reset --\n", tick);
            }
        }
        driver->tick(dt);
        if ((tick + 1) % every == 0 && !report(tick + 1)) return 2;
    }
    report(until);
    double checksum = 0;  // order-independent fingerprint of the final state
    for (const auto& x : solver->positions) checksum += x.x + 2 * x.y + 3 * x.z;
    std::printf("final: t=%.6f  particles=%d  position checksum %.6f\n", solver->time, solver->num_of_particles(),
                checksum);
    return 0;
}

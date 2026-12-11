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
// usage: sph_replay <log> [--every TICKS] [--until TICK] [--threads N] [--dump CSV]
// --dump writes the final fluid state (id, x, v, rho, p, kernel-sum density, near-surface weight).
// Prints one health line every TICKS ticks (default 600 = 10 s at 60 Hz).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <tuple>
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
    std::string kind;  // cmd, pause, resume, step, reset, thruster
    sph::Interaction it{};
    int count = 0;
    std::string name;            // thruster
    double thrust = 0, torque = 0;
};

// Median nearest-neighbour distance over all fluid particles (brute force; skipped
// above 20k particles). Compared with its initial value it measures the spacing
// the water actually has, independent of the smoothing length and of the surface.
double median_nn(const sph::Solver& s) {
    const int n = s.num_of_particles();
    if (n < 2 || n > 20000) return 0;
    std::vector<double> d(n);
#pragma omp parallel for
    for (int i = 0; i < n; ++i) {
        double best = 1e300;
        for (int j = 0; j < n; ++j)
            if (j != i) best = std::min(best, distance_squared(s.positions[i], s.positions[j]));
        d[i] = std::sqrt(best);
    }
    std::nth_element(d.begin(), d.begin() + n / 2, d.end());
    return d[n / 2];
}

double mean_y(const sph::Solver& s) {
    double m = 0;
    for (const auto& x : s.positions) m += x.y;
    return s.positions.empty() ? 0 : m / s.positions.size();
}

// Shape of the water, independent of the density field. Cells of the particle
// spacing s on a grid anchored at the floor: for each (x, z) column, the water
// fills from the floor up to the cell of its highest particle. Reports the
// standard deviation of particle heights, the volume under that surface
// (columns x s^3) and the fraction of those cells holding no particle (holes:
// porous or foamy water). Meaningful at rest; splashes inflate it while moving.
struct Shape {
    double y_std = 0, volume = 0, holes = 0;
};
Shape shape(const sph::Solver& s, double floor_y, double sp) {
    Shape r;
    const int n = s.num_of_particles();
    if (n == 0) return r;
    double m = 0, m2 = 0;
    for (const auto& x : s.positions) { m += x.y; m2 += x.y * x.y; }
    m /= n;
    r.y_std = std::sqrt(std::max(0.0, m2 / n - m * m));
    std::map<std::pair<long long, long long>, long long> top;  // column -> highest cell
    std::set<std::tuple<long long, long long, long long>> filled;
    for (const auto& x : s.positions) {
        const long long ix = std::llround(std::floor(x.x / sp)), iz = std::llround(std::floor(x.z / sp));
        const long long iy = std::max(0LL, std::llround(std::floor((x.y - floor_y) / sp)));
        auto [it, fresh] = top.emplace(std::make_pair(ix, iz), iy);
        if (!fresh) it->second = std::max(it->second, iy);
        filled.emplace(ix, iy, iz);
    }
    long long cells = 0;
    for (const auto& [col, t] : top) cells += t + 1;
    r.volume = cells * sp * sp * sp;
    r.holes = cells > 0 ? 1.0 - static_cast<double>(filled.size()) / cells : 0;
    return r;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: sph_replay <log> [--every TICKS] [--until TICK] [--threads N]\n");
        return 1;
    }
    const std::string log_path = argv[1];
    long long every = 600, until = -1;
    std::string dump_path;
    int threads = 0;
    for (int a = 2; a < argc; ++a) {
        const std::string k = argv[a];
        auto next = [&]() { return a + 1 < argc ? std::string(argv[++a]) : std::string(); };
        if (k == "--every") every = std::max(1LL, std::atoll(next().c_str()));
        else if (k == "--until") until = std::atoll(next().c_str());
        else if (k == "--threads") threads = std::atoi(next().c_str());
        else if (k == "--dump") dump_path = next();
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
            } else if (e.kind == "thruster") {
                ss >> e.name >> e.thrust >> e.torque;
            } else if (e.kind == "rpm") {
                ss >> e.name >> e.thrust;  // the rpm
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

    double nn0 = 0, y0 = 0, vol0 = 0, floor_y = 0;
    const double sp = solver->spec().particle_spacing;
    {
        double lo_y = 1e300;
        for (const auto& x : solver->positions) lo_y = std::min(lo_y, x.y);
        floor_y = lo_y - 0.5 * sp;  // bottom of the lowest lattice layer's cells
    }
    auto report = [&](long long tick) {
        const sph::SimStats st = solver->compute_stats();
        const double nn = median_nn(*solver), my = mean_y(*solver);
        const Shape sh = shape(*solver, floor_y, sp);
        if (nn0 == 0) { nn0 = nn; y0 = my; vol0 = sh.volume; }
        int outside = 0;
        for (const auto& x : solver->positions)
            if (!(x.x > lo.x && x.x < hi.x && x.z > lo.z && x.z < hi.z && x.y > lo.y)) ++outside;
        std::printf("tick %7lld  t=%7.2f %s  KE=%9.1f  top=%6.2f  vmax=%5.2f  outside=%d  wall_guard=%d  anchor=%d  "
                    "rho[%.0f,%.0f]  mean_y=%+.3f  y_std=%.3f  vol/vol0=%.3f  holes=%.2f  nn/nn0=%.3f%s\n",
                    tick, solver->time, driver->play_state == sph::RealtimeDriver::PlayState::PAUSED ? "P" : " ",
                    st.kinetic_energy, st.top_y, st.max_speed, outside, solver->last_wall_contacts, solver->last_anchor_active, st.min_density,
                    st.max_density, my - y0, sh.y_std, vol0 > 0 ? sh.volume / vol0 : 0.0, sh.holes, nn0 > 0 ? nn / nn0 : 0.0, st.non_finite ? "  NON-FINITE" : "");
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
            else if (e.kind == "thruster") solver->set_thruster(solver->thruster_index(e.name), e.thrust, e.torque);
            else if (e.kind == "rpm") solver->set_thruster_rpm(solver->thruster_index(e.name), e.thrust);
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
    if (!dump_path.empty()) {
        std::ofstream o(dump_path);
        o << "id,x,y,z,vx,vy,vz,rho,p,kernel_rho,near_surface\n";
        const auto& ns = solver->near_surface();
        for (int i = 0; i < solver->num_of_particles(); ++i) {
            const auto& x = solver->positions[i];
            const auto& v = solver->velocities[i];
            o << solver->particle_ids[i] << ',' << x.x << ',' << x.y << ',' << x.z << ',' << v.x << ',' << v.y << ',' << v.z << ','
              << solver->densities[i] << ',' << solver->pressures[i] << ',' << solver->kernel_density(i) << ','
              << (static_cast<size_t>(i) < ns.size() ? ns[i] : 0.0) << '\n';
        }
        std::printf("dumped %d particles to %s\n", solver->num_of_particles(), dump_path.c_str());
    }
    std::printf("final: t=%.6f  particles=%d  position checksum %.6f\n", solver->time, solver->num_of_particles(),
                checksum);
    return 0;
}

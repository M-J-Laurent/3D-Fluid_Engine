// sph_vehicle: run a vehicle through the VehicleIO interface with a simple
// demo controller, on either backend:
//
//   sph_vehicle --vehicle configs/vehicle_tube.vehicle --time 60                       # Fossen model
//   sph_vehicle --vehicle configs/vehicle_tube.vehicle --sph configs/vehicle_pool.cfg   # full SPH
//
// The controller is a template for real control code: it only uses
// VehicleIO::sense() and VehicleIO::command(), so it runs unchanged on both.
//   depth:  PI on the vertical thrusters (both push together),
//   pitch:  P on the trim weight (+ differential vertical thrust),
//   speed:  P on the stern thruster.
// Output CSV: time, position, depth, roll/yaw/pitch (deg), body velocity, trim, thrusts.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <string>

#include "sph/calibration.hpp"
#include "sph/params.hpp"
#include "sph/runtime.hpp"
#include "sph/solver.hpp"
#include "sph/vehicle.hpp"

namespace {

void usage() {
    std::puts(
        "usage: sph_vehicle --vehicle FILE [--sph CONFIG] [options]\n"
        "  --vehicle FILE    vehicle description (configs/vehicle_tube.vehicle)\n"
        "  --sph CONFIG      run in the SPH sim (the config needs a FREE body named like the vehicle)\n"
        "  --time T          seconds to simulate (default 30)\n"
        "  --dt DT           control period (default 0.02 s)\n"
        "  --depth D         target depth below the surface (default 1 m)\n"
        "  --speed U         target surge speed (default 0.3 m/s)\n"
        "  --surface Y       world y of the water surface (default: config's still water, else 0)\n"
        "  --out FILE        CSV log (default: stdout every second)\n"
        "  --noisy           the controller reads realistic sensors (noise, bias drift, rates; vehicle.hpp)\n"
        "  --threads N / --priority low|normal   as sph_run");
}

struct Controller {
    double depth_target = 1, speed_target = 0.3;
    double depth_int = 0;
    sph::ActuatorCommand step(const sph::SensorReadings& s, double dt, size_t thrusters) {
        sph::ActuatorCommand c;
        c.thrust.assign(thrusters, 0);
        const sph::Vec3 e = sph::euler_from_rotation(s.orientation);  // roll, yaw, pitch
        // Speed: stern thruster (index 0).
        if (thrusters > 0) c.thrust[0] = 40 * (speed_target - s.velocity_body.x);
        // Depth: vertical thrusters (indices 1, 2) push up when too deep.
        const double err = s.depth - depth_target;
        depth_int = std::clamp(depth_int + err * dt, -5.0, 5.0);
        const double heave = 6 * err + 0.8 * depth_int - 8 * (s.orientation * s.velocity_body).y;  // damp vertical speed
        const double pitch_cmd = -4 * e.z - 3 * s.angular_rate.z;  // level the nose: P + gyro damping
        if (thrusters > 2) {
            c.thrust[1] = heave + pitch_cmd;
            c.thrust[2] = heave - pitch_cmd;
        }
        // Trim weight: slowly move it to cancel steady pitch (nose up -> weight forward).
        c.trim_position = std::clamp(s.trim_position + 0.1 * e.z * dt, -0.5, 0.5);
        return c;
    }
};

}  // namespace

int main(int argc, char** argv) {
    std::string vehicle_file, sph_config, out_file;
    double T = 30, dt = 0.02, depth = 1, speed = 0.3, surface = NAN;
    int threads = 0;
    bool low_priority = true;
    bool noisy = false;
    for (int a = 1; a < argc; ++a) {
        const std::string arg = argv[a];
        auto next = [&]() -> std::string {
            if (a + 1 >= argc) { std::fprintf(stderr, "missing value for %s\n", arg.c_str()); std::exit(1); }
            return argv[++a];
        };
        if (arg == "--vehicle") vehicle_file = next();
        else if (arg == "--sph") sph_config = next();
        else if (arg == "--time") T = std::atof(next().c_str());
        else if (arg == "--dt") dt = std::atof(next().c_str());
        else if (arg == "--depth") depth = std::atof(next().c_str());
        else if (arg == "--speed") speed = std::atof(next().c_str());
        else if (arg == "--surface") surface = std::atof(next().c_str());
        else if (arg == "--out") out_file = next();
        else if (arg == "--noisy") noisy = true;
        else if (arg == "--threads") threads = std::atoi(next().c_str());
        else if (arg == "--priority") low_priority = next() != "normal";
        else if (arg == "--help" || arg == "-h") { usage(); return 0; }
        else { std::fprintf(stderr, "unknown option '%s'\n", arg.c_str()); usage(); return 1; }
    }
    if (vehicle_file.empty()) { usage(); return 1; }
    std::string err;
    sph::VehicleSpec spec;
    if (!sph::load_vehicle_spec(vehicle_file, spec, &err)) { std::fprintf(stderr, "%s\n", err.c_str()); return 1; }
    std::printf("runtime: %s\n", sph::apply_runtime_defaults(threads, low_priority).c_str());

    std::unique_ptr<sph::Solver> solver;
    std::unique_ptr<sph::VehicleIO> vehicle;
    if (!sph_config.empty()) {
        sph::SimParams p;
        if (!sph::load_params_file(p, sph_config, &err)) { std::fprintf(stderr, "%s\n", err.c_str()); return 1; }
        sph::add_vehicle_actuator_disks(spec, p);  // thrusters with a radius push the water
        std::fputs(sph::prepare_accuracy(p).c_str(), stdout);
        solver = std::make_unique<sph::Solver>(p);
        solver->generate_water();
        if (std::isnan(surface)) surface = p.fluid_pos.y + 0.5 * p.fluid_dim.y;
        auto sv = std::make_unique<sph::SphVehicle>(*solver, spec, surface);
        if (!sv->ok()) {
            std::fprintf(stderr, "the SPH config has no body named '%s' (motion=FREE)\n", spec.name.c_str());
            return 1;
        }
        std::printf("backend: SPH (%d fluid particles)\n", solver->num_of_particles());
        vehicle = std::move(sv);
    } else {
        if (std::isnan(surface)) surface = 0;
        auto fv = std::make_unique<sph::FossenVehicle>(spec, surface);
        fv->position = {0, surface - depth, 0};  // start at the target depth (CG)
        std::printf("backend: Fossen model\n");
        vehicle = std::move(fv);
    }

    std::ofstream out;
    if (!out_file.empty()) out.open(out_file);
    const char* header = "time,x,y,z,depth,roll_deg,yaw_deg,pitch_deg,u,v,w,trim,thrust0,thrust1,thrust2,rpm0,rpm1,rpm2";
    if (out) out << header << "\n";
    else std::printf("%s\n", header);
    Controller ctl;
    sph::NoisySensors sensors;
    ctl.depth_target = depth;
    ctl.speed_target = speed;
    const long long steps = static_cast<long long>(std::ceil(T / dt));
    const double rad = 180 / 3.14159265358979;
    for (long long k = 0; k <= steps; ++k) {
        const sph::SensorReadings truth = vehicle->sense();
        const sph::SensorReadings s = noisy ? sensors.read(truth) : truth;  // the log shows the truth
        sph::ActuatorCommand c = ctl.step(s, dt, spec.thrusters.size());
        // Thrust allocation: propeller thrusters are driven by rpm. Invert their
        // open-water curve at the speed the controller senses along each axis
        // (DVL velocity; what real control software would use).
        c.rpm.assign(spec.thrusters.size(), 0);
        for (size_t t = 0; t < spec.thrusters.size(); ++t)
            if (spec.thrusters[t].rpm_driven())
                c.rpm[t] = sph::thruster_rpm_for_thrust(spec, t, c.thrust[t],
                                                         s.velocity_body.dot(spec.thrusters[t].direction));
        vehicle->command(c);
        const sph::Vec3 e = sph::euler_from_rotation(truth.orientation);
        char row[512];
        std::snprintf(row, sizeof row, "%.4f,%.5f,%.5f,%.5f,%.5f,%.3f,%.3f,%.3f,%.5f,%.5f,%.5f,%.4f,%.3f,%.3f,%.3f,%.1f,%.1f,%.1f",
                      truth.time, truth.position.x, truth.position.y, truth.position.z, truth.depth, e.x * rad,
                      e.y * rad, e.z * rad, truth.velocity_body.x, truth.velocity_body.y, truth.velocity_body.z,
                      truth.trim_position,
                      c.thrust.size() > 0 ? c.thrust[0] : 0.0, c.thrust.size() > 1 ? c.thrust[1] : 0.0,
                      c.thrust.size() > 2 ? c.thrust[2] : 0.0, c.rpm.size() > 0 ? c.rpm[0] : 0.0,
                      c.rpm.size() > 1 ? c.rpm[1] : 0.0, c.rpm.size() > 2 ? c.rpm[2] : 0.0);
        if (out) out << row << "\n";
        else if (k % static_cast<long long>(std::max(1.0, 1.0 / dt)) == 0) {
            std::printf("%s\n", row);
            std::fflush(stdout);
        }
        if (k < steps) vehicle->step(dt);
    }
    return 0;
}

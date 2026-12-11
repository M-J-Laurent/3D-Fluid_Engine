#pragma once
// Thrusters as actuator disks (Rankine-Froude momentum theory; the standard
// propeller model when the blades themselves are not resolved).
//
// A thin disk applies the commanded thrust T to the fluid particles inside it,
// along -axis (the vehicle is pushed along +axis), plus an optional swirl
// torque Q about the axis. Per-particle weights are smooth in position
// (raised-cosine across the thickness, smooth radial edge), and the forces are
// normalized by the weights actually present, so the fluid receives exactly
// -T (and torque Q) and the attached body exactly the reaction: momentum is
// conserved by construction. When the disk leaves the water the thrust drops
// with the immersed share of the disk (ventilation).
//
// Config (repeatable), position and axis in world coordinates at t = 0:
//   thruster = NAME cx cy cz  ax ay az  radius=R [thrust=N] [torque=Nm]
//              [thickness=T] [body=BODY]
//   body=BODY: the disk moves with that body (vehicle thrusters); the reaction
//   force and torque act on it. Without it the disk is fixed in space.
//   thickness: total axial thickness [m] (default: the kernel support h).
// thrust/torque are commands; change them at run time with Solver::set_thruster.

#include <string>

#include "sph/vec3.hpp"

namespace sph {

struct ThrusterSpec {
    std::string name;
    Vec3 center{};
    Vec3 axis{1, 0, 0};  // unit, direction the vehicle is pushed
    real radius = 0.1;
    real thrust = 0;     // [N]
    real torque = 0;     // [N m] swirl given to the fluid about +axis (reaction on the body)
    real thickness = 0;  // [m]; 0 = kernel support h
    std::string body;    // attached body name ("" = fixed in space)
};

bool parse_thruster_spec(const std::string& text, ThrusterSpec& out, std::string* err);
std::string format_thruster_spec(const ThrusterSpec& t);

// Runtime state of one thruster.
struct ActuatorDisk {
    ThrusterSpec spec;
    int body = -1;          // index into the solver's bodies, -1 = fixed
    Vec3 local_center{};    // body frame (relative to the body's centre), if attached
    Vec3 local_axis{};
    real full_weight = 0;   // rho0 * weighted disk volume: sum m w of a fully immersed disk
    // Last evaluation, world frame:
    Vec3 center{}, axis{};
    real immersion = 0;     // immersed share of the disk (0..1)
    real thrust_applied = 0;  // [N] thrust actually delivered (command x immersion)
    real torque_applied = 0;
    real inflow = 0;        // weighted mean fluid velocity through the disk along -axis [m/s]
    int particles = 0;      // fluid particles inside the disk
};

}  // namespace sph

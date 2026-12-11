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
//
// Propeller (optional): the command becomes the shaft speed and the open-water
// curves give thrust and torque (Fossen 2011; Carlton, Marine Propellers):
//   T = rho n|n| D^4 K_T(J),  Q = rho n|n| D^5 K_Q(J),  J = V_a / (|n| D),
// n = rpm / 60, D = 2 radius, V_a = advance speed (undisturbed inflow).
//   rpm=N            shaft speed command (Solver::set_thruster_rpm at run time)
//   kt=a,b kq=c,d    linear curves K_T = a + b J, K_Q = c + d J, or
//   curve=FILE       measured open-water table, lines "J KT KQ" (manufacturer
//                    or tank data; interpolated, held flat beyond the ends)
// The disk can't sample V_a directly (its own induced flow is there): it is
// recovered from the disk's mean relative inflow v_d by momentum theory,
//   V_a = v_d - T / (2 rho A v_d),
// low-pass filtered over 0.1 s. J is clamped to the
// curve's range (>= 0). Reported: J, K_T, K_Q, shaft power 2 pi n Q and the
// open-water efficiency J K_T / (2 pi K_Q).

#include <array>
#include <string>
#include <vector>

#include "sph/vec3.hpp"

namespace sph {

// Propeller open-water curves K_T(J), K_Q(J): a measured table or a linear fit.
struct PropellerCurve {
    real kt[2] = {0, 0}, kq[2] = {0, 0};  // linear: K = a + b J
    std::string file;                     // table source ("" = linear)
    std::vector<std::array<real, 3>> table;  // J, KT, KQ (sorted by J)
    bool active() const { return !table.empty() || kt[0] != 0 || kt[1] != 0; }
    bool load(const std::string& path, std::string* err);  // lines "J KT KQ"
    // K_T and K_Q at J (table: linear interpolation, flat beyond the ends).
    void coefficients(real J, real* KT, real* KQ) const;
    // Range of J the curve covers (linear: 0 to the zero-thrust J).
    void j_range(real* lo, real* hi) const;
    struct Point {
        real J = 0, KT = 0, KQ = 0;
        real thrust = 0, torque = 0;  // [N], [N m]; sign of n (reverse = negative)
    };
    // Open water at shaft speed n [rev/s] and advance speed Va [m/s], diameter D.
    Point evaluate(real rho, real D, real n, real Va) const;
    // Thrust allocation: the shaft speed [rev/min] that gives thrust T at
    // advance speed Va, limited to |rpm| <= max_rpm (bisection; thrust grows
    // with |n| at a fixed Va). Reverse thrust uses the same curve (approximation).
    real rpm_for_thrust(real rho, real D, real T, real Va, real max_rpm) const;
};

struct ThrusterSpec {
    std::string name;
    Vec3 center{};
    Vec3 axis{1, 0, 0};  // unit, direction the vehicle is pushed
    real radius = 0.1;
    real thrust = 0;     // [N]
    real torque = 0;     // [N m] swirl given to the fluid about +axis (reaction on the body)
    real thickness = 0;  // [m]; 0 = kernel support h
    std::string body;    // attached body name ("" = fixed in space)
    // Propeller (see above). Active when a curve is given.
    real rpm = 0;
    PropellerCurve propeller_curve;
    bool propeller() const { return propeller_curve.active(); }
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
    Vec3 velocity{};        // disk velocity (moves with its body)
    // Propeller state:
    real advance_speed = 0;  // V_a, filtered [m/s]
    real J = 0, KT = 0, KQ = 0;
    real power = 0;          // shaft power 2 pi n Q [W]
    real efficiency = 0;     // open-water J K_T / (2 pi K_Q)
};

}  // namespace sph

#pragma once
// Solid bodies in the fluid: obstacles, towed models and free-floating rigid
// bodies (the future hull). A body is a set of boundary particles on the fluid
// lattice (like the container walls, same mass and ADAMI pressure), moving
// rigidly with the body. The fluid's reaction on those particles gives the
// hydrodynamic force and torque on the body.
//
// Config (repeatable), centre + size in metres, body frame = world axes at t=0:
//   body = NAME sphere   cx cy cz  r                     [options]
//   body = NAME box      cx cy cz  hx hy hz              [options]   (half extents)
//   body = NAME cylinder cx cy cz  r  half_length axis=x|y|z  [options]
//   body = NAME mesh     cx cy cz  file=hull.stl [scale=0.001]  [options]
//          (CAD mesh, STL binary/ASCII; its volume centroid is placed at c;
//           scale converts the file's units to metres, e.g. mm -> 0.001)
// options:
//   motion=FIXED (default) | PRESCRIBED | FREE
//   velocity=vx,vy,vz   PRESCRIBED: towing velocity, reached smoothly over ramp=T s
//   angular_velocity=wx,wy,wz   PRESCRIBED: spin about the body's centroid [rad/s], same ramp
//   oscillation=ax,ay,az period=T   PRESCRIBED: add an oscillation of amplitude a [m]:
//                       displacement a r(t) sin(2 pi t / T), r = the ramp below (use
//                       ~2 periods for waves). A box doing this is a piston wave maker.
//   ramp=T              (default 0.5 s)
//   density=RHO         FREE: body density in kg/m^3 (default 1000, neutral)
//   ref_cd=CD           reference drag coefficient (sph_study reports the error against it)

#include <memory>
#include <string>
#include <vector>

#include "sph/mesh.hpp"
#include "sph/vec3.hpp"

namespace sph {

enum class BodyShape { SPHERE, BOX, CYLINDER, MESH };
inline constexpr int kMaxBodies = 16;
enum class BodyMotion { FIXED, PRESCRIBED, FREE };

struct BodySpec {
    std::string name;
    BodyShape shape = BodyShape::SPHERE;
    Vec3 center{};
    Vec3 half{};        // BOX: half extents
    real radius = 0;    // SPHERE, CYLINDER
    real half_length = 0;  // CYLINDER
    int axis = 0;       // CYLINDER: 0 = x, 1 = y, 2 = z
    std::string mesh_file;  // MESH
    real mesh_scale = 1;    // MESH: file units -> metres
    std::shared_ptr<const TriangleMesh> mesh;  // MESH, loaded at parse time
    BodyMotion motion = BodyMotion::FIXED;
    Vec3 velocity{};    // PRESCRIBED
    Vec3 angular_velocity{};  // PRESCRIBED [rad/s, world], same ramp (spin tests: rotational coefficients)
    real ramp_time = 0.5;
    Vec3 oscillation{};          // PRESCRIBED: amplitude [m] (0 = none)
    real oscillation_period = 0; // [s]
    real density = 1000;  // FREE
    real ref_cd = 0;      // PRESCRIBED: reference drag coefficient for sph_study (0 = none)
};

bool parse_body_spec(const std::string& text, BodySpec& out, std::string* err);
std::string format_body_spec(const BodySpec& b);
const char* to_string(BodyShape s);
const char* to_string(BodyMotion m);

// Geometry in the body frame (origin at the centre).
bool body_contains(const BodySpec& b, const Vec3& local);
real body_depth(const BodySpec& b, const Vec3& local);  // > 0 inside: distance to the surface (box/cylinder: to the nearest face)
real body_volume(const BodySpec& b);
real body_frontal_area(const BodySpec& b, const Vec3& direction);  // projected area normal to direction
Mat3 body_unit_inertia(const BodySpec& b);  // inertia tensor per unit mass, body frame
Vec3 body_half_extent(const BodySpec& b);   // axis-aligned bounding half extents

// Prescribed towing: velocity(t) = V * smoothstep ramp (C1, so the fluid sees
// no impulsive start).
Vec3 prescribed_velocity(const BodySpec& b, real t);
Vec3 prescribed_acceleration(const BodySpec& b, real t);
Vec3 prescribed_angular_velocity(const BodySpec& b, real t);
Vec3 prescribed_angular_acceleration(const BodySpec& b, real t);

// Runtime state of one body.
struct Body {
    BodySpec spec;
    Vec3 x{};             // centre position
    Mat3 R = Mat3::identity();  // orientation (body -> world)
    Vec3 v{};             // centre velocity
    Vec3 w{};             // angular velocity (world)
    Vec3 a{};             // centre acceleration (last step; ADAMI wall term)
    Vec3 alpha{};         // angular acceleration (world)
    real mass = 0;
    Mat3 inertia_body;    // body frame, about the centre of mass
    // Centre of mass, body frame, relative to x (0 unless set: a vehicle's trim
    // weight moves it). FREE dynamics run on the CoM; x follows.
    Vec3 com_local{};
    Vec3 x_com{}, v_com{};
    bool mass_set = false;
    // External load (world): thrusters etc. Force at the CoM, torque about it.
    Vec3 external_force{}, external_torque{};
    // Reaction of the actuator-disk thrusters attached to this body (world;
    // torque about the centre x), from the last evaluation.
    Vec3 thruster_force{}, thruster_torque{};
    // Rigid contact with walls / other bodies (world; torque about the centre
    // x), from the last step, and the number of touching particle pairs.
    Vec3 contact_force{}, contact_torque{};
    int contacts = 0;
    size_t first = 0, count = 0;  // range in the solver's boundary arrays
    std::vector<Vec3> local;      // particle offsets, body frame
    // Fluid force on the body from the last evaluation [N], split by origin,
    // and torque about the centre [N m].
    Vec3 force_pressure{}, force_viscous{}, torque{};
    // Time averages since stats_start (drag/lift probes).
    real stats_start = 0;
    real avg_time = 0;
    Vec3 force_sum{}, torque_sum{};
    Vec3 mean_force() const { return avg_time > 0 ? force_sum / avg_time : Vec3{}; }
    Vec3 mean_torque() const { return avg_time > 0 ? torque_sum / avg_time : Vec3{}; }
};

}  // namespace sph

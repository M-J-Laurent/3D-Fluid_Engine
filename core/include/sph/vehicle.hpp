#pragma once
// Vehicle models for control design, behind ONE sensor/actuator interface so
// control code runs unchanged against:
//   - FossenVehicle: a coefficient-based 6-DOF model (Fossen 2011, "Handbook of
//     Marine Craft Hydrodynamics and Motion Control"), thousands of times
//     faster than real time; coefficients fitted from SPH runs (study/fit_vehicle.py);
//   - SphVehicle: the same vehicle as a FREE body in the full SPH simulation.
//
// Frames: world = the simulation's (x, y up, z), metres. Body frame: x forward
// (the hull axis, along which the trim weight slides), y up, z starboard.
// Body velocities nu = [u v w | p q r] are in the body frame.
//
// Model:  M nu_dot + C(nu) nu + D(nu) nu + g(eta) = tau
//   M = M_RB + M_A (rigid body about the CG + diagonal added mass),
//   C(nu) = rigid-body + added-mass Coriolis/centripetal terms,
//   D(nu) = diag(linear) + diag(quadratic) |nu|,
//   g(eta) = weight at the CG and buoyancy at the CB (world vertical),
//   tau = thrusters (+ any external force).
// The trim weight (the user's sliding-weight design) moves the CG along body x:
// r_g = (m_hull r_g,hull + m_w x_w e_x) / m. That is what pitches the vehicle.

#include <string>
#include <vector>

#include "sph/thrusters.hpp"
#include "sph/vec3.hpp"

namespace sph {

class Solver;

struct Thruster {
    Vec3 position{};   // body frame [m], relative to the hull reference point
    Vec3 direction{1, 0, 0};  // body frame, unit
    real max_thrust = 10;     // N (commands are clamped to +-max)
    // SPH backend: actuator-disk radius [m]. > 0: the thruster pushes the water
    // (an actuator disk attached to the hull, see thrusters.hpp), so its jet
    // interacts with the hull, the free surface and other thrusters. 0: the
    // force is applied straight to the hull. The Fossen backend ignores it.
    real radius = 0;
    // Propeller (optional): the thruster is driven by shaft speed. Commands
    // come in ActuatorCommand::rpm (clamped to +-max_rpm) and the thrust and
    // torque follow the open-water curves at the advance speed it sees, in both
    // backends (diameter = 2 radius, so radius must be set).
    real max_rpm = 0;
    PropellerCurve propeller;
    bool rpm_driven() const { return propeller.active() && radius > 0; }
};

struct VehicleSpec {
    std::string name = "vehicle";
    real hull_mass = 10;         // kg, without the trim weight
    Vec3 hull_cg{0, -0.02, 0};   // body frame [m], hull alone
    Mat3 hull_inertia;           // about the hull CG, body frame [kg m^2]
    real volume = 0.01;          // displaced volume [m^3]
    Vec3 cb{};                   // centre of buoyancy, body frame [m]
    real trim_mass = 1;          // kg of sliding weight
    real trim_min = -0.2, trim_max = 0.2;  // travel along body x [m]
    real trim_speed = 0.05;      // m/s the weight can move
    real added_mass[6] = {0, 0, 0, 0, 0, 0};       // X_udot.. as positive masses/inertias
    real linear_damping[6] = {0, 0, 0, 0, 0, 0};   // N/(m/s), N m/(rad/s)
    real quadratic_damping[6] = {0, 0, 0, 0, 0, 0};
    real water_density = 1000;
    real gravity = 9.81;
    std::vector<Thruster> thrusters;
};

// "key = value" lines (vehicle config; also used by study/fit_vehicle.py output):
//   hull_mass, hull_cg = x y z, hull_inertia = Ixx Iyy Izz, volume, cb = x y z,
//   trim_mass, trim_range = min max, trim_speed,
//   added_mass = 6 values, linear_damping = 6, quadratic_damping = 6,
//   thruster = px py pz  dx dy dz  max [radius]
//   propeller = INDEX max_rpm kt_a kt_b kq_a kq_b   (thruster INDEX, 0-based, after its line:
//               rpm-driven, linear open-water curves K = a + b J)
//   propeller_curve = INDEX max_rpm FILE             (same, measured "J KT KQ" table)
bool load_vehicle_spec(const std::string& path, VehicleSpec& out, std::string* err);

struct SimParams;
// Adds one actuator disk per vehicle thruster with radius > 0 to an SPH
// config, attached to the body named like the vehicle (named VEHICLE_t0,
// VEHICLE_t1, ... by thruster index). Call before constructing the Solver;
// SphVehicle then routes those thrusters' commands to the disks.
void add_vehicle_actuator_disks(const VehicleSpec& v, SimParams& p);

// Thrust allocation for controllers: the rpm that makes thruster k deliver
// `thrust` at advance speed `advance_speed` (the vehicle's speed along the
// thruster axis, e.g. from the DVL), from its open-water curve; clamped to
// max_rpm. 0 for a thruster that isn't rpm-driven.
real thruster_rpm_for_thrust(const VehicleSpec& v, size_t k, real thrust, real advance_speed);
bool set_vehicle_param(VehicleSpec& v, const std::string& key, const std::string& value, std::string* err);

// What the controller can command.
struct ActuatorCommand {
    std::vector<real> thrust;  // per thruster, N (thrusters without a propeller)
    std::vector<real> rpm;     // per thruster, rev/min (propeller thrusters; their thrust entry is ignored)
    real trim_position = 0;    // target position of the sliding weight along body x [m]
};

// What the controller can read (ideal sensors; add noise/bias in the controller tests).
struct SensorReadings {
    real time = 0;
    Vec3 specific_force{};   // IMU accelerometer, body frame [m/s^2] (a - g, gravity included)
    Vec3 angular_rate{};     // gyro, body frame [rad/s]
    Mat3 orientation;        // body -> world (an AHRS output)
    real depth = 0;          // below the reference surface [m]
    real pressure = 0;       // hydrostatic gauge pressure at the reference point [Pa]
    Vec3 velocity_body{};    // DVL, body frame [m/s]
    Vec3 position{};         // world [m] (GPS at the surface / acoustic positioning)
    real trim_position = 0;  // where the sliding weight is [m]
};

// The one interface both models implement.
class VehicleIO {
public:
    virtual ~VehicleIO() = default;
    virtual void command(const ActuatorCommand& c) = 0;
    virtual void step(real dt) = 0;
    virtual SensorReadings sense() const = 0;
    virtual const VehicleSpec& spec() const = 0;
};

class FossenVehicle final : public VehicleIO {
public:
    explicit FossenVehicle(const VehicleSpec& s, real surface_y = 0);
    void command(const ActuatorCommand& c) override { cmd_ = c; }
    void step(real dt) override;  // RK4 on (eta, nu); the trim weight slews at trim_speed
    SensorReadings sense() const override;
    const VehicleSpec& spec() const override { return spec_; }

    // State (public for tests/plots).
    Vec3 position{};          // world, reference point
    Mat3 R = Mat3::identity();  // body -> world
    real nu[6] = {0, 0, 0, 0, 0, 0};
    real trim = 0;            // current weight position
    real time = 0;
    Vec3 external_force{}, external_torque{};  // world, optional disturbances

private:
    void derivatives(const Vec3& pos, const Mat3& R, const real* nu, real* nu_dot) const;
    VehicleSpec spec_;
    ActuatorCommand cmd_;
    real surface_y_;
    real last_nu_dot_[6] = {0, 0, 0, 0, 0, 0};
};

// The vehicle as a FREE body in the SPH sim: the body named spec.name must
// exist in the solver's config with motion=FREE. Thrusters and the trim
// weight act through Solver::set_body_load / set_body_mass_properties.
class SphVehicle final : public VehicleIO {
public:
    SphVehicle(Solver& solver, const VehicleSpec& s, real surface_y = 0);
    void command(const ActuatorCommand& c) override { cmd_ = c; }
    void step(real dt) override;  // advances the SPH sim by dt (substeps inside)
    SensorReadings sense() const override;
    const VehicleSpec& spec() const override { return spec_; }
    bool ok() const { return body_ >= 0; }

private:
    void apply_mass_properties();
    Solver& solver_;
    VehicleSpec spec_;
    ActuatorCommand cmd_;
    int body_ = -1;
    real trim_ = 0;
    real surface_y_;
    Vec3 last_v_{};
    Vec3 last_accel_{};
};

// Realistic sensors on top of either backend's ideal readings, so controllers
// are tuned against what hardware delivers. Per channel: white noise (std),
// a bias that random-walks (bias_walk per sqrt(s)), quantization, and an
// update rate (between updates the last value is held). Defaults ~ a cheap
// MEMS IMU + a 30 bar pressure sensor + a small DVL. Deterministic (seeded).
struct SensorNoise {
    real accel_std = 0.02, accel_bias_walk = 0.002;   // m/s^2, m/s^2/sqrt(s)
    real gyro_std = 0.002, gyro_bias_walk = 0.0002;   // rad/s, rad/s/sqrt(s)
    real attitude_std = 0.005;                        // rad (AHRS output)
    real depth_std = 0.005, depth_resolution = 0.002; // m
    real velocity_std = 0.01;                         // m/s (DVL)
    real position_std = 0.5;                          // m (acoustic/GPS fix)
    real imu_rate = 100, depth_rate = 20, dvl_rate = 5, position_rate = 1;  // Hz
    unsigned long long seed = 12345;
};

class NoisySensors {
public:
    explicit NoisySensors(const SensorNoise& n = {}) : n_(n), state_(n.seed ? n.seed : 1) {}
    // Feed the ideal reading at its time; returns what the sensors report.
    SensorReadings read(const SensorReadings& ideal);
    const Vec3& accel_bias() const { return accel_bias_; }
    const Vec3& gyro_bias() const { return gyro_bias_; }

private:
    real gauss();
    Vec3 gauss3(real s) { return {gauss() * s, gauss() * s, gauss() * s}; }
    SensorNoise n_;
    unsigned long long state_;
    Vec3 accel_bias_{}, gyro_bias_{};
    SensorReadings held_{};
    real last_time_ = -1, next_imu_ = -1, next_depth_ = -1, next_dvl_ = -1, next_pos_ = -1;
};

// Helpers.
Vec3 vehicle_cg(const VehicleSpec& s, real trim);          // body frame
Mat3 vehicle_inertia_about_cg(const VehicleSpec& s, real trim);
Vec3 euler_from_rotation(const Mat3& R);                   // (roll about x, yaw about y, pitch about z) [rad]

}  // namespace sph

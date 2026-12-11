#include "sph/vehicle.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>

#include "sph/solver.hpp"

namespace sph {

namespace {

bool parse_reals(const std::string& s, std::vector<real>& out) {
    std::string t = s;
    for (char& c : t)
        if (c == ',') c = ' ';
    std::istringstream in(t);
    out.clear();
    std::string w;
    while (in >> w) {
        char* end = nullptr;
        const real v = std::strtod(w.c_str(), &end);
        if (!end || *end != '\0' || !std::isfinite(v)) return false;
        out.push_back(v);
    }
    return true;
}

std::string trim_ws(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    const size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

Vec3 mul_t(const Mat3& R, const Vec3& v) { return R.transposed() * v; }

Mat3 skew(const Vec3& w) {
    Mat3 S;
    S.m[0][1] = -w.z; S.m[0][2] = w.y;
    S.m[1][0] = w.z;  S.m[1][2] = -w.x;
    S.m[2][0] = -w.y; S.m[2][1] = w.x;
    return S;
}

void orthonormalize(Mat3& R) {
    Vec3 c0{R.m[0][0], R.m[1][0], R.m[2][0]}, c1{R.m[0][1], R.m[1][1], R.m[2][1]};
    c0 = c0.normalized();
    c1 = (c1 - c0 * c0.dot(c1)).normalized();
    const Vec3 c2 = cross(c0, c1);
    for (int r = 0; r < 3; ++r) {
        R.m[r][0] = c0[r];
        R.m[r][1] = c1[r];
        R.m[r][2] = c2[r];
    }
}

Mat3 diag(real a, real b, real c) {
    Mat3 m;
    m.m[0][0] = a;
    m.m[1][1] = b;
    m.m[2][2] = c;
    return m;
}

}  // namespace

bool set_vehicle_param(VehicleSpec& v, const std::string& key_in, const std::string& value, std::string* err) {
    const std::string key = trim_ws(key_in);
    std::vector<real> x;
    if (key == "name") { v.name = trim_ws(value); return true; }
    if (key == "propeller_curve") {  // INDEX max_rpm FILE
        std::istringstream in(value);
        long long idx = -1;
        real max_rpm = 0;
        std::string file;
        if (!(in >> idx >> max_rpm >> file) || idx < 0 || idx >= static_cast<long long>(v.thrusters.size())) {
            if (err) *err = "vehicle: 'propeller_curve' expects INDEX max_rpm FILE for an existing thruster";
            return false;
        }
        Thruster& t = v.thrusters[idx];
        if (!t.propeller.load(file, err)) return false;
        t.max_rpm = max_rpm;
        if (!(t.radius > 0)) {
            if (err) *err = "vehicle: propeller thruster " + std::to_string(idx) + " needs a radius (8th thruster value)";
            return false;
        }
        return true;
    }
    if (!parse_reals(value, x)) {
        if (err) *err = "vehicle: '" + key + "' expects numbers, got '" + value + "'";
        return false;
    }
    auto need = [&](size_t n) {
        if (x.size() == n) return true;
        if (err) *err = "vehicle: '" + key + "' expects " + std::to_string(n) + " values";
        return false;
    };
    if (key == "hull_mass") { if (!need(1)) return false; v.hull_mass = x[0]; }
    else if (key == "hull_cg") { if (!need(3)) return false; v.hull_cg = {x[0], x[1], x[2]}; }
    else if (key == "hull_inertia") { if (!need(3)) return false; v.hull_inertia = diag(x[0], x[1], x[2]); }
    else if (key == "volume") { if (!need(1)) return false; v.volume = x[0]; }
    else if (key == "cb") { if (!need(3)) return false; v.cb = {x[0], x[1], x[2]}; }
    else if (key == "trim_mass") { if (!need(1)) return false; v.trim_mass = x[0]; }
    else if (key == "trim_range") { if (!need(2)) return false; v.trim_min = x[0]; v.trim_max = x[1]; }
    else if (key == "trim_speed") { if (!need(1)) return false; v.trim_speed = x[0]; }
    else if (key == "added_mass") { if (!need(6)) return false; std::copy(x.begin(), x.end(), v.added_mass); }
    else if (key == "linear_damping") { if (!need(6)) return false; std::copy(x.begin(), x.end(), v.linear_damping); }
    else if (key == "quadratic_damping") { if (!need(6)) return false; std::copy(x.begin(), x.end(), v.quadratic_damping); }
    else if (key == "water_density") { if (!need(1)) return false; v.water_density = x[0]; }
    else if (key == "gravity") { if (!need(1)) return false; v.gravity = x[0]; }
    else if (key == "propeller") {  // INDEX max_rpm kt_a kt_b kq_a kq_b
        if (!need(6)) return false;
        const long long idx = static_cast<long long>(x[0]);
        if (idx < 0 || idx >= static_cast<long long>(v.thrusters.size())) {
            if (err) *err = "vehicle: 'propeller' refers to thruster " + std::to_string(idx) + ", which isn't defined yet";
            return false;
        }
        Thruster& t = v.thrusters[idx];
        t.max_rpm = x[1];
        t.propeller.kt[0] = x[2];
        t.propeller.kt[1] = x[3];
        t.propeller.kq[0] = x[4];
        t.propeller.kq[1] = x[5];
        if (!(t.radius > 0)) {
            if (err) *err = "vehicle: propeller thruster " + std::to_string(idx) + " needs a radius (8th thruster value)";
            return false;
        }
    } else if (key == "thruster") {
        if (x.size() != 8 && !need(7)) return false;
        Thruster t;
        t.position = {x[0], x[1], x[2]};
        t.direction = Vec3{x[3], x[4], x[5]}.normalized();
        t.max_thrust = x[6];
        if (x.size() == 8) t.radius = x[7];
        v.thrusters.push_back(t);
    } else {
        if (err) *err = "vehicle: unknown key '" + key + "'";
        return false;
    }
    return true;
}

bool load_vehicle_spec(const std::string& path, VehicleSpec& out, std::string* err) {
    std::ifstream f(path);
    if (!f) {
        if (err) *err = "cannot open vehicle file '" + path + "'";
        return false;
    }
    VehicleSpec v;
    std::string line;
    while (std::getline(f, line)) {
        line = trim_ws(line.substr(0, line.find('#')));
        if (line.empty()) continue;
        const size_t eq = line.find('=');
        if (eq == std::string::npos) {
            if (err) *err = "vehicle: expected 'key = value' in '" + line + "'";
            return false;
        }
        if (!set_vehicle_param(v, line.substr(0, eq), line.substr(eq + 1), err)) return false;
    }
    out = v;
    return true;
}

Vec3 vehicle_cg(const VehicleSpec& s, real trim) {
    const real m = s.hull_mass + s.trim_mass;
    return (s.hull_cg * s.hull_mass + Vec3{trim, 0, 0} * s.trim_mass) / m;
}

Mat3 vehicle_inertia_about_cg(const VehicleSpec& s, real trim) {
    // Parallel axis: hull about its CG + point mass, both moved to the total CG.
    const Vec3 c = vehicle_cg(s, trim);
    auto shift = [](real m, const Vec3& d) {
        Mat3 J = Mat3::identity() * (m * d.length_squared());
        return J + Mat3::outer(d, d) * (-m);
    };
    return s.hull_inertia + shift(s.hull_mass, s.hull_cg - c) + shift(s.trim_mass, Vec3{trim, 0, 0} - c);
}

Vec3 euler_from_rotation(const Mat3& R) {
    // Body x forward, y up, z starboard. Pitch = nose up about z, roll about x,
    // yaw (heading) about the world y axis. Forward axis f = R e_x, up axis u = R e_y.
    const Vec3 f{R.m[0][0], R.m[1][0], R.m[2][0]};
    const Vec3 u{R.m[0][1], R.m[1][1], R.m[2][1]};
    const real pitch = std::asin(std::clamp(f.y, real(-1), real(1)));
    const real yaw = std::atan2(-f.z, f.x);
    // Roll: angle of the up axis around f, relative to the "level" up vector.
    Vec3 level_up = Vec3{0, 1, 0} - f * f.y;
    level_up = level_up.normalized();
    const real roll = std::atan2(cross(level_up, u).dot(f), level_up.dot(u));
    return {roll, yaw, pitch};
}

// ---------------------------------------------------------------- NoisySensors

real NoisySensors::gauss() {
    // xorshift64* -> two uniforms -> Box-Muller (deterministic per seed).
    auto uni = [&]() {
        state_ ^= state_ >> 12;
        state_ ^= state_ << 25;
        state_ ^= state_ >> 27;
        return ((state_ * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
    };
    const real u1 = std::max(uni(), 1e-300), u2 = uni();
    return std::sqrt(-2 * std::log(u1)) * std::cos(2 * 3.14159265358979323846 * u2);
}

SensorReadings NoisySensors::read(const SensorReadings& s) {
    const real t = s.time;
    if (last_time_ < 0) {
        held_ = s;
        next_imu_ = next_depth_ = next_dvl_ = next_pos_ = t;
    } else {
        const real dt = std::max(t - last_time_, real(0));
        accel_bias_ += gauss3(n_.accel_bias_walk * std::sqrt(dt));
        gyro_bias_ += gauss3(n_.gyro_bias_walk * std::sqrt(dt));
    }
    last_time_ = t;
    held_.time = t;
    held_.trim_position = s.trim_position;  // the trim actuator reports its own position
    if (t >= next_imu_) {
        held_.specific_force = s.specific_force + accel_bias_ + gauss3(n_.accel_std);
        held_.angular_rate = s.angular_rate + gyro_bias_ + gauss3(n_.gyro_std);
        // Attitude error: a small random rotation about each axis.
        const Vec3 e = gauss3(n_.attitude_std);
        Mat3 dR = Mat3::identity();
        dR.m[0][1] = -e.z; dR.m[0][2] = e.y;
        dR.m[1][0] = e.z;  dR.m[1][2] = -e.x;
        dR.m[2][0] = -e.y; dR.m[2][1] = e.x;
        held_.orientation = dR * s.orientation;
        next_imu_ += 1 / n_.imu_rate;
        if (next_imu_ <= t) next_imu_ = t + 1 / n_.imu_rate;
    }
    if (t >= next_depth_) {
        real d = s.depth + gauss() * n_.depth_std;
        if (n_.depth_resolution > 0) d = std::round(d / n_.depth_resolution) * n_.depth_resolution;
        held_.depth = d;
        held_.pressure = s.depth != 0 ? s.pressure * d / s.depth : s.pressure;
        next_depth_ += 1 / n_.depth_rate;
        if (next_depth_ <= t) next_depth_ = t + 1 / n_.depth_rate;
    }
    if (t >= next_dvl_) {
        held_.velocity_body = s.velocity_body + gauss3(n_.velocity_std);
        next_dvl_ += 1 / n_.dvl_rate;
        if (next_dvl_ <= t) next_dvl_ = t + 1 / n_.dvl_rate;
    }
    if (t >= next_pos_) {
        held_.position = s.position + gauss3(n_.position_std);
        next_pos_ += 1 / n_.position_rate;
        if (next_pos_ <= t) next_pos_ = t + 1 / n_.position_rate;
    }
    return held_;
}

// ---------------------------------------------------------------- FossenVehicle

FossenVehicle::FossenVehicle(const VehicleSpec& s, real surface_y) : spec_(s), surface_y_(surface_y) {
    cmd_.thrust.assign(spec_.thrusters.size(), 0);
    trim = std::clamp(real(0), spec_.trim_min, spec_.trim_max);
    cmd_.trim_position = trim;
}

void FossenVehicle::derivatives(const Vec3&, const Mat3& Rm, const real* n, real* nd) const {
    const VehicleSpec& s = spec_;
    const real m = s.hull_mass + s.trim_mass;
    const Vec3 rg = vehicle_cg(s, trim);
    const Mat3 I = vehicle_inertia_about_cg(s, trim);
    const Vec3 v{n[0], n[1], n[2]}, w{n[3], n[4], n[5]};
    const Vec3 Av{s.added_mass[0], s.added_mass[1], s.added_mass[2]};
    const Vec3 Aw{s.added_mass[3], s.added_mass[4], s.added_mass[5]};
    const Vec3 Avv{Av.x * v.x, Av.y * v.y, Av.z * v.z}, Aww{Aw.x * w.x, Aw.y * w.y, Aw.z * w.z};

    // Forces and moments about the CG, body frame.
    Vec3 F{}, T{};
    // Restoring: weight at the CG (no moment), buoyancy at the CB.
    F += mul_t(Rm, Vec3{0, -m * s.gravity, 0});
    const Vec3 Fb = mul_t(Rm, Vec3{0, s.water_density * s.volume * s.gravity, 0});
    F += Fb;
    T += cross(s.cb - rg, Fb);
    // Thrusters. Propellers: open-water curve at the advance speed = the
    // velocity of the thruster point through the water along its axis (no
    // hull wake fraction modelled); their shaft torque reacts on the hull.
    for (size_t k = 0; k < s.thrusters.size(); ++k) {
        const Thruster& th = s.thrusters[k];
        if (th.rpm_driven()) {
            const real rpm = k < cmd_.rpm.size() ? std::clamp(cmd_.rpm[k], -th.max_rpm, th.max_rpm) : 0;
            const real va = (v + cross(w, th.position - rg)).dot(th.direction);
            const PropellerCurve::Point pt = th.propeller.evaluate(s.water_density, 2 * th.radius, rpm / 60, va);
            const Vec3 f = th.direction * pt.thrust;
            F += f;
            T += cross(th.position - rg, f) - th.direction * pt.torque;
            continue;
        }
        const real cmd = k < cmd_.thrust.size() ? cmd_.thrust[k] : 0;
        const Vec3 f = th.direction * std::clamp(cmd, -th.max_thrust, th.max_thrust);
        F += f;
        T += cross(th.position - rg, f);
    }
    // External disturbance (world).
    F += mul_t(Rm, external_force);
    T += mul_t(Rm, external_torque);
    // Damping: linear + quadratic, per DOF.
    for (int a = 0; a < 3; ++a) {
        F[a] -= s.linear_damping[a] * v[a] + s.quadratic_damping[a] * v[a] * std::fabs(v[a]);
        T[a] -= s.linear_damping[3 + a] * w[a] + s.quadratic_damping[3 + a] * w[a] * std::fabs(w[a]);
    }
    // Coriolis / centripetal: rigid body (about the CG) and added mass.
    F -= cross(w, v) * m + cross(w, Avv);
    T -= cross(w, I * w) + cross(v, Avv) + cross(w, Aww);
    // Mass matrix: (m + A_v) diagonal for translation, (I + diag A_w) for rotation.
    for (int a = 0; a < 3; ++a) nd[a] = F[a] / (m + Av[a]);
    Mat3 Iw = I;
    for (int a = 0; a < 3; ++a) Iw.m[a][a] += Aw[a];
    Mat3 Iinv;
    if (!Iw.inverse(&Iinv, 1e-300)) Iinv = Mat3::identity();
    const Vec3 wd = Iinv * T;
    nd[3] = wd.x;
    nd[4] = wd.y;
    nd[5] = wd.z;
}

void FossenVehicle::step(real dt) {
    // Trim weight slews toward its command; the total CG stays put in the world
    // (internal mass motion), so the hull reference point shifts the other way.
    const real target = std::clamp(cmd_.trim_position, spec_.trim_min, spec_.trim_max);
    const real old_cg_trim = trim;
    trim += std::clamp(target - trim, -spec_.trim_speed * dt, spec_.trim_speed * dt);
    (void)old_cg_trim;

    // RK4 on (cg position, R, nu). `position` holds the CG in the world.
    auto deriv = [&](const Vec3& p, const Mat3& Rm, const real* n, Vec3& pd, Mat3& Rd, real* nd) {
        derivatives(p, Rm, n, nd);
        pd = Rm * Vec3{n[0], n[1], n[2]};
        Rd = Rm * skew(Vec3{n[3], n[4], n[5]});
    };
    real n0[6];
    std::copy(nu, nu + 6, n0);
    Vec3 k1p, k2p, k3p, k4p;
    Mat3 k1R, k2R, k3R, k4R;
    real k1[6], k2[6], k3[6], k4[6], tmp[6];
    deriv(position, R, n0, k1p, k1R, k1);
    for (int a = 0; a < 6; ++a) tmp[a] = n0[a] + 0.5 * dt * k1[a];
    deriv(position + k1p * (0.5 * dt), R + k1R * (0.5 * dt), tmp, k2p, k2R, k2);
    for (int a = 0; a < 6; ++a) tmp[a] = n0[a] + 0.5 * dt * k2[a];
    deriv(position + k2p * (0.5 * dt), R + k2R * (0.5 * dt), tmp, k3p, k3R, k3);
    for (int a = 0; a < 6; ++a) tmp[a] = n0[a] + dt * k3[a];
    deriv(position + k3p * dt, R + k3R * dt, tmp, k4p, k4R, k4);
    position += (k1p + k2p * 2 + k3p * 2 + k4p) * (dt / 6);
    R = R + (k1R + k2R * 2 + k3R * 2 + k4R) * (dt / 6);
    orthonormalize(R);
    for (int a = 0; a < 6; ++a) {
        last_nu_dot_[a] = (k1[a] + 2 * k2[a] + 2 * k3[a] + k4[a]) / 6;
        nu[a] = n0[a] + dt * last_nu_dot_[a];
    }
    time += dt;
}

SensorReadings FossenVehicle::sense() const {
    SensorReadings s;
    s.time = time;
    const Vec3 v{nu[0], nu[1], nu[2]}, w{nu[3], nu[4], nu[5]};
    // Accelerometer at the CG: a_body = v_dot + w x v; specific force = a - g.
    const Vec3 a = Vec3{last_nu_dot_[0], last_nu_dot_[1], last_nu_dot_[2]} + cross(w, v);
    s.specific_force = a + mul_t(R, Vec3{0, spec_.gravity, 0});
    s.angular_rate = w;
    s.orientation = R;
    const Vec3 ref = position - R * vehicle_cg(spec_, trim);  // hull reference point
    s.position = ref;
    s.depth = surface_y_ - ref.y;
    s.pressure = spec_.water_density * spec_.gravity * std::max(s.depth, real(0));
    s.velocity_body = v;
    s.trim_position = trim;
    return s;
}

real thruster_rpm_for_thrust(const VehicleSpec& v, size_t k, real thrust, real advance_speed) {
    if (k >= v.thrusters.size() || !v.thrusters[k].rpm_driven()) return 0;
    const Thruster& t = v.thrusters[k];
    return t.propeller.rpm_for_thrust(v.water_density, 2 * t.radius, thrust, advance_speed, t.max_rpm);
}

// ---------------------------------------------------------------- SphVehicle

void add_vehicle_actuator_disks(const VehicleSpec& v, SimParams& p) {
    const BodySpec* hull = nullptr;
    for (const BodySpec& b : p.bodies)
        if (b.name == v.name) hull = &b;
    if (!hull) return;
    for (size_t k = 0; k < v.thrusters.size(); ++k) {
        const Thruster& t = v.thrusters[k];
        if (!(t.radius > 0)) continue;
        ThrusterSpec s;
        s.name = v.name + "_t" + std::to_string(k);
        s.center = hull->center + t.position;  // body frame = world axes at t = 0
        s.axis = t.direction;
        s.radius = t.radius;
        s.body = v.name;
        if (t.rpm_driven()) s.propeller_curve = t.propeller;  // rpm-driven disk
        p.thrusters.push_back(s);
    }
}

SphVehicle::SphVehicle(Solver& solver, const VehicleSpec& s, real surface_y)
    : solver_(solver), spec_(s), surface_y_(surface_y) {
    body_ = solver_.body_index(spec_.name);
    cmd_.thrust.assign(spec_.thrusters.size(), 0);
    trim_ = std::clamp(real(0), spec_.trim_min, spec_.trim_max);
    cmd_.trim_position = trim_;
    if (body_ >= 0) apply_mass_properties();
}

void SphVehicle::apply_mass_properties() {
    solver_.set_body_mass_properties(body_, spec_.hull_mass + spec_.trim_mass, vehicle_cg(spec_, trim_),
                                     vehicle_inertia_about_cg(spec_, trim_));
}

void SphVehicle::step(real dt) {
    if (body_ < 0) return;
    const real target = std::clamp(cmd_.trim_position, spec_.trim_min, spec_.trim_max);
    trim_ += std::clamp(target - trim_, -spec_.trim_speed * dt, spec_.trim_speed * dt);
    apply_mass_properties();
    // Thrusters as an external load on the body (world frame, torque about the CG).
    const Body& b = solver_.bodies()[body_];
    const Vec3 rg = vehicle_cg(spec_, trim_);
    Vec3 F{}, T{};
    for (size_t k = 0; k < spec_.thrusters.size(); ++k) {
        const Thruster& t = spec_.thrusters[k];
        const real cmd = k < cmd_.thrust.size() ? std::clamp(cmd_.thrust[k], -t.max_thrust, t.max_thrust) : 0;
        const real rpm = k < cmd_.rpm.size() ? std::clamp(cmd_.rpm[k], -t.max_rpm, t.max_rpm) : 0;
        const int disk = solver_.thruster_index(spec_.name + "_t" + std::to_string(k));
        if (disk >= 0) {  // actuator disk: pushes the water; the solver applies the reaction to the hull
            if (t.rpm_driven())
                solver_.set_thruster_rpm(disk, rpm);  // thrust from the curve at the inflow the disk sees
            else
                solver_.set_thruster(disk, cmd, 0);
            continue;
        }
        if (t.rpm_driven()) {  // no disk in the config: curve at the hull's own speed, applied to the hull
            const Vec3 r = b.R * (t.position - rg);
            const Vec3 d = b.R * t.direction;
            const real va = (b.v_com + cross(b.w, r)).dot(d);
            const PropellerCurve::Point pt = t.propeller.evaluate(spec_.water_density, 2 * t.radius, rpm / 60, va);
            F += d * pt.thrust;
            T += cross(r, d * pt.thrust) - d * pt.torque;
            continue;
        }
        const Vec3 f = b.R * (t.direction * cmd);
        F += f;
        T += cross(b.R * (t.position - rg), f);
    }
    solver_.set_body_load(body_, F, T);
    const Vec3 v0 = b.v_com;
    RealtimeDriver driver(solver_);
    driver.tick(dt);
    const Body& b1 = solver_.bodies()[body_];
    last_accel_ = dt > 0 ? (b1.v_com - v0) / dt : Vec3{};
}

SensorReadings SphVehicle::sense() const {
    SensorReadings s;
    if (body_ < 0) return s;
    const Body& b = solver_.bodies()[body_];
    s.time = solver_.time;
    s.specific_force = mul_t(b.R, last_accel_ + Vec3{0, spec_.gravity, 0});
    s.angular_rate = mul_t(b.R, b.w);
    s.orientation = b.R;
    s.position = b.x;
    s.depth = surface_y_ - b.x.y;
    s.pressure = spec_.water_density * spec_.gravity * std::max(s.depth, real(0));
    s.velocity_body = mul_t(b.R, b.v);
    s.trim_position = trim_;
    return s;
}

}  // namespace sph

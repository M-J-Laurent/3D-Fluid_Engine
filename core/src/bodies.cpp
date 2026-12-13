#include "sph/bodies.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>

namespace sph {

namespace {
constexpr real kPi = 3.14159265358979323846;
constexpr real PI_BODIES = kPi;

bool to_real(const std::string& s, real& v) {
    char* end = nullptr;
    v = std::strtod(s.c_str(), &end);
    return end && *end == '\0' && !s.empty() && std::isfinite(v);
}
bool to_vec(const std::string& s, Vec3& v) {
    std::string t = s;
    for (char& c : t)
        if (c == ',') c = ' ';
    std::istringstream in(t);
    std::string a, b, c;
    return (in >> a >> b >> c) && to_real(a, v.x) && to_real(b, v.y) && to_real(c, v.z);
}
std::string fmt(real v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.9g", v);
    return buf;
}
}  // namespace

const char* to_string(BodyShape s) {
    switch (s) {
        case BodyShape::SPHERE: return "sphere";
        case BodyShape::BOX: return "box";
        case BodyShape::CYLINDER: return "cylinder";
        case BodyShape::MESH: return "mesh";
    }
    return "?";
}
const char* to_string(BodyMotion m) {
    switch (m) {
        case BodyMotion::FIXED: return "FIXED";
        case BodyMotion::PRESCRIBED: return "PRESCRIBED";
        case BodyMotion::FREE: return "FREE";
    }
    return "?";
}

bool parse_body_spec(const std::string& text, BodySpec& out, std::string* err) {
    std::istringstream in(text);
    std::vector<std::string> tok;
    for (std::string w; in >> w;) tok.push_back(w);
    auto fail = [&](const std::string& why) {
        if (err) *err = "body: " + why + " in '" + text + "'";
        return false;
    };
    if (tok.size() < 2) return fail("expected 'NAME SHAPE ...'");
    BodySpec b;
    b.name = tok[0];
    const std::string shape = tok[1];
    size_t k = 2;
    auto num = [&](real& v) { return k < tok.size() && to_real(tok[k++], v); };
    if (!(num(b.center.x) && num(b.center.y) && num(b.center.z))) return fail("expected the centre cx cy cz");
    if (shape == "sphere") {
        b.shape = BodyShape::SPHERE;
        if (!num(b.radius) || !(b.radius > 0)) return fail("sphere expects a radius > 0");
    } else if (shape == "box") {
        b.shape = BodyShape::BOX;
        if (!(num(b.half.x) && num(b.half.y) && num(b.half.z)) || !(b.half.x > 0 && b.half.y > 0 && b.half.z > 0))
            return fail("box expects half extents hx hy hz > 0");
    } else if (shape == "cylinder") {
        b.shape = BodyShape::CYLINDER;
        if (!(num(b.radius) && num(b.half_length)) || !(b.radius > 0 && b.half_length > 0))
            return fail("cylinder expects radius and half_length > 0");
    } else if (shape == "mesh") {
        b.shape = BodyShape::MESH;
    } else {
        return fail("unknown shape '" + shape + "' (sphere, box, cylinder, mesh)");
    }
    for (; k < tok.size(); ++k) {
        const std::string& t = tok[k];
        const size_t eq = t.find('=');
        if (eq == std::string::npos) return fail("unexpected '" + t + "'");
        const std::string key = t.substr(0, eq), val = t.substr(eq + 1);
        if (key == "motion") {
            if (val == "FIXED") b.motion = BodyMotion::FIXED;
            else if (val == "PRESCRIBED") b.motion = BodyMotion::PRESCRIBED;
            else if (val == "FREE") b.motion = BodyMotion::FREE;
            else return fail("motion must be FIXED, PRESCRIBED or FREE");
        } else if (key == "angular_velocity") {
            if (!to_vec(val, b.angular_velocity)) return fail("angular_velocity expects wx,wy,wz");
        } else if (key == "velocity") {
            if (!to_vec(val, b.velocity)) return fail("velocity expects vx,vy,vz");
        } else if (key == "oscillation") {
            if (!to_vec(val, b.oscillation)) return fail("oscillation expects ax,ay,az (amplitude, m)");
        } else if (key == "period") {
            if (!to_real(val, b.oscillation_period) || !(b.oscillation_period > 0)) return fail("period expects a value > 0");
        } else if (key == "ramp") {
            if (!to_real(val, b.ramp_time) || b.ramp_time < 0) return fail("ramp expects a time >= 0");
        } else if (key == "density") {
            if (!to_real(val, b.density) || !(b.density > 0)) return fail("density expects a value > 0");
        } else if (key == "file") {
            b.mesh_file = val;
        } else if (key == "scale") {
            if (!to_real(val, b.mesh_scale) || !(b.mesh_scale > 0)) return fail("scale expects a value > 0");
        } else if (key == "ref_cd") {
            if (!to_real(val, b.ref_cd) || b.ref_cd < 0) return fail("ref_cd expects a value >= 0");
        } else if (key == "axis") {
            if (val == "x") b.axis = 0;
            else if (val == "y") b.axis = 1;
            else if (val == "z") b.axis = 2;
            else return fail("axis must be x, y or z");
        } else {
            return fail("unknown option '" + key + "'");
        }
    }
    if (b.shape == BodyShape::MESH) {
        if (b.mesh_file.empty()) return fail("mesh needs file=PATH");
        auto m = std::make_shared<TriangleMesh>();
        std::string e;
        if (!load_stl(b.mesh_file, b.mesh_scale, *m, &e)) return fail(e);
        b.mesh = m;
    }
    out = b;
    return true;
}

std::string format_body_spec(const BodySpec& b) {
    std::string s = b.name + " " + to_string(b.shape) + " " + fmt(b.center.x) + " " + fmt(b.center.y) + " " +
                    fmt(b.center.z);
    switch (b.shape) {
        case BodyShape::SPHERE: s += " " + fmt(b.radius); break;
        case BodyShape::BOX: s += " " + fmt(b.half.x) + " " + fmt(b.half.y) + " " + fmt(b.half.z); break;
        case BodyShape::CYLINDER:
            s += " " + fmt(b.radius) + " " + fmt(b.half_length) + " axis=" + std::string(1, "xyz"[b.axis]);
            break;
        case BodyShape::MESH: s += " file=" + b.mesh_file + " scale=" + fmt(b.mesh_scale); break;
    }
    s += std::string(" motion=") + to_string(b.motion);
    if (b.motion == BodyMotion::PRESCRIBED) {
        s += " velocity=" + fmt(b.velocity.x) + "," + fmt(b.velocity.y) + "," + fmt(b.velocity.z) +
             " ramp=" + fmt(b.ramp_time);
        if (b.oscillation.length() > 0)
            s += " oscillation=" + fmt(b.oscillation.x) + "," + fmt(b.oscillation.y) + "," + fmt(b.oscillation.z) +
                 " period=" + fmt(b.oscillation_period);
        if (b.angular_velocity.length() > 0)
            s += " angular_velocity=" + fmt(b.angular_velocity.x) + "," + fmt(b.angular_velocity.y) + "," +
                 fmt(b.angular_velocity.z);
    }
    if (b.motion == BodyMotion::FREE) s += " density=" + fmt(b.density);
    if (b.ref_cd > 0) s += " ref_cd=" + fmt(b.ref_cd);
    return s;
}

real body_depth(const BodySpec& b, const Vec3& p) {
    switch (b.shape) {
        case BodyShape::SPHERE: return b.radius - p.length();
        case BodyShape::BOX:
            return std::min({b.half.x - std::fabs(p.x), b.half.y - std::fabs(p.y), b.half.z - std::fabs(p.z)});
        case BodyShape::CYLINDER: {
            const real along = p[b.axis];
            const real radial = std::sqrt(std::max(real(0), p.length_squared() - along * along));
            return std::min(b.radius - radial, b.half_length - std::fabs(along));
        }
        case BodyShape::MESH: return b.mesh ? b.mesh->signed_depth(p + b.mesh->centroid) : -1;
    }
    return -1;
}

bool body_contains(const BodySpec& b, const Vec3& p) { return body_depth(b, p) > 0; }

real body_volume(const BodySpec& b) {
    switch (b.shape) {
        case BodyShape::SPHERE: return 4.0 / 3.0 * kPi * b.radius * b.radius * b.radius;
        case BodyShape::BOX: return 8 * b.half.x * b.half.y * b.half.z;
        case BodyShape::CYLINDER: return kPi * b.radius * b.radius * 2 * b.half_length;
        case BodyShape::MESH: return b.mesh ? b.mesh->volume : 0;
    }
    return 0;
}

real body_frontal_area(const BodySpec& b, const Vec3& direction) {
    const Vec3 d = direction.normalized();
    switch (b.shape) {
        case BodyShape::SPHERE: return kPi * b.radius * b.radius;
        case BodyShape::BOX:
            return 4 * (b.half.y * b.half.z * std::fabs(d.x) + b.half.x * b.half.z * std::fabs(d.y) +
                        b.half.x * b.half.y * std::fabs(d.z));
        case BodyShape::CYLINDER: {
            const real da = std::fabs(d[b.axis]);
            return kPi * b.radius * b.radius * da + 4 * b.radius * b.half_length * std::sqrt(std::max(real(0), 1 - da * da));
        }
        case BodyShape::MESH: return b.mesh ? b.mesh->projected_area(d) : 0;
    }
    return 0;
}

Mat3 body_unit_inertia(const BodySpec& b) {
    Mat3 I;
    switch (b.shape) {
        case BodyShape::SPHERE: {
            const real k = 0.4 * b.radius * b.radius;
            I.m[0][0] = I.m[1][1] = I.m[2][2] = k;
            break;
        }
        case BodyShape::BOX:
            I.m[0][0] = (b.half.y * b.half.y + b.half.z * b.half.z) / 3;
            I.m[1][1] = (b.half.x * b.half.x + b.half.z * b.half.z) / 3;
            I.m[2][2] = (b.half.x * b.half.x + b.half.y * b.half.y) / 3;
            break;
        case BodyShape::CYLINDER: {
            const real ia = 0.5 * b.radius * b.radius;
            const real ip = 0.25 * b.radius * b.radius + b.half_length * b.half_length / 3;
            for (int a = 0; a < 3; ++a) I.m[a][a] = a == b.axis ? ia : ip;
            break;
        }
        case BodyShape::MESH:
            if (b.mesh) I = b.mesh->unit_inertia;
            break;
    }
    return I;
}

Vec3 body_half_extent(const BodySpec& b) {
    switch (b.shape) {
        case BodyShape::SPHERE: return {b.radius, b.radius, b.radius};
        case BodyShape::BOX: return b.half;
        case BodyShape::CYLINDER: {
            Vec3 e{b.radius, b.radius, b.radius};
            e[b.axis] = b.half_length;
            return e;
        }
        case BodyShape::MESH: {
            if (!b.mesh) return {};
            Vec3 e;
            for (int a = 0; a < 3; ++a)
                e[a] = std::max(b.mesh->hi[a] - b.mesh->centroid[a], b.mesh->centroid[a] - b.mesh->lo[a]);
            return e;
        }
    }
    return {};
}

namespace {
// C1 ramp 0 -> 1 over ramp_time (smoothstep), and its time derivative.
real ramp_factor(const BodySpec& b, real t) {
    if (!(b.ramp_time > 0) || t >= b.ramp_time) return 1;
    const real u = std::max(real(0), t / b.ramp_time);
    return u * u * (3 - 2 * u);
}
real ramp_rate(const BodySpec& b, real t) {
    if (!(b.ramp_time > 0) || t >= b.ramp_time || t < 0) return 0;
    const real u = t / b.ramp_time;
    return 6 * u * (1 - u) / b.ramp_time;
}
}  // namespace

namespace {
real ramp_accel(const BodySpec& b, real t) {  // second derivative of the smoothstep ramp
    if (!(b.ramp_time > 0) || t >= b.ramp_time || t < 0) return 0;
    const real u = t / b.ramp_time;
    return 6 * (1 - 2 * u) / (b.ramp_time * b.ramp_time);
}
bool oscillates(const BodySpec& b) { return b.oscillation.length() > 0 && b.oscillation_period > 0; }
}  // namespace

// Oscillation: d(t) = A r(t) sin(w t), so v = A (r w cos + r' sin) and
// a = A (-r w^2 sin + 2 r' w cos + r'' sin), exact derivatives of the motion.
Vec3 prescribed_velocity(const BodySpec& b, real t) {
    if (b.motion != BodyMotion::PRESCRIBED) return {};
    Vec3 v = b.velocity * ramp_factor(b, t);
    if (oscillates(b)) {
        const real w = 2 * PI_BODIES / b.oscillation_period;
        v += b.oscillation * (ramp_factor(b, t) * w * std::cos(w * t) + ramp_rate(b, t) * std::sin(w * t));
    }
    return v;
}
Vec3 prescribed_acceleration(const BodySpec& b, real t) {
    if (b.motion != BodyMotion::PRESCRIBED) return {};
    Vec3 a = b.velocity * ramp_rate(b, t);
    if (oscillates(b)) {
        const real w = 2 * PI_BODIES / b.oscillation_period;
        a += b.oscillation * (-ramp_factor(b, t) * w * w * std::sin(w * t) + 2 * ramp_rate(b, t) * w * std::cos(w * t) +
                              ramp_accel(b, t) * std::sin(w * t));
    }
    return a;
}
Vec3 prescribed_angular_velocity(const BodySpec& b, real t) {
    return b.motion == BodyMotion::PRESCRIBED ? b.angular_velocity * ramp_factor(b, t) : Vec3{};
}
Vec3 prescribed_angular_acceleration(const BodySpec& b, real t) {
    return b.motion == BodyMotion::PRESCRIBED ? b.angular_velocity * ramp_rate(b, t) : Vec3{};
}

}  // namespace sph

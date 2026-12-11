#include "sph/thrusters.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <vector>

namespace sph {

namespace {
bool to_real(const std::string& s, real& v) {
    char* end = nullptr;
    v = std::strtod(s.c_str(), &end);
    return end && *end == '\0' && !s.empty() && std::isfinite(v);
}
std::string fmt(real v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.9g", v);
    return buf;
}
}  // namespace

bool parse_thruster_spec(const std::string& text, ThrusterSpec& out, std::string* err) {
    std::string t = text;
    std::istringstream in(t);
    std::vector<std::string> tok;
    for (std::string w; in >> w;) tok.push_back(w);
    auto fail = [&](const std::string& why) {
        if (err) *err = "thruster: " + why + " in '" + text + "'";
        return false;
    };
    if (tok.size() < 7) return fail("expected 'NAME cx cy cz ax ay az radius=R ...'");
    ThrusterSpec s;
    s.name = tok[0];
    real v[6];
    for (int k = 0; k < 6; ++k)
        if (!to_real(tok[1 + k], v[k])) return fail("expected numbers for the centre and the axis");
    s.center = {v[0], v[1], v[2]};
    const Vec3 a{v[3], v[4], v[5]};
    if (!(a.length() > 0)) return fail("the axis must be non-zero");
    s.axis = a.normalized();
    bool have_radius = false;
    for (size_t k = 7; k < tok.size(); ++k) {
        const size_t eq = tok[k].find('=');
        if (eq == std::string::npos) return fail("unexpected '" + tok[k] + "'");
        const std::string key = tok[k].substr(0, eq), val = tok[k].substr(eq + 1);
        if (key == "radius") {
            if (!to_real(val, s.radius) || !(s.radius > 0)) return fail("radius expects a value > 0");
            have_radius = true;
        } else if (key == "thrust") {
            if (!to_real(val, s.thrust)) return fail("thrust expects a number [N]");
        } else if (key == "torque") {
            if (!to_real(val, s.torque)) return fail("torque expects a number [N m]");
        } else if (key == "thickness") {
            if (!to_real(val, s.thickness) || s.thickness < 0) return fail("thickness expects a value >= 0");
        } else if (key == "body") {
            s.body = val;
        } else {
            return fail("unknown option '" + key + "'");
        }
    }
    if (!have_radius) return fail("radius=R is required");
    out = s;
    return true;
}

std::string format_thruster_spec(const ThrusterSpec& t) {
    std::string s = t.name + " " + fmt(t.center.x) + " " + fmt(t.center.y) + " " + fmt(t.center.z) + " " +
                    fmt(t.axis.x) + " " + fmt(t.axis.y) + " " + fmt(t.axis.z) + " radius=" + fmt(t.radius) +
                    " thrust=" + fmt(t.thrust);
    if (t.torque != 0) s += " torque=" + fmt(t.torque);
    if (t.thickness > 0) s += " thickness=" + fmt(t.thickness);
    if (!t.body.empty()) s += " body=" + t.body;
    return s;
}

}  // namespace sph

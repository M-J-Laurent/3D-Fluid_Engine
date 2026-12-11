#include "sph/thrusters.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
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
        } else if (key == "rpm") {
            if (!to_real(val, s.rpm)) return fail("rpm expects a number");
        } else if (key == "kt" || key == "kq") {
            const size_t c = val.find(',');
            real a = 0, b = 0;
            if (c == std::string::npos || !to_real(val.substr(0, c), a) || !to_real(val.substr(c + 1), b))
                return fail(key + " expects a,b (coefficient = a + b J)");
            real* dst = key == "kt" ? s.kt : s.kq;
            dst[0] = a;
            dst[1] = b;
        } else if (key == "curve") {
            s.curve_file = val;
            std::ifstream f(val);
            if (!f) return fail("cannot read curve file '" + val + "'");
            std::string line;
            while (std::getline(f, line)) {
                const size_t h = line.find('#');
                if (h != std::string::npos) line = line.substr(0, h);
                for (char& ch : line)
                    if (ch == ',') ch = ' ';
                std::istringstream ls(line);
                std::array<real, 3> row{};
                if (ls >> row[0] >> row[1] >> row[2]) s.curve.push_back(row);
            }
            if (s.curve.size() < 2) return fail("curve file '" + val + "' needs at least 2 lines 'J KT KQ'");
            std::sort(s.curve.begin(), s.curve.end(), [](const auto& a, const auto& b) { return a[0] < b[0]; });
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
    if (t.propeller()) {
        s += " rpm=" + fmt(t.rpm);
        if (!t.curve_file.empty())
            s += " curve=" + t.curve_file;
        else
            s += " kt=" + fmt(t.kt[0]) + "," + fmt(t.kt[1]) + " kq=" + fmt(t.kq[0]) + "," + fmt(t.kq[1]);
    }
    return s;
}

void ThrusterSpec::coefficients(real J, real* KT, real* KQ) const {
    if (curve.empty()) {
        *KT = kt[0] + kt[1] * J;
        *KQ = kq[0] + kq[1] * J;
        return;
    }
    if (J <= curve.front()[0]) { *KT = curve.front()[1]; *KQ = curve.front()[2]; return; }
    if (J >= curve.back()[0]) { *KT = curve.back()[1]; *KQ = curve.back()[2]; return; }
    size_t k = 1;
    while (curve[k][0] < J) ++k;
    const auto& a = curve[k - 1];
    const auto& b = curve[k];
    const real u = (J - a[0]) / (b[0] - a[0]);
    *KT = a[1] + u * (b[1] - a[1]);
    *KQ = a[2] + u * (b[2] - a[2]);
}

void ThrusterSpec::j_range(real* lo, real* hi) const {
    if (!curve.empty()) {
        *lo = std::max(real(0), curve.front()[0]);
        *hi = curve.back()[0];
        return;
    }
    *lo = 0;
    *hi = kt[1] < 0 ? -kt[0] / kt[1] : 2.0;  // zero-thrust advance ratio
}

}  // namespace sph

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
            real* dst = key == "kt" ? s.propeller_curve.kt : s.propeller_curve.kq;
            dst[0] = a;
            dst[1] = b;
        } else if (key == "curve") {
            std::string e;
            if (!s.propeller_curve.load(val, &e)) return fail(e);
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
        const PropellerCurve& c = t.propeller_curve;
        if (!c.file.empty())
            s += " curve=" + c.file;
        else
            s += " kt=" + fmt(c.kt[0]) + "," + fmt(c.kt[1]) + " kq=" + fmt(c.kq[0]) + "," + fmt(c.kq[1]);
    }
    return s;
}

bool PropellerCurve::load(const std::string& path, std::string* err) {
    std::ifstream f(path);
    if (!f) {
        if (err) *err = "cannot read propeller curve file '" + path + "'";
        return false;
    }
    table.clear();
    std::string line;
    while (std::getline(f, line)) {
        const size_t h = line.find('#');
        if (h != std::string::npos) line = line.substr(0, h);
        for (char& ch : line)
            if (ch == ',') ch = ' ';
        std::istringstream ls(line);
        std::array<real, 3> row{};
        if (ls >> row[0] >> row[1] >> row[2]) table.push_back(row);
    }
    if (table.size() < 2) {
        if (err) *err = "propeller curve file '" + path + "' needs at least 2 lines 'J KT KQ'";
        return false;
    }
    std::sort(table.begin(), table.end(), [](const auto& a, const auto& b) { return a[0] < b[0]; });
    file = path;
    return true;
}

void PropellerCurve::coefficients(real J, real* KT, real* KQ) const {
    if (table.empty()) {
        *KT = kt[0] + kt[1] * J;
        *KQ = kq[0] + kq[1] * J;
        return;
    }
    if (J <= table.front()[0]) { *KT = table.front()[1]; *KQ = table.front()[2]; return; }
    if (J >= table.back()[0]) { *KT = table.back()[1]; *KQ = table.back()[2]; return; }
    size_t k = 1;
    while (table[k][0] < J) ++k;
    const auto& a = table[k - 1];
    const auto& b = table[k];
    const real u = (J - a[0]) / (b[0] - a[0]);
    *KT = a[1] + u * (b[1] - a[1]);
    *KQ = a[2] + u * (b[2] - a[2]);
}

void PropellerCurve::j_range(real* lo, real* hi) const {
    if (!table.empty()) {
        *lo = std::max(real(0), table.front()[0]);
        *hi = table.back()[0];
        return;
    }
    *lo = 0;
    *hi = kt[1] < 0 ? -kt[0] / kt[1] : 2.0;  // zero-thrust advance ratio
}

PropellerCurve::Point PropellerCurve::evaluate(real rho, real D, real n, real Va) const {
    Point p;
    real lo = 0, hi = 0;
    j_range(&lo, &hi);
    p.J = std::fabs(n) > 0 ? std::clamp(Va / (std::fabs(n) * D), lo, hi) : 0;
    coefficients(p.J, &p.KT, &p.KQ);
    const real nn = n * std::fabs(n), D4 = D * D * D * D;
    p.thrust = rho * nn * D4 * p.KT;
    p.torque = rho * nn * D4 * D * p.KQ;
    return p;
}

real PropellerCurve::rpm_for_thrust(real rho, real D, real T, real Va, real max_rpm) const {
    if (T == 0 || !(max_rpm > 0)) return 0;
    const real target = std::fabs(T);
    auto thrust_at = [&](real n_abs) { return std::fabs(evaluate(rho, D, n_abs, Va).thrust); };
    real lo = 0, hi = max_rpm / 60;
    if (thrust_at(hi) <= target) return std::copysign(max_rpm, T);
    for (int k = 0; k < 60; ++k) {
        const real mid = 0.5 * (lo + hi);
        (thrust_at(mid) < target ? lo : hi) = mid;
    }
    return std::copysign(0.5 * (lo + hi) * 60, T);
}

}  // namespace sph

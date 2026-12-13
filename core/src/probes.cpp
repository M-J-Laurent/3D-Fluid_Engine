#include "sph/probes.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>

namespace sph {

const char* to_string(ProbeKind k) { return k == ProbeKind::POINT ? "point" : (k == ProbeKind::BOX ? "box" : "gauge"); }

const char* to_string(ProbeField f) {
    switch (f) {
        case ProbeField::DENSITY: return "density";
        case ProbeField::PRESSURE: return "pressure";
        case ProbeField::SPEED: return "speed";
        case ProbeField::ELEVATION: return "elevation";
    }
    return "?";
}

namespace {
bool parse_field(const std::string& s, ProbeField& f) {
    if (s == "density") { f = ProbeField::DENSITY; return true; }
    if (s == "pressure") { f = ProbeField::PRESSURE; return true; }
    if (s == "speed") { f = ProbeField::SPEED; return true; }
    if (s == "elevation") { f = ProbeField::ELEVATION; return true; }
    return false;
}
bool parse_num(const std::string& s, real& out) {
    try {
        size_t used = 0;
        out = std::stod(s, &used);
        return used == s.size();
    } catch (...) {
        return false;
    }
}
std::string num(real v) {
    char b[40];
    std::snprintf(b, sizeof b, "%.10g", v);
    return b;
}
}  // namespace

bool parse_probe_spec(const std::string& text, ProbeSpec& out, std::string* err) {
    std::string t = text;
    for (char& c : t)
        if (c == ',') c = ' ';
    std::istringstream in(t);
    std::vector<std::string> tok;
    for (std::string w; in >> w;) tok.push_back(w);
    auto fail = [&](const std::string& m) {
        if (err) *err = "probe '" + text + "': " + m;
        return false;
    };
    if (tok.size() < 2) return fail("expected 'name point x y z' or 'name box x0 y0 z0 x1 y1 z1'");
    ProbeSpec s;
    s.name = tok[0];
    size_t ncoords;
    if (tok[1] == "point") { s.kind = ProbeKind::POINT; ncoords = 3; }
    else if (tok[1] == "box") { s.kind = ProbeKind::BOX; ncoords = 6; }
    else if (tok[1] == "gauge") { s.kind = ProbeKind::GAUGE; ncoords = 2; }
    else return fail("kind must be 'point', 'box' or 'gauge'");
    if (tok.size() < 2 + ncoords) return fail("missing coordinates");
    real c[6];
    for (size_t i = 0; i < ncoords; ++i)
        if (!parse_num(tok[2 + i], c[i])) return fail("bad coordinate '" + tok[2 + i] + "'");
    if (s.kind == ProbeKind::POINT) {
        s.position = {c[0], c[1], c[2]};
    } else if (s.kind == ProbeKind::GAUGE) {
        s.position = {c[0], 0, c[1]};
        s.reference_field = ProbeField::ELEVATION;
    } else {
        s.box_min = {std::min(c[0], c[3]), std::min(c[1], c[4]), std::min(c[2], c[5])};
        s.box_max = {std::max(c[0], c[3]), std::max(c[1], c[4]), std::max(c[2], c[5])};
        s.position = (s.box_min + s.box_max) * 0.5;
    }
    for (size_t i = 2 + ncoords; i < tok.size(); ++i) {
        const std::string& w = tok[i];
        const size_t eq = w.find('=');
        if (eq == std::string::npos) return fail("unexpected '" + w + "'");
        const std::string k = w.substr(0, eq), v = w.substr(eq + 1);
        real x;
        if (k == "rate") {
            if (!parse_num(v, x)) return fail("bad rate");
            s.sample_rate_hz = x;
        } else if (k == "start") {
            if (!parse_num(v, x)) return fail("bad start");
            s.stats_start_time = x;
        } else if (k == "ref" && v == "hydrostatic") {
            s.reference = ProbeReference::HYDROSTATIC;
            s.reference_field = ProbeField::PRESSURE;
        } else if (k.rfind("ref_", 0) == 0) {
            if (!parse_field(k.substr(4), s.reference_field)) return fail("unknown field in '" + k + "'");
            if (!parse_num(v, x)) return fail("bad reference value");
            s.reference = ProbeReference::CONSTANT;
            s.reference_value = x;
        } else {
            return fail("unknown option '" + k + "'");
        }
    }
    out = s;
    return true;
}

std::string format_probe_spec(const ProbeSpec& s) {
    std::string o = s.name + " " + to_string(s.kind) + " ";
    if (s.kind == ProbeKind::POINT) {
        o += num(s.position.x) + " " + num(s.position.y) + " " + num(s.position.z);
    } else if (s.kind == ProbeKind::GAUGE) {
        o += num(s.position.x) + " " + num(s.position.z);
    } else {
        o += num(s.box_min.x) + " " + num(s.box_min.y) + " " + num(s.box_min.z) + " " + num(s.box_max.x) + " " +
             num(s.box_max.y) + " " + num(s.box_max.z);
    }
    o += " rate=" + num(s.sample_rate_hz);
    if (s.stats_start_time > 0) o += " start=" + num(s.stats_start_time);
    if (s.reference == ProbeReference::HYDROSTATIC) o += " ref=hydrostatic";
    if (s.reference == ProbeReference::CONSTANT)
        o += std::string(" ref_") + to_string(s.reference_field) + "=" + num(s.reference_value);
    return o;
}

void RunningStat::add(real x) {
    ++n;
    const real d = x - mean;
    mean += d / n;
    m2 += d * (x - mean);
    if (x < min) min = x;
    if (x > max) max = x;
}
real RunningStat::stddev() const { return std::sqrt(variance()); }
real RunningStat::std_error() const { return n > 1 ? stddev() / std::sqrt(static_cast<real>(n)) : 0; }

real ProbeSample::field(ProbeField f) const {
    switch (f) {
        case ProbeField::DENSITY: return density;
        case ProbeField::PRESSURE: return pressure;
        case ProbeField::SPEED: return velocity.length();
        case ProbeField::ELEVATION: return elevation;
    }
    return 0;
}

void Probe::record(const ProbeSample& s) {
    last = s;
    has_sample = true;
    if (keep_history) history.push_back(s);
    if (s.time + 1e-12 < spec.stats_start_time) return;
    density.add(s.density);
    pressure.add(s.pressure);
    speed.add(s.velocity.length());
    coverage.add(s.coverage);
    if (spec.kind == ProbeKind::GAUGE) elevation.add(s.elevation);
    if (s.has_reference) error.add(s.field(spec.reference_field) - s.reference);
}

void Probe::reset_stats() {
    density = pressure = speed = coverage = elevation = error = RunningStat{};
    history.clear();
}

bool ProbeSet::add(const ProbeSpec& spec) {
    if (spec.name.empty() || index_.count(spec.name)) return false;
    Probe p;
    p.spec = spec;
    probes_.push_back(p);
    index_[spec.name] = probes_.size() - 1;
    return true;
}

bool ProbeSet::remove(const std::string& name) {
    auto it = index_.find(name);
    if (it == index_.end()) return false;
    probes_.erase(probes_.begin() + static_cast<long>(it->second));
    reindex();
    return true;
}

Probe* ProbeSet::find(const std::string& name) {
    auto it = index_.find(name);
    return it == index_.end() ? nullptr : &probes_[it->second];
}
const Probe* ProbeSet::find(const std::string& name) const {
    auto it = index_.find(name);
    return it == index_.end() ? nullptr : &probes_[it->second];
}

void ProbeSet::reindex() {
    index_.clear();
    for (size_t i = 0; i < probes_.size(); ++i) index_[probes_[i].spec.name] = i;
}

}  // namespace sph

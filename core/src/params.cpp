#include "sph/params.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>

namespace sph {

namespace {

std::string trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

bool parse_real(const std::string& s, real& out) {
    std::string t = trim(s);
    if (t.empty()) return false;
    try {
        size_t used = 0;
        out = std::stod(t, &used);
        return used == t.size();
    } catch (...) {
        return false;
    }
}

bool parse_int(const std::string& s, long long& out) {
    std::string t = trim(s);
    if (t.empty()) return false;
    try {
        size_t used = 0;
        out = std::stoll(t, &used);
        return used == t.size();
    } catch (...) {
        return false;
    }
}

bool parse_bool(const std::string& s, bool& out) {
    std::string t = trim(s);
    std::transform(t.begin(), t.end(), t.begin(), [](unsigned char c) { return std::tolower(c); });
    if (t == "true" || t == "1" || t == "yes" || t == "on") { out = true; return true; }
    if (t == "false" || t == "0" || t == "no" || t == "off") { out = false; return true; }
    return false;
}

bool parse_profile(const std::string& text, std::vector<std::pair<real, real>>& out);

// Accepts "x, y, z", "(x, y, z)" or "Vector3(x, y, z)".
bool parse_vec3(const std::string& s, Vec3& out) {
    std::string t = trim(s);
    if (t.rfind("Vector3", 0) == 0) t = t.substr(7);
    if (!t.empty() && t.front() == '(' && t.back() == ')') t = t.substr(1, t.size() - 2);
    std::stringstream ss(t);
    std::string part;
    real v[3];
    int n = 0;
    while (std::getline(ss, part, ',')) {
        if (n >= 3 || !parse_real(part, v[n])) return false;
        ++n;
    }
    if (n != 3) return false;
    out = {v[0], v[1], v[2]};
    return true;
}

using Setter = std::function<bool(SimParams&, const std::string&)>;

template <typename T>
Setter real_field(T SimParams::*f) {
    return [f](SimParams& p, const std::string& v) { return parse_real(v, p.*f); };
}
template <typename T>
Setter int_field(T SimParams::*f) {
    return [f](SimParams& p, const std::string& v) {
        long long x;
        if (!parse_int(v, x)) return false;
        p.*f = static_cast<T>(x);
        return true;
    };
}
// An accuracy knob: "auto" = derived from the dial, a number = manual.
Setter auto_real_field(real SimParams::*f, bool AutoKnobs::*flag) {
    return [f, flag](SimParams& p, const std::string& v) {
        if (trim(v) == "auto") {
            p.auto_knobs.*flag = true;
            return true;
        }
        if (!parse_real(v, p.*f)) return false;
        p.auto_knobs.*flag = false;
        return true;
    };
}
Setter model_field(real ErrorModelParams::*f) {
    return [f](SimParams& p, const std::string& v) { return parse_real(v, p.error_model.*f); };
}
Setter vec_field(Vec3 SimParams::*f) {
    return [f](SimParams& p, const std::string& v) { return parse_vec3(v, p.*f); };
}
Setter bool_field(bool SimParams::*f) {
    return [f](SimParams& p, const std::string& v) { return parse_bool(v, p.*f); };
}

const std::map<std::string, Setter>& setters() {
    static const std::map<std::string, Setter> table = {
        {"order_of_inacuracy", real_field(&SimParams::order_of_inacuracy)},
        {"smoothing_rad_mult", real_field(&SimParams::smoothing_rad_mult)},
        {"boundary_dim", vec_field(&SimParams::boundary_dim)},
        {"boundary_pos", vec_field(&SimParams::boundary_pos)},
        {"fluid_dim", vec_field(&SimParams::fluid_dim)},
        {"fluid_pos", vec_field(&SimParams::fluid_pos)},
        {"target_density", real_field(&SimParams::target_density)},
        {"dynamic_viscosity", real_field(&SimParams::dynamic_viscosity)},
        {"speed_of_sound", auto_real_field(&SimParams::speed_of_sound, &AutoKnobs::speed_of_sound)},
        {"tait_gamma", real_field(&SimParams::tait_gamma)},
        {"artificial_viscosity",
         auto_real_field(&SimParams::artificial_viscosity, &AutoKnobs::artificial_viscosity)},
        {"delta_sph", auto_real_field(&SimParams::delta_sph, &AutoKnobs::delta_sph)},
        {"surface_tension", auto_real_field(&SimParams::surface_tension, &AutoKnobs::surface_tension)},
        {"contact_angle", real_field(&SimParams::contact_angle)},
        {"vorticity_confinement", real_field(&SimParams::vorticity_confinement)},
        {"particle_shifting", auto_real_field(&SimParams::particle_shifting, &AutoKnobs::particle_shifting)},
        {"kernel_correction",
         [](SimParams& p, const std::string& v) {
             if (trim(v) == "auto") { p.auto_knobs.kernel_correction = true; return true; }
             if (!parse_bool(v, p.kernel_correction)) return false;
             p.auto_knobs.kernel_correction = false;
             return true;
         }},
        {"density_mode",
         [](SimParams& p, const std::string& v) {
             const std::string t = trim(v);
             if (t == "auto") { p.auto_knobs.density_mode = true; return true; }
             if (t == "SUMMATION") { p.density_mode = DensityMode::SUMMATION; p.auto_knobs.density_mode = false; return true; }
             if (t == "CONTINUITY") { p.density_mode = DensityMode::CONTINUITY; p.auto_knobs.density_mode = false; return true; }
             return false;
         }},
        {"water",
         [](SimParams& p, const std::string& v) {
             const std::string t = trim(v);
             if (t == "CUSTOM") { p.water = WaterPreset::CUSTOM; return true; }
             if (t == "FRESH") { p.water = WaterPreset::FRESH; return true; }
             if (t == "SEA") { p.water = WaterPreset::SEA; return true; }
             return false;
         }},
        {"water_temperature", real_field(&SimParams::water_temperature)},
        {"density_profile",
         [](SimParams& p, const std::string& v) { return parse_profile(v, p.density_profile); }},
        {"temperature_profile",
         [](SimParams& p, const std::string& v) { return parse_profile(v, p.temperature_profile); }},
        {"salinity", real_field(&SimParams::salinity)},
        {"wall_pressure",
         [](SimParams& p, const std::string& v) {
             const std::string t = trim(v);
             if (t == "MIRROR") { p.wall_pressure = WallPressureMode::MIRROR; return true; }
             if (t == "ADAMI") { p.wall_pressure = WallPressureMode::ADAMI; return true; }
             return false;
         }},
        {"shifting_speed",
         [](SimParams& p, const std::string& v) {
             const std::string t = trim(v);
             if (t == "GLOBAL") { p.shifting_speed = ShiftingSpeed::GLOBAL; return true; }
             if (t == "LOCAL") { p.shifting_speed = ShiftingSpeed::LOCAL; return true; }
             return false;
         }},
        {"interface_pressure",
         [](SimParams& p, const std::string& v) {
             const std::string t = trim(v);
             if (t == "SYMMETRIC") { p.interface_pressure = InterfacePressure::SYMMETRIC; return true; }
             if (t == "CONSISTENT") { p.interface_pressure = InterfacePressure::CONSISTENT; return true; }
             return false;
         }},
        {"adaptive_search",
         [](SimParams& p, const std::string& v) {
             const std::string t = trim(v);
             if (t == "LEVELED") { p.adaptive_search = AdaptiveSearch::LEVELED; return true; }
             if (t == "BASE_GRID") { p.adaptive_search = AdaptiveSearch::BASE_GRID; return true; }
             return false;
         }},
        {"integrator",
         [](SimParams& p, const std::string& v) {
             const std::string t = trim(v);
             if (t == "auto") { p.auto_knobs.integrator = true; return true; }
             Integrator it;
             if (t == "SYMPLECTIC_EULER") it = Integrator::SYMPLECTIC_EULER;
             else if (t == "VERLET") it = Integrator::VERLET;
             else if (t == "RK4") it = Integrator::RK4;
             else return false;
             p.integrator = it;
             p.auto_knobs.integrator = false;
             return true;
         }},
        {"balance_mode",
         [](SimParams& p, const std::string& v) {
             const std::string t = trim(v);
             if (t == "DIAL") p.balance_mode = BalanceMode::DIAL;
             else if (t == "TARGET_ERROR") p.balance_mode = BalanceMode::TARGET_ERROR;
             else if (t == "TARGET_FPS") p.balance_mode = BalanceMode::TARGET_FPS;
             else if (t == "TARGET_COMPUTE") p.balance_mode = BalanceMode::TARGET_COMPUTE;
             else return false;
             return true;
         }},
        {"target_error", real_field(&SimParams::target_error)},
        {"target_fps", real_field(&SimParams::target_fps)},
        {"target_compute_time", real_field(&SimParams::target_compute_time)},
        {"sim_duration", real_field(&SimParams::sim_duration)},
        {"seconds_per_particle_eval", real_field(&SimParams::seconds_per_particle_eval)},
        {"seconds_per_evaluation_fixed", real_field(&SimParams::seconds_per_evaluation_fixed)},
        {"calibrate_time_error", bool_field(&SimParams::calibrate_time_error)},
        {"time_calibration_horizon", real_field(&SimParams::time_calibration_horizon)},
        {"max_refine_level", int_field(&SimParams::max_refine_level)},
        {"max_particles", int_field(&SimParams::max_particles)},
        {"refine_blend_width", real_field(&SimParams::refine_blend_width)},
        {"multirate", bool_field(&SimParams::multirate)},
        {"split_h_factor", real_field(&SimParams::split_h_factor)},
        {"body_stats_start", real_field(&SimParams::body_stats_start)},
        {"refine_activity", real_field(&SimParams::refine_activity)},
        {"coarsen_activity", real_field(&SimParams::coarsen_activity)},
        {"balance_fraction", real_field(&SimParams::balance_fraction)},
        {"characteristic_speed", real_field(&SimParams::characteristic_speed)},
        {"interactive", bool_field(&SimParams::interactive)},
        {"wall_repulsion", bool_field(&SimParams::wall_repulsion)},
        {"body_repulsion", bool_field(&SimParams::body_repulsion)},
        {"contact_friction", real_field(&SimParams::contact_friction)},
        {"periodic_x", bool_field(&SimParams::periodic_x)},
        {"periodic_z", bool_field(&SimParams::periodic_z)},
        {"periodic_y", bool_field(&SimParams::periodic_y)},
        {"body_force", vec_field(&SimParams::body_force)},
        {"volume_anchor", auto_real_field(&SimParams::volume_anchor, &AutoKnobs::volume_anchor)},
        {"error_spatial_coeff", model_field(&ErrorModelParams::spatial_coeff)},
        {"error_spatial_order", model_field(&ErrorModelParams::spatial_order)},
        {"error_time_coeff_SYMPLECTIC_EULER", [](SimParams& p, const std::string& v) { return parse_real(v, p.error_model.time[0].coeff); }},
        {"error_time_order_SYMPLECTIC_EULER", [](SimParams& p, const std::string& v) { return parse_real(v, p.error_model.time[0].order); }},
        {"error_time_coeff_VERLET", [](SimParams& p, const std::string& v) { return parse_real(v, p.error_model.time[1].coeff); }},
        {"error_time_order_VERLET", [](SimParams& p, const std::string& v) { return parse_real(v, p.error_model.time[1].order); }},
        {"error_time_coeff_RK4", [](SimParams& p, const std::string& v) { return parse_real(v, p.error_model.time[2].coeff); }},
        {"error_time_order_RK4", [](SimParams& p, const std::string& v) { return parse_real(v, p.error_model.time[2].order); }},
        {"error_time_calibrated",
         [](SimParams& p, const std::string& v) { return parse_bool(v, p.error_model.time_calibrated); }},
        {"dampMultiplier", real_field(&SimParams::dampMultiplier)},
        {"xsph_epsilon", real_field(&SimParams::xsph_epsilon)},
        {"gravConstant", real_field(&SimParams::gravConstant)},
        {"physics_hz", int_field(&SimParams::physics_hz)},
        {"substep_mode",
         [](SimParams& p, const std::string& v) {
             std::string t = trim(v);
             if (t == "PERFORMANCE") { p.substep_mode = SubstepMode::PERFORMANCE; return true; }
             if (t == "QUALITY") { p.substep_mode = SubstepMode::QUALITY; return true; }
             return false;
         }},
        {"velocity_limit", real_field(&SimParams::velocity_limit)},
        {"cfl_safety", auto_real_field(&SimParams::cfl_safety, &AutoKnobs::cfl_safety)},
        {"max_substeps", int_field(&SimParams::max_substeps)},
        {"min_fps", real_field(&SimParams::min_fps)},
        {"quality_budget_fraction", real_field(&SimParams::quality_budget_fraction)},
        {"interact_force", real_field(&SimParams::interact_force)},
        {"interact_radius_mult", real_field(&SimParams::interact_radius_mult)},
        {"seed", int_field(&SimParams::seed)},
        {"debug", bool_field(&SimParams::debug)},
    };
    return table;
}

// "y1 v1 y2 v2 ..." (commas allowed): pairs sorted by y; empty clears.
bool parse_profile(const std::string& text, std::vector<std::pair<real, real>>& out) {
    std::string t = text;
    for (char& c : t)
        if (c == ',' || c == ';') c = ' ';
    std::istringstream in(t);
    std::vector<real> x;
    for (std::string w; in >> w;) {
        char* end = nullptr;
        const real v = std::strtod(w.c_str(), &end);
        if (!end || *end != '\0' || !std::isfinite(v)) return false;
        x.push_back(v);
    }
    if (x.size() % 2 != 0) return false;
    out.clear();
    for (size_t k = 0; k < x.size(); k += 2) out.emplace_back(x[k], x[k + 1]);
    std::sort(out.begin(), out.end());
    return true;
}

std::string fmt_real(real v) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}

}  // namespace

const char* to_string(Integrator it) {
    switch (it) {
        case Integrator::SYMPLECTIC_EULER: return "SYMPLECTIC_EULER";
        case Integrator::VERLET: return "VERLET";
        case Integrator::RK4: return "RK4";
    }
    return "?";
}
int integrator_order(Integrator it) {
    return it == Integrator::RK4 ? 4 : it == Integrator::VERLET ? 2 : 1;
}
int integrator_evaluations(Integrator it) { return integrator_order(it); }  // 1, 2, 4

const char* to_string(BalanceMode m) {
    switch (m) {
        case BalanceMode::DIAL: return "DIAL";
        case BalanceMode::TARGET_ERROR: return "TARGET_ERROR";
        case BalanceMode::TARGET_FPS: return "TARGET_FPS";
        case BalanceMode::TARGET_COMPUTE: return "TARGET_COMPUTE";
    }
    return "?";
}

bool set_param(SimParams& p, const std::string& key, const std::string& value, std::string* err) {
    if (trim(key) == "probe") {  // repeatable: each line adds one probe
        ProbeSpec spec;
        if (!parse_probe_spec(trim(value), spec, err)) return false;
        for (const auto& existing : p.probes)
            if (existing.name == spec.name) {
                if (err) *err = "duplicate probe name '" + spec.name + "'";
                return false;
            }
        p.probes.push_back(spec);
        return true;
    }
    if (trim(key) == "body") {  // repeatable: each line adds one solid body
        BodySpec spec;
        if (!parse_body_spec(trim(value), spec, err)) return false;
        for (const auto& existing : p.bodies)
            if (existing.name == spec.name) {
                if (err) *err = "duplicate body name '" + spec.name + "'";
                return false;
            }
        p.bodies.push_back(spec);
        return true;
    }
    if (trim(key) == "sponge") {  // repeatable: "x0 y0 z0 x1 y1 z1 [strength=S] [direction=+x]"
        std::string t = value;
        for (char& ch : t)
            if (ch == ',') ch = ' ';
        std::istringstream in(t);
        std::vector<std::string> tok;
        for (std::string w; in >> w;) tok.push_back(w);
        SimParams::SpongeSpec sp;
        real c[6];
        if (tok.size() < 6) { if (err) *err = "sponge: expected x0 y0 z0 x1 y1 z1"; return false; }
        for (int k = 0; k < 6; ++k)
            if (!parse_real(tok[k], c[k])) { if (err) *err = "sponge: bad coordinate '" + tok[k] + "'"; return false; }
        sp.lo = {std::min(c[0], c[3]), std::min(c[1], c[4]), std::min(c[2], c[5])};
        sp.hi = {std::max(c[0], c[3]), std::max(c[1], c[4]), std::max(c[2], c[5])};
        for (size_t k = 6; k < tok.size(); ++k) {
            const size_t eq = tok[k].find('=');
            const std::string kk = eq == std::string::npos ? tok[k] : tok[k].substr(0, eq);
            const std::string vv = eq == std::string::npos ? "" : tok[k].substr(eq + 1);
            if (kk == "strength") {
                if (!parse_real(vv, sp.strength) || sp.strength < 0) { if (err) *err = "sponge: strength >= 0"; return false; }
            } else if (kk == "direction" && vv.size() == 2 && (vv[0] == '+' || vv[0] == '-') &&
                       (vv[1] == 'x' || vv[1] == 'y' || vv[1] == 'z')) {
                sp.sign = vv[0] == '+' ? 1 : -1;
                sp.axis = vv[1] - 'x';
            } else {
                if (err) *err = "sponge: unknown option '" + tok[k] + "'";
                return false;
            }
        }
        p.sponges.push_back(sp);
        return true;
    }
    if (trim(key) == "thruster") {  // repeatable: each line adds one actuator disk
        ThrusterSpec spec;
        if (!parse_thruster_spec(trim(value), spec, err)) return false;
        for (const auto& existing : p.thrusters)
            if (existing.name == spec.name) {
                if (err) *err = "duplicate thruster name '" + spec.name + "'";
                return false;
            }
        p.thrusters.push_back(spec);
        return true;
    }
    if (trim(key) == "refine") {  // repeatable: "x0 y0 z0 x1 y1 z1 level=N"
        std::string t = value;
        for (char& ch : t)
            if (ch == ',') ch = ' ';
        std::istringstream in(t);
        std::vector<std::string> tok;
        for (std::string w; in >> w;) tok.push_back(w);
        RefinementRegion r;
        real c[6];
        bool ok = tok.size() >= 6;
        for (int k = 0; ok && k < 6; ++k) ok = parse_real(tok[k], c[k]);
        for (size_t k = 6; ok && k < tok.size(); ++k) {
            long long lv;
            ok = tok[k].rfind("level=", 0) == 0 && parse_int(tok[k].substr(6), lv) && lv >= 1 && lv <= kMaxRefineLevel;
            if (ok) r.level = static_cast<int>(lv);
        }
        if (!ok) {
            if (err) *err = "refine expects 'x0 y0 z0 x1 y1 z1 [level=1..3]', got '" + trim(value) + "'";
            return false;
        }
        r.lo = {std::min(c[0], c[3]), std::min(c[1], c[4]), std::min(c[2], c[5])};
        r.hi = {std::max(c[0], c[3]), std::max(c[1], c[4]), std::max(c[2], c[5])};
        p.refine_regions.push_back(r);
        p.max_refine_level = std::max(p.max_refine_level, r.level);
        return true;
    }
    const auto& table = setters();
    auto it = table.find(trim(key));
    if (it == table.end()) {
        if (err) *err = "unknown parameter '" + trim(key) + "'";
        return false;
    }
    if (!it->second(p, value)) {
        if (err) *err = "bad value for '" + trim(key) + "': '" + trim(value) + "'";
        return false;
    }
    return true;
}

bool load_params_file(SimParams& p, const std::string& path, std::string* err) {
    std::ifstream in(path);
    if (!in) {
        if (err) *err = "cannot open config '" + path + "'";
        return false;
    }
    std::string line;
    int lineno = 0;
    while (std::getline(in, line)) {
        ++lineno;
        size_t hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        line = trim(line);
        if (line.empty()) continue;
        size_t eq = line.find('=');
        if (eq == std::string::npos) {
            if (err) *err = path + ":" + std::to_string(lineno) + ": expected 'key = value'";
            return false;
        }
        std::string e;
        if (!set_param(p, line.substr(0, eq), line.substr(eq + 1), &e)) {
            if (err) *err = path + ":" + std::to_string(lineno) + ": " + e;
            return false;
        }
    }
    return true;
}

std::string dump_params(const SimParams& p) {
    std::ostringstream o;
    auto vec = [](const Vec3& v) { return fmt_real(v.x) + ", " + fmt_real(v.y) + ", " + fmt_real(v.z); };
    auto knob = [](bool is_auto, real v) { return is_auto ? std::string("auto") : fmt_real(v); };
    o << "order_of_inacuracy = " << fmt_real(p.order_of_inacuracy) << "\n"
      << "smoothing_rad_mult = " << fmt_real(p.smoothing_rad_mult) << "\n"
      << "boundary_dim = " << vec(p.boundary_dim) << "\n"
      << "boundary_pos = " << vec(p.boundary_pos) << "\n"
      << "fluid_dim = " << vec(p.fluid_dim) << "\n"
      << "fluid_pos = " << vec(p.fluid_pos) << "\n"
      << "target_density = " << fmt_real(p.target_density) << "\n"
      << "dynamic_viscosity = " << fmt_real(p.dynamic_viscosity) << "\n"
      << "water = " << to_string(p.water) << "\n"
      << "water_temperature = " << fmt_real(p.water_temperature) << "\n"
      << "salinity = " << fmt_real(p.salinity) << "\n"
      << "density_profile =" << [&] {
             std::string s;
             for (const auto& [y, v] : p.density_profile) s += " " + fmt_real(y) + " " + fmt_real(v);
             return s;
         }() << "\n"
      << "temperature_profile =" << [&] {
             std::string s;
             for (const auto& [y, v] : p.temperature_profile) s += " " + fmt_real(y) + " " + fmt_real(v);
             return s;
         }() << "\n"
      << "speed_of_sound = " << knob(p.auto_knobs.speed_of_sound, p.speed_of_sound) << "\n"
      << "tait_gamma = " << fmt_real(p.tait_gamma) << "\n"
      << "artificial_viscosity = " << knob(p.auto_knobs.artificial_viscosity, p.artificial_viscosity) << "\n"
      << "density_mode = "
      << (p.auto_knobs.density_mode ? "auto" : p.density_mode == DensityMode::CONTINUITY ? "CONTINUITY" : "SUMMATION")
      << "\n"
      << "delta_sph = " << knob(p.auto_knobs.delta_sph, p.delta_sph) << "\n"
      << "wall_pressure = " << (p.wall_pressure == WallPressureMode::ADAMI ? "ADAMI" : "MIRROR") << "\n"
      << "surface_tension = " << knob(p.auto_knobs.surface_tension, p.surface_tension) << "\n"
      << "contact_angle = " << fmt_real(p.contact_angle) << "\n"
      << "vorticity_confinement = " << fmt_real(p.vorticity_confinement) << "\n"
      << "kernel_correction = "
      << (p.auto_knobs.kernel_correction ? "auto" : (p.kernel_correction ? "true" : "false")) << "\n"
      << "particle_shifting = " << knob(p.auto_knobs.particle_shifting, p.particle_shifting) << "\n"
      << "integrator = "
      << (p.auto_knobs.integrator ? "auto" : to_string(p.integrator)) << "\n"
      << "balance_mode = " << to_string(p.balance_mode) << "\n"
      << "target_error = " << fmt_real(p.target_error) << "\n"
      << "target_fps = " << fmt_real(p.target_fps) << "\n"
      << "target_compute_time = " << fmt_real(p.target_compute_time) << "\n"
      << "sim_duration = " << fmt_real(p.sim_duration) << "\n"
      << "seconds_per_particle_eval = " << fmt_real(p.seconds_per_particle_eval) << "\n"
      << "seconds_per_evaluation_fixed = " << fmt_real(p.seconds_per_evaluation_fixed) << "\n"
      << "calibrate_time_error = " << (p.calibrate_time_error ? "true" : "false") << "\n"
      << "time_calibration_horizon = " << fmt_real(p.time_calibration_horizon) << "\n"
      << "balance_fraction = " << fmt_real(p.balance_fraction) << "\n"
      << "characteristic_speed = " << fmt_real(p.characteristic_speed) << "\n"
      << "interactive = " << (p.interactive ? "true" : "false") << "\n"
      << "wall_repulsion = " << (p.wall_repulsion ? "true" : "false") << "\n"
      << "body_repulsion = " << (p.body_repulsion ? "true" : "false") << "\n"
      << "contact_friction = " << fmt_real(p.contact_friction) << "\n"
      << "periodic_x = " << (p.periodic_x ? "true" : "false") << "\n"
      << "periodic_z = " << (p.periodic_z ? "true" : "false") << "\n"
      << "periodic_y = " << (p.periodic_y ? "true" : "false") << "\n"
      << "body_force = " << vec(p.body_force) << "\n"
      << "volume_anchor = " << knob(p.auto_knobs.volume_anchor, p.volume_anchor) << "\n"
      << "error_spatial_coeff = " << fmt_real(p.error_model.spatial_coeff) << "\n"
      << "error_spatial_order = " << fmt_real(p.error_model.spatial_order) << "\n"
      << "error_time_coeff_SYMPLECTIC_EULER = " << fmt_real(p.error_model.time[0].coeff) << "\n"
      << "error_time_order_SYMPLECTIC_EULER = " << fmt_real(p.error_model.time[0].order) << "\n"
      << "error_time_coeff_VERLET = " << fmt_real(p.error_model.time[1].coeff) << "\n"
      << "error_time_order_VERLET = " << fmt_real(p.error_model.time[1].order) << "\n"
      << "error_time_coeff_RK4 = " << fmt_real(p.error_model.time[2].coeff) << "\n"
      << "error_time_order_RK4 = " << fmt_real(p.error_model.time[2].order) << "\n"
      << "error_time_calibrated = " << (p.error_model.time_calibrated ? "true" : "false") << "\n"
      << "dampMultiplier = " << fmt_real(p.dampMultiplier) << "\n"
      << "xsph_epsilon = " << fmt_real(p.xsph_epsilon) << "\n"
      << "gravConstant = " << fmt_real(p.gravConstant) << "\n"
      << "physics_hz = " << p.physics_hz << "\n"
      << "substep_mode = " << (p.substep_mode == SubstepMode::PERFORMANCE ? "PERFORMANCE" : "QUALITY") << "\n"
      << "velocity_limit = " << fmt_real(p.velocity_limit) << "\n"
      << "cfl_safety = " << knob(p.auto_knobs.cfl_safety, p.cfl_safety) << "\n"
      << "max_substeps = " << p.max_substeps << "\n"
      << "min_fps = " << fmt_real(p.min_fps) << "\n"
      << "quality_budget_fraction = " << fmt_real(p.quality_budget_fraction) << "\n"
      << "interact_force = " << fmt_real(p.interact_force) << "\n"
      << "interact_radius_mult = " << fmt_real(p.interact_radius_mult) << "\n"
      << "seed = " << p.seed << "\n"
      << "debug = " << (p.debug ? "true" : "false") << "\n";
    o << "max_refine_level = " << p.max_refine_level << "\n"
      << "max_particles = " << p.max_particles << "\n"
      << "refine_activity = " << fmt_real(p.refine_activity) << "\n"
      << "coarsen_activity = " << fmt_real(p.coarsen_activity) << "\n"
      << "adaptive_search = " << (p.adaptive_search == AdaptiveSearch::LEVELED ? "LEVELED" : "BASE_GRID") << "\n"
      << "shifting_speed = " << (p.shifting_speed == ShiftingSpeed::LOCAL ? "LOCAL" : "GLOBAL") << "\n"
      << "interface_pressure = "
      << (p.interface_pressure == InterfacePressure::CONSISTENT ? "CONSISTENT" : "SYMMETRIC") << "\n";
    for (const auto& r : p.refine_regions)
        o << "refine = " << fmt_real(r.lo.x) << " " << fmt_real(r.lo.y) << " " << fmt_real(r.lo.z) << " "
          << fmt_real(r.hi.x) << " " << fmt_real(r.hi.y) << " " << fmt_real(r.hi.z) << " level=" << r.level << "\n";
    for (const auto& pr : p.probes) o << "probe = " << format_probe_spec(pr) << "\n";
    for (const auto& t : p.thrusters) o << "thruster = " << format_thruster_spec(t) << "\n";
    for (const auto& s : p.sponges)
        o << "sponge = " << fmt_real(s.lo.x) << " " << fmt_real(s.lo.y) << " " << fmt_real(s.lo.z) << " "
          << fmt_real(s.hi.x) << " " << fmt_real(s.hi.y) << " " << fmt_real(s.hi.z) << " strength=" << fmt_real(s.strength)
          << " direction=" << (s.sign > 0 ? "+" : "-") << static_cast<char>('x' + s.axis) << "\n";
    for (const auto& b : p.bodies) o << "body = " << format_body_spec(b) << "\n";
    return o.str();
}

}  // namespace sph

#include "fluid_sim.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>

#include <godot_cpp/classes/base_material3d.hpp>
#include <godot_cpp/classes/engine.hpp>
#include <godot_cpp/classes/immediate_mesh.hpp>
#include <godot_cpp/classes/mesh.hpp>
#include <godot_cpp/classes/project_settings.hpp>
#include <godot_cpp/classes/box_mesh.hpp>
#include <godot_cpp/classes/sphere_mesh.hpp>
#include <godot_cpp/core/class_db.hpp>
#include <godot_cpp/variant/utility_functions.hpp>

#include "sph/calibration.hpp"
#include "sph/params.hpp"
#include "sph/runtime.hpp"

namespace godot {

namespace {

Vector3 to_godot(const sph::Vec3& v) {
    return Vector3(static_cast<real_t>(v.x), static_cast<real_t>(v.y), static_cast<real_t>(v.z));
}
sph::Vec3 to_sph(const Vector3& v) { return {v.x, v.y, v.z}; }
std::string to_std(const String& s) { return std::string(s.utf8().get_data()); }

// Blue -> cyan -> green -> yellow -> red for t in [0, 1].
Color ramp(double t) {
    t = std::clamp(t, 0.0, 1.0);
    const double r = std::clamp(4 * t - 2, 0.0, 1.0);
    const double g = t < 0.75 ? std::clamp(4 * t, 0.0, 1.0) : std::clamp(4 - 4 * t, 0.0, 1.0);
    const double b = std::clamp(2 - 4 * t, 0.0, 1.0);
    return Color(static_cast<float>(r), static_cast<float>(g), static_cast<float>(b));
}

const Color kWater(0.15f, 0.45f, 0.95f);
const Color kSelected(1.0f, 0.1f, 0.1f);
const Color kNeighbor(1.0f, 0.9f, 0.1f);

}  // namespace

FluidSim::FluidSim() = default;
FluidSim::~FluidSim() { log_line("end " + std::to_string(tick_)); }

// ---------------------------------------------------------------------------
// Setup

void FluidSim::_ready() {
    if (Engine::get_singleton()->is_editor_hint()) return;  // never simulate inside the editor
    // Leave 2 hardware threads for Godot's main/render threads and the desktop
    // (all threads froze the laptop, 2026-12-09). Normal priority: Godot draws.
    UtilityFunctions::print("FluidSim runtime: ", sph::apply_runtime_defaults(0, false).c_str());
    build_solver();
    build_visuals();
}

void FluidSim::build_solver() {
    params_ = sph::SimParams{};
    // Resolve the config path: res:// and user:// via Godot, relative paths
    // against the Godot project folder (so "../configs/x.cfg" reaches the repo).
    String path = config_file_;
    if (!path.is_empty()) {
        if (path.begins_with("res://") || path.begins_with("user://")) {
            path = ProjectSettings::get_singleton()->globalize_path(path);
        } else if (path.is_relative_path()) {
            path = ProjectSettings::get_singleton()->globalize_path("res://").path_join(path).simplify_path();
        }
        std::string err;
        if (!sph::load_params_file(params_, to_std(path), &err)) {
            UtilityFunctions::push_error("FluidSim: ", String(err.c_str()), " (using defaults)");
            params_ = sph::SimParams{};
        }
    }
    params_.debug = params_.debug || debug_;
    params_.interactive = true;  // the interact tool drives the flow: auto c covers its speed
    // Measure this machine/scene and plan the knobs for balance_mode
    // (TARGET_FPS picks the finest resolution that keeps up in real time).
    prepare_report_ = String(sph::prepare_accuracy(params_).c_str());
    if (debug_) UtilityFunctions::print(prepare_report_);
    for (const auto& ps : runtime_probes_) {
        if (!find_param_probe(ps.name)) params_.probes.push_back(ps);
    }
    solver_ = std::make_unique<sph::Solver>(params_);
    for (auto& pr : solver_->probes.all()) pr.keep_history = false;  // live view: statistics only, bounded memory
    solver_->generate_water();
    driver_ = std::make_unique<sph::RealtimeDriver>(*solver_);
    Engine::get_singleton()->set_physics_ticks_per_second(params_.physics_hz);
    // One physics tick per rendered frame at most. When a tick costs more than
    // its 1/physics_hz, Godot otherwise runs up to 8 ticks per frame to catch up,
    // each frame gets slower still, and the view collapses to ~8 fps. With the
    // cap the sim runs in slow motion (HUD "speed x") and rendering stays smooth.
    // The physics itself is unaffected: every tick still advances exactly 1/hz.
    Engine::get_singleton()->set_max_physics_steps_per_frame(1);
    stats_ = solver_->compute_stats();
    last_selected_ = -1;
    open_log();
    if (debug_) {
        UtilityFunctions::print("FluidSim: ", solver_->num_of_particles(), " particles, ",
                                static_cast<int64_t>(solver_->boundary_positions.size()), " wall particles, config ",
                                path);
    }
}

void FluidSim::build_visuals() {
    if (!particles_node_) {
        particles_node_ = memnew(MultiMeshInstance3D);
        particles_node_->set_name("Particles");
        add_child(particles_node_);
    }
    Ref<SphereMesh> sphere;
    sphere.instantiate();
    const double radius = solver_->spec().inacurate_radius * particle_visual_scale_;
    sphere->set_radius(static_cast<float>(radius));
    sphere->set_height(static_cast<float>(2 * radius));
    sphere->set_radial_segments(12);
    sphere->set_rings(6);
    Ref<StandardMaterial3D> mat;
    mat.instantiate();
    mat->set_flag(BaseMaterial3D::FLAG_ALBEDO_FROM_VERTEX_COLOR, true);
    mat->set_roughness(0.3f);
    sphere->surface_set_material(0, mat);

    multimesh_.instantiate();
    multimesh_->set_transform_format(MultiMesh::TRANSFORM_3D);
    multimesh_->set_use_colors(true);
    multimesh_->set_mesh(sphere);
    multimesh_->set_instance_count(solver_->num_of_particles());
    particles_node_->set_multimesh(multimesh_);
    buffer_.resize(static_cast<int64_t>(solver_->num_of_particles()) * 16);

    draw_walls();
    build_body_visuals();

    if (!marker_node_) {
        marker_node_ = memnew(MeshInstance3D);
        marker_node_->set_name("InteractionMarker");
        add_child(marker_node_);
    }
    Ref<SphereMesh> marker;
    marker.instantiate();
    const double mr = solver_->smoothing_radius() * params_.interact_radius_mult;
    marker->set_radius(static_cast<float>(mr));
    marker->set_height(static_cast<float>(2 * mr));
    Ref<StandardMaterial3D> mm;
    mm.instantiate();
    mm->set_transparency(BaseMaterial3D::TRANSPARENCY_ALPHA);
    mm->set_shading_mode(BaseMaterial3D::SHADING_MODE_UNSHADED);
    mm->set_albedo(Color(1, 0.3f, 0.3f, 0.15f));
    marker->surface_set_material(0, mm);
    marker_node_->set_mesh(marker);
    marker_node_->set_visible(false);

    update_particle_buffer();
}

void FluidSim::build_body_visuals() {
    // Bodies are drawn as their base-level boundary particles (grey cubes of
    // the lattice spacing), so a towed or free body is visible as it moves.
    body_particles_.clear();
    const auto& owner = solver_->boundary_body();
    const auto& lv = solver_->boundary_levels();
    for (size_t b = 0; b < owner.size(); ++b)
        if (owner[b] >= 0 && (lv.empty() || lv[b] == 0)) body_particles_.push_back(static_cast<int>(b));
    if (body_particles_.empty()) {
        if (bodies_node_) bodies_node_->set_visible(false);
        return;
    }
    if (!bodies_node_) {
        bodies_node_ = memnew(MultiMeshInstance3D);
        bodies_node_->set_name("Bodies");
        add_child(bodies_node_);
    }
    Ref<BoxMesh> cube;
    cube.instantiate();
    const float s = static_cast<float>(solver_->spec().particle_spacing);
    cube->set_size(Vector3(s, s, s));
    Ref<StandardMaterial3D> mat;
    mat.instantiate();
    mat->set_albedo(Color(0.55f, 0.55f, 0.6f));
    mat->set_roughness(0.6f);
    cube->surface_set_material(0, mat);
    body_multimesh_.instantiate();
    body_multimesh_->set_transform_format(MultiMesh::TRANSFORM_3D);
    body_multimesh_->set_mesh(cube);
    body_multimesh_->set_instance_count(static_cast<int>(body_particles_.size()));
    bodies_node_->set_multimesh(body_multimesh_);
    bodies_node_->set_visible(true);
    body_buffer_.resize(static_cast<int64_t>(body_particles_.size()) * 12);
    update_body_buffer();
}

void FluidSim::update_body_buffer() {
    if (body_multimesh_.is_null() || body_particles_.empty()) return;
    float* w = body_buffer_.ptrw();
    const auto& bp = solver_->boundary_positions;
    for (size_t k = 0; k < body_particles_.size(); ++k) {
        const sph::Vec3& p = bp[body_particles_[k]];
        float* o = w + k * 12;
        o[0] = 1; o[1] = 0; o[2] = 0; o[3] = static_cast<float>(p.x);
        o[4] = 0; o[5] = 1; o[6] = 0; o[7] = static_cast<float>(p.y);
        o[8] = 0; o[9] = 0; o[10] = 1; o[11] = static_cast<float>(p.z);
    }
    body_multimesh_->set_buffer(body_buffer_);
}

void FluidSim::draw_walls() {
    if (!walls_node_) {
        walls_node_ = memnew(MeshInstance3D);
        walls_node_->set_name("Walls");
        add_child(walls_node_);
    }
    // Wireframe of the container (no ceiling: the top edges are drawn faint).
    Ref<ImmediateMesh> im;
    im.instantiate();
    const sph::Vec3 lo = params_.boundary_pos - params_.boundary_dim * 0.5;
    const sph::Vec3 hi = params_.boundary_pos + params_.boundary_dim * 0.5;
    auto P = [&](int x, int y, int z) {
        return Vector3(static_cast<real_t>(x ? hi.x : lo.x), static_cast<real_t>(y ? hi.y : lo.y),
                       static_cast<real_t>(z ? hi.z : lo.z));
    };
    Ref<StandardMaterial3D> mat;
    mat.instantiate();
    mat->set_shading_mode(BaseMaterial3D::SHADING_MODE_UNSHADED);
    mat->set_flag(BaseMaterial3D::FLAG_ALBEDO_FROM_VERTEX_COLOR, true);
    im->surface_begin(Mesh::PRIMITIVE_LINES, mat);
    const int edges[12][6] = {{0, 0, 0, 1, 0, 0}, {0, 0, 1, 1, 0, 1}, {0, 0, 0, 0, 0, 1}, {1, 0, 0, 1, 0, 1},
                              {0, 0, 0, 0, 1, 0}, {1, 0, 0, 1, 1, 0}, {0, 0, 1, 0, 1, 1}, {1, 0, 1, 1, 1, 1},
                              {0, 1, 0, 1, 1, 0}, {0, 1, 1, 1, 1, 1}, {0, 1, 0, 0, 1, 1}, {1, 1, 0, 1, 1, 1}};
    for (int e = 0; e < 12; ++e) {
        const bool top = edges[e][1] == 1 && edges[e][4] == 1;
        im->surface_set_color(top ? Color(1, 1, 1, 0.25f) : Color(1, 1, 1));
        im->surface_add_vertex(P(edges[e][0], edges[e][1], edges[e][2]));
        im->surface_add_vertex(P(edges[e][3], edges[e][4], edges[e][5]));
    }
    im->surface_end();
    walls_node_->set_mesh(im);
    walls_node_->set_visible(show_walls_);
}

// ---------------------------------------------------------------------------
// Frame loop

void FluidSim::_physics_process(double delta) {
    if (!driver_) return;
    last_substeps_ = driver_->tick(delta);
    ++tick_;
    if (log_ && tick_ % 600 == 0) log_line("tick " + std::to_string(tick_));
    if (last_substeps_ > 0) stats_ = solver_->compute_stats();

    const int sel = solver_->interaction().selectedParticleIDX;
    if (sel != last_selected_) {
        last_selected_ = sel;
        emit_signal("selection_changed", sel);
    }
    if (debug_ && stats_.non_finite > 0) {
        UtilityFunctions::push_warning("FluidSim: ", stats_.non_finite, " non-finite particles");
    }
}

void FluidSim::_process(double) {
    if (!solver_) return;
    update_particle_buffer();
    update_body_buffer();
    update_interaction_marker();
}

Color FluidSim::color_for(int i) const {
    switch (color_mode_) {
        case COLOR_SPEED:
            return ramp(solver_->velocities[i].length() / std::max(params_.velocity_limit * 0.5, 1e-9));
        case COLOR_PRESSURE: {
            // Full scale = hydrostatic pressure at the bottom of a full box.
            const double p_ref = params_.target_density * params_.gravConstant * params_.boundary_dim.y;
            return ramp(solver_->pressures[i] / std::max(p_ref, 1e-9));
        }
        case COLOR_DENSITY:
            // +-5% around rest density.
            return ramp(0.5 + (solver_->densities[i] / params_.target_density - 1.0) * 10.0);
        case COLOR_SURFACE: {
            const auto& sw = solver_->surface_weight();
            const double s = static_cast<size_t>(i) < sw.size() ? sw[i] : 0.0;
            return kWater.lerp(Color(0.95f, 0.97f, 1.0f), static_cast<float>(s));
        }
        case COLOR_NONE:
        default:
            return kWater;
    }
}

void FluidSim::update_particle_buffer() {
    const int n = solver_->num_of_particles();
    if (multimesh_.is_null()) return;
    if (multimesh_->get_instance_count() != n) {  // adaptive resolution changes the particle count
        multimesh_->set_instance_count(n);
        buffer_.resize(static_cast<int64_t>(n) * 16);
    }
    const double base_mass = solver_->particle_mass();
    const bool interp = enable_interpolation_ && !is_paused() &&
                        solver_->prev_positions.size() == solver_->positions.size();
    const double t = interp ? Engine::get_singleton()->get_physics_interpolation_fraction() : 1.0;

    const int sel = solver_->interaction().selectedParticleIDX;
    float* w = buffer_.ptrw();
    for (int i = 0; i < n; ++i) {
        const sph::Vec3& a = solver_->prev_positions[i];
        const sph::Vec3& b = solver_->positions[i];
        const sph::Vec3 p = interp ? a + (b - a) * t : b;
        const Color c = color_for(i);
        float* o = w + static_cast<size_t>(i) * 16;
        // Transform3D rows: basis row + origin component (identity basis).
        // Drawn size follows the particle's volume: (m_i / m_base)^(1/3) (a refined
        // particle, 1/8 the mass, is drawn at half the diameter).
        const float sc = base_mass > 0 ? static_cast<float>(std::cbrt(solver_->masses[i] / base_mass)) : 1.0f;
        o[0] = sc; o[1] = 0; o[2] = 0; o[3] = static_cast<float>(p.x);
        o[4] = 0; o[5] = sc; o[6] = 0; o[7] = static_cast<float>(p.y);
        o[8] = 0; o[9] = 0; o[10] = sc; o[11] = static_cast<float>(p.z);
        o[12] = c.r; o[13] = c.g; o[14] = c.b; o[15] = c.a;
    }
    // Selection highlight: the selected particle and its current neighbors.
    if (valid_index(sel)) {
        const auto& nl = solver_->neighbors;
        if (nl.neighbor_offsets.size() == static_cast<size_t>(n) + 1) {
            for (int k = nl.neighbor_offsets[sel]; k < nl.neighbor_offsets[sel + 1]; ++k) {
                float* o = w + static_cast<size_t>(nl.neighbor_indices[k]) * 16;
                o[12] = kNeighbor.r; o[13] = kNeighbor.g; o[14] = kNeighbor.b;
            }
        }
        float* o = w + static_cast<size_t>(sel) * 16;
        o[12] = kSelected.r; o[13] = kSelected.g; o[14] = kSelected.b;
    }
    multimesh_->set_buffer(buffer_);
}

void FluidSim::update_interaction_marker() {
    if (!marker_node_) return;
    const auto& it = solver_->interaction();
    marker_node_->set_visible(it.active);
    if (it.active) marker_node_->set_position(to_godot(it.target));
}

// ---------------------------------------------------------------------------
// Properties

void FluidSim::set_config_file(const String& path) { config_file_ = path; }

void FluidSim::set_particle_visual_scale(double s) {
    particle_visual_scale_ = s;
    if (solver_ && is_inside_tree()) build_visuals();
}

void FluidSim::set_show_walls(bool on) {
    show_walls_ = on;
    if (walls_node_) walls_node_->set_visible(on);
}

// ---------------------------------------------------------------------------
// Control

void FluidSim::queue_interaction(const Dictionary& d) {
    if (!solver_) return;
    const int type = static_cast<int>(d.get("type", -1));
    if (type < SELECT_AT_RAY || type > ATTRACT_REPULSE_STOP) {
        UtilityFunctions::push_error("FluidSim.queue_interaction: bad type ", type);
        return;
    }
    sph::Interaction it;
    it.type = static_cast<sph::InteractionType>(type);
    // Rays come from the camera in scene (global) space; the sim works in this
    // node's local space (= real metres). Converting here lets the FluidSim
    // node be moved/scaled freely (e.g. scale 0.001 to view a 2 km lake as 2 m).
    const Transform3D to_sim = is_inside_tree() ? get_global_transform().affine_inverse() : Transform3D();
    const Vector3 origin = d.get("ray_origin", Vector3());
    const Vector3 dir = d.get("ray_dir", Vector3());
    it.ray_origin = to_sph(to_sim.xform(origin));
    it.ray_dir = to_sph(to_sim.basis.xform(dir).normalized());
    it.attract = static_cast<bool>(d.get("attract", true));
    solver_->queue_interaction(it);
    if (log_) {
        char buf[256];
        std::snprintf(buf, sizeof buf, "cmd %lld %d %.9g %.9g %.9g %.9g %.9g %.9g %d", static_cast<long long>(tick_), type,
                      it.ray_origin.x, it.ray_origin.y, it.ray_origin.z, it.ray_dir.x, it.ray_dir.y, it.ray_dir.z,
                      it.attract ? 1 : 0);
        log_line(buf);
    }
}

void FluidSim::pause() { if (driver_) { driver_->pause(); log_line("pause " + std::to_string(tick_)); } }
void FluidSim::resume() { if (driver_) { driver_->resume(); log_line("resume " + std::to_string(tick_)); } }
void FluidSim::toggle_pause() {
    if (!driver_) return;
    driver_->toggle_pause();
    log_line((is_paused() ? "pause " : "resume ") + std::to_string(tick_));
}
void FluidSim::step(int count) {
    if (!driver_) return;
    driver_->step(count);
    log_line("step " + std::to_string(tick_) + " " + std::to_string(count));
}

// Session log for exact replay. Relative paths resolve against the Godot
// project folder, like config_file ("../runs/x.txt" lands in the repo's runs/).
void FluidSim::open_log() {
    log_.reset();
    tick_ = 0;
    if (interaction_log_.is_empty()) return;
    String path = interaction_log_;
    if (path.begins_with("res://") || path.begins_with("user://")) {
        path = ProjectSettings::get_singleton()->globalize_path(path);
    } else if (path.is_relative_path()) {
        path = ProjectSettings::get_singleton()->globalize_path("res://").path_join(path).simplify_path();
    }
    const std::string p = to_std(path);
    std::error_code ec;
    std::filesystem::create_directories(std::filesystem::path(p).parent_path(), ec);
    if (!log_rotated_) {
        // Keep the previous session (runs/interaction_log.prev.txt + .cfg): starting
        // Godot again right after a bad session would otherwise overwrite it.
        log_rotated_ = true;
        const std::filesystem::path fp(p);
        const std::filesystem::path prev = fp.parent_path() / (fp.stem().string() + ".prev" + fp.extension().string());
        if (std::filesystem::exists(fp, ec)) {
            std::filesystem::rename(fp, prev, ec);
            std::filesystem::rename(p + ".cfg", prev.string() + ".cfg", ec);
        }
    }
    std::ofstream(p + ".cfg") << sph::dump_params(params_);  // resolved parameters
    log_ = std::make_unique<std::ofstream>(p);
    if (!*log_) {
        UtilityFunctions::push_warning("FluidSim: cannot write interaction log ", path);
        log_.reset();
        return;
    }
    *log_ << "# FluidSim session log. Lines: cmd TICK TYPE ox oy oz dx dy dz attract | pause/resume TICK | "
             "step TICK N | reset TICK | thruster TICK NAME THRUST TORQUE | rpm TICK NAME RPM | tick TICK (heartbeat). Commands apply before "
             "tick TICK+1.\n";
    log_->flush();
    UtilityFunctions::print("FluidSim: recording session to ", path);
}

void FluidSim::log_line(const std::string& line) {
    if (!log_) return;
    *log_ << line << "\n";
    log_->flush();  // a killed Godot still leaves a complete log
}
bool FluidSim::is_paused() const {
    return driver_ && driver_->play_state == sph::RealtimeDriver::PlayState::PAUSED;
}

void FluidSim::reset() {
    log_line("reset " + std::to_string(tick_));
    const bool was_paused = is_paused();
    // Keep runtime overrides from set_param(): rebuild from params_ directly.
    const sph::SimParams keep = params_;
    solver_ = std::make_unique<sph::Solver>(keep);
    for (auto& pr : solver_->probes.all()) pr.keep_history = false;
    solver_->generate_water();
    driver_ = std::make_unique<sph::RealtimeDriver>(*solver_);
    if (was_paused) driver_->pause();
    Engine::get_singleton()->set_physics_ticks_per_second(keep.physics_hz);
    stats_ = solver_->compute_stats();
    if (last_selected_ != -1) {
        last_selected_ = -1;
        emit_signal("selection_changed", -1);
    }
    if (is_inside_tree()) build_visuals();
}

bool FluidSim::set_param(const String& key, const String& value) {
    std::string err;
    if (!sph::set_param(params_, to_std(key), to_std(value), &err)) {
        UtilityFunctions::push_error("FluidSim.set_param: ", String(err.c_str()));
        return false;
    }
    return true;
}

String FluidSim::get_params_text() const { return String(sph::dump_params(params_).c_str()); }

String FluidSim::get_accuracy_report() const {
    return solver_ ? prepare_report_ + String(solver_->accuracy_budget().report().c_str()) : String();
}

void FluidSim::cycle_color_mode() { color_mode_ = static_cast<ColorMode>((color_mode_ + 1) % 5); }

// ---------------------------------------------------------------------------
// Probes

sph::ProbeSpec* FluidSim::find_param_probe(const std::string& name) {
    for (auto& ps : params_.probes)
        if (ps.name == name) return &ps;
    return nullptr;
}

bool FluidSim::add_probe_spec(const sph::ProbeSpec& spec) {
    if (spec.name.empty() || find_param_probe(spec.name)) {
        UtilityFunctions::push_error("FluidSim: probe name '", String(spec.name.c_str()), "' is empty or already used");
        return false;
    }
    runtime_probes_.push_back(spec);
    params_.probes.push_back(spec);
    if (solver_) {
        solver_->probes.add(spec);
        if (sph::Probe* pr = solver_->probes.find(spec.name)) {
            pr->keep_history = false;
            pr->next_sample_time = solver_->time;
        }
    }
    return true;
}

bool FluidSim::add_probe(const String& spec_text) {
    sph::ProbeSpec spec;
    std::string err;
    if (!sph::parse_probe_spec(to_std(spec_text), spec, &err)) {
        UtilityFunctions::push_error("FluidSim.add_probe: ", String(err.c_str()));
        return false;
    }
    return add_probe_spec(spec);
}

bool FluidSim::add_point_probe(const String& name, const Vector3& position, double rate_hz) {
    sph::ProbeSpec spec;
    spec.name = to_std(name);
    spec.kind = sph::ProbeKind::POINT;
    spec.position = to_sph(position);
    spec.sample_rate_hz = rate_hz;
    return add_probe_spec(spec);
}

bool FluidSim::add_box_probe(const String& name, const Vector3& a, const Vector3& b, double rate_hz) {
    sph::ProbeSpec spec;
    spec.name = to_std(name);
    spec.kind = sph::ProbeKind::BOX;
    spec.box_min = {std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)};
    spec.box_max = {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)};
    spec.position = (spec.box_min + spec.box_max) * 0.5;
    spec.sample_rate_hz = rate_hz;
    return add_probe_spec(spec);
}

bool FluidSim::remove_probe(const String& name) {
    const std::string n = to_std(name);
    bool found = false;
    auto drop = [&](std::vector<sph::ProbeSpec>& v) {
        for (auto it = v.begin(); it != v.end(); ++it)
            if (it->name == n) { v.erase(it); found = true; return; }
    };
    drop(runtime_probes_);
    drop(params_.probes);
    if (solver_) found = solver_->probes.remove(n) || found;
    return found;
}

bool FluidSim::has_probe(const String& name) const {
    const std::string n = to_std(name);
    for (const auto& ps : params_.probes)
        if (ps.name == n) return true;
    return false;
}

void FluidSim::set_probe_position(const String& name, const Vector3& position) {
    const std::string n = to_std(name);
    auto move = [&](sph::ProbeSpec& s) {
        const sph::Vec3 c = to_sph(position);
        if (s.kind == sph::ProbeKind::BOX) {
            const sph::Vec3 half = (s.box_max - s.box_min) * 0.5;
            s.box_min = c - half;
            s.box_max = c + half;
        }
        s.position = c;
    };
    if (sph::ProbeSpec* s = find_param_probe(n)) move(*s);
    for (auto& s : runtime_probes_)
        if (s.name == n) move(s);
    if (solver_)
        if (sph::Probe* pr = solver_->probes.find(n)) move(pr->spec);
}

void FluidSim::reset_probe_stats(const String& name) {
    if (!solver_) return;
    if (sph::Probe* pr = solver_->probes.find(to_std(name))) pr->reset_stats();
}

Array FluidSim::get_bodies() const {
    Array out;
    if (!solver_) return out;
    for (const sph::Body& b : solver_->bodies()) {
        Dictionary d;
        d["name"] = String(b.spec.name.c_str());
        d["shape"] = String(sph::to_string(b.spec.shape));
        d["motion"] = String(sph::to_string(b.spec.motion));
        d["position"] = to_godot(b.x);
        d["velocity"] = to_godot(b.v);
        d["angular_velocity"] = to_godot(b.w);
        Basis basis;
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c) basis[r][c] = static_cast<real_t>(b.R.m[r][c]);
        d["basis"] = basis;
        d["force"] = to_godot(b.force_pressure + b.force_viscous);
        d["force_pressure"] = to_godot(b.force_pressure);
        d["force_viscous"] = to_godot(b.force_viscous);
        d["torque"] = to_godot(b.torque);
        d["mean_force"] = to_godot(b.mean_force());
        d["mean_torque"] = to_godot(b.mean_torque());
        out.push_back(d);
    }
    return out;
}

Array FluidSim::get_thrusters() const {
    Array out;
    if (!solver_) return out;
    for (const sph::ActuatorDisk& t : solver_->thrusters()) {
        Dictionary d;
        d["name"] = String(t.spec.name.c_str());
        d["body"] = String(t.spec.body.c_str());
        d["position"] = to_godot(t.center);
        d["axis"] = to_godot(t.axis);
        d["radius"] = t.spec.radius;
        d["thrust_command"] = t.spec.thrust;
        d["torque_command"] = t.spec.torque;
        d["thrust"] = t.thrust_applied;  // delivered (x immersion)
        d["torque"] = t.torque_applied;
        d["immersion"] = t.immersion;
        d["inflow"] = t.inflow;
        d["particles"] = t.particles;
        d["propeller"] = t.spec.propeller();
        if (t.spec.propeller()) {
            d["rpm"] = t.spec.rpm;
            d["advance_speed"] = t.advance_speed;
            d["J"] = t.J;
            d["KT"] = t.KT;
            d["KQ"] = t.KQ;
            d["power"] = t.power;
            d["efficiency"] = t.efficiency;
        }
        out.push_back(d);
    }
    return out;
}

void FluidSim::set_thruster(const String& name, double thrust, double torque) {
    if (!solver_) return;
    const std::string n = to_std(name);
    const int k = solver_->thruster_index(n);
    if (k < 0) {
        UtilityFunctions::push_warning("FluidSim.set_thruster: no thruster named ", name);
        return;
    }
    solver_->set_thruster(k, thrust, torque);
    char buf[256];
    std::snprintf(buf, sizeof buf, "thruster %lld %s %.17g %.17g", static_cast<long long>(tick_), n.c_str(), thrust,
                  torque);
    log_line(buf);
}

void FluidSim::set_thruster_rpm(const String& name, double rpm) {
    if (!solver_) return;
    const std::string n = to_std(name);
    const int k = solver_->thruster_index(n);
    if (k < 0) {
        UtilityFunctions::push_warning("FluidSim.set_thruster_rpm: no thruster named ", name);
        return;
    }
    solver_->set_thruster_rpm(k, rpm);
    char buf[256];
    std::snprintf(buf, sizeof buf, "rpm %lld %s %.17g", static_cast<long long>(tick_), n.c_str(), rpm);
    log_line(buf);
}

PackedStringArray FluidSim::get_probe_names() const {
    PackedStringArray out;
    for (const auto& ps : params_.probes) out.push_back(String(ps.name.c_str()));
    return out;
}

Dictionary FluidSim::get_probe(const String& name) const {
    Dictionary d;
    if (!solver_) return d;
    const sph::Probe* pr = solver_->probes.find(to_std(name));
    if (!pr) return d;
    const sph::ProbeSample& s = pr->last;
    d["name"] = name;
    d["kind"] = String(sph::to_string(pr->spec.kind));
    d["position"] = to_godot(pr->spec.position);
    d["samples"] = pr->pressure.n;
    d["has_sample"] = pr->has_sample;
    d["time"] = s.time;
    d["density"] = s.density;
    d["pressure"] = s.pressure;
    d["velocity"] = to_godot(s.velocity);
    d["speed"] = s.velocity.length();
    d["coverage"] = s.coverage;
    d["consistency"] = s.consistency;
    d["particles"] = s.particles;
    d["mean_density"] = pr->density.mean;
    d["mean_pressure"] = pr->pressure.mean;
    d["std_pressure"] = pr->pressure.stddev();
    d["sem_pressure"] = pr->pressure.std_error();
    d["min_pressure"] = pr->pressure.n ? pr->pressure.min : 0.0;
    d["max_pressure"] = pr->pressure.n ? pr->pressure.max : 0.0;
    d["mean_speed"] = pr->speed.mean;
    d["mean_coverage"] = pr->coverage.mean;
    if (pr->spec.kind == sph::ProbeKind::GAUGE) {
        d["elevation"] = s.elevation;
        d["mean_elevation"] = pr->elevation.mean;
        d["std_elevation"] = pr->elevation.stddev();
        d["wave_height"] = 2 * std::sqrt(2.0) * pr->elevation.stddev();
    }
    const bool ref = pr->spec.reference != sph::ProbeReference::NONE;
    d["has_reference"] = ref;
    if (ref) {
        d["reference_field"] = String(sph::to_string(pr->spec.reference_field));
        d["reference"] = s.reference;
        d["mean_error"] = pr->error.mean;
        const double field_mean = pr->spec.reference_field == sph::ProbeField::DENSITY    ? pr->density.mean
                                  : pr->spec.reference_field == sph::ProbeField::PRESSURE ? pr->pressure.mean
                                                                                           : pr->speed.mean;
        const double ref_mean = field_mean - pr->error.mean;
        d["relative_error"] = ref_mean != 0 ? pr->error.mean / std::fabs(ref_mean) : 0.0;
    }
    return d;
}

// ---------------------------------------------------------------------------
// Data access

bool FluidSim::valid_index(int i) const { return solver_ && i >= 0 && i < solver_->num_of_particles(); }
int FluidSim::get_particle_count() const { return solver_ ? solver_->num_of_particles() : 0; }
Vector3 FluidSim::get_particle_position(int i) const {
    return valid_index(i) ? to_godot(solver_->positions[i]) : Vector3();
}
Vector3 FluidSim::get_particle_velocity(int i) const {
    return valid_index(i) ? to_godot(solver_->velocities[i]) : Vector3();
}
double FluidSim::get_particle_density(int i) const { return valid_index(i) ? solver_->densities[i] : 0.0; }
double FluidSim::get_particle_pressure(int i) const { return valid_index(i) ? solver_->pressures[i] : 0.0; }
int FluidSim::get_particle_neighbor_count(int i) const {
    if (!valid_index(i) || solver_->neighbors.neighbor_offsets.size() != static_cast<size_t>(get_particle_count()) + 1)
        return 0;
    return solver_->neighbors.count(i);
}
int FluidSim::get_selected_particle() const { return solver_ ? solver_->interaction().selectedParticleIDX : -1; }

PackedVector3Array FluidSim::get_positions() const {
    PackedVector3Array out;
    if (!solver_) return out;
    out.resize(solver_->num_of_particles());
    for (int i = 0; i < solver_->num_of_particles(); ++i) out.set(i, to_godot(solver_->positions[i]));
    return out;
}

Dictionary FluidSim::get_stats() const {
    Dictionary d;
    if (!solver_) return d;
    d["particles"] = stats_.num_particles;
    d["wall_particles"] = static_cast<int64_t>(solver_->boundary_positions.size());
    d["sim_time"] = solver_->time;
    d["substeps"] = last_substeps_;
    d["step_ms"] = driver_ ? driver_->avg_step_time_sec * 1000.0 : 0.0;
    d["avg_density"] = stats_.avg_density;
    d["avg_pressure"] = stats_.avg_pressure;
    d["max_pressure"] = stats_.max_pressure;
    d["max_speed"] = stats_.max_speed;
    d["avg_neighbors"] = stats_.avg_neighbors;
    d["above_domain"] = stats_.above_domain;
    d["wall_contacts"] = solver_->last_wall_contacts;  // penetration guard activity (0 in calm flow)
    d["volume_anchor"] = solver_->last_anchor_active;  // particles the volume anchor corrected (0 in still water)
    d["non_finite"] = stats_.non_finite;
    d["max_compression"] = stats_.max_compression;
    d["mach_number"] = stats_.mach_number;
    d["energy"] = stats_.kinetic_energy + stats_.potential_energy + stats_.internal_energy;
    d["top_y"] = stats_.top_y;
    d["cfl_ratio"] = driver_ ? driver_->cfl_ratio : 0.0;
    d["probes"] = static_cast<int64_t>(params_.probes.size());
    d["accuracy_dial"] = solver_->accuracy_budget().dial;
    d["estimated_error"] = solver_->accuracy_budget().total_estimate;  // quantified sources only, provisional
    d["paused"] = is_paused();
    d["color_mode"] = static_cast<int>(color_mode_);
    return d;
}

double FluidSim::get_smoothing_radius() const { return solver_ ? solver_->smoothing_radius() : 0.0; }
double FluidSim::get_target_density() const { return params_.target_density; }
double FluidSim::get_density_ewma() const { return solver_ ? solver_->density_EWMA : 0.0; }

// ---------------------------------------------------------------------------
// Bindings

void FluidSim::_bind_methods() {
    ClassDB::bind_method(D_METHOD("set_config_file", "path"), &FluidSim::set_config_file);
    ClassDB::bind_method(D_METHOD("get_config_file"), &FluidSim::get_config_file);
    ClassDB::bind_method(D_METHOD("set_color_mode", "mode"), &FluidSim::set_color_mode);
    ClassDB::bind_method(D_METHOD("get_color_mode"), &FluidSim::get_color_mode);
    ClassDB::bind_method(D_METHOD("set_particle_visual_scale", "scale"), &FluidSim::set_particle_visual_scale);
    ClassDB::bind_method(D_METHOD("get_particle_visual_scale"), &FluidSim::get_particle_visual_scale);
    ClassDB::bind_method(D_METHOD("set_enable_interpolation", "enabled"), &FluidSim::set_enable_interpolation);
    ClassDB::bind_method(D_METHOD("get_enable_interpolation"), &FluidSim::get_enable_interpolation);
    ClassDB::bind_method(D_METHOD("set_show_walls", "enabled"), &FluidSim::set_show_walls);
    ClassDB::bind_method(D_METHOD("get_show_walls"), &FluidSim::get_show_walls);
    ClassDB::bind_method(D_METHOD("set_debug", "enabled"), &FluidSim::set_debug);
    ClassDB::bind_method(D_METHOD("get_debug"), &FluidSim::get_debug);

    ADD_PROPERTY(PropertyInfo(Variant::STRING, "config_file"), "set_config_file", "get_config_file");
    ADD_PROPERTY(PropertyInfo(Variant::INT, "color_mode", PROPERTY_HINT_ENUM, "None,Speed,Pressure,Density,Surface"),
                 "set_color_mode", "get_color_mode");
    ADD_PROPERTY(PropertyInfo(Variant::FLOAT, "particle_visual_scale", PROPERTY_HINT_RANGE, "0.1,2.0,0.05"),
                 "set_particle_visual_scale", "get_particle_visual_scale");
    ADD_PROPERTY(PropertyInfo(Variant::BOOL, "enable_interpolation"), "set_enable_interpolation",
                 "get_enable_interpolation");
    ADD_PROPERTY(PropertyInfo(Variant::BOOL, "show_walls"), "set_show_walls", "get_show_walls");
    ADD_PROPERTY(PropertyInfo(Variant::BOOL, "debug"), "set_debug", "get_debug");
    ClassDB::bind_method(D_METHOD("set_interaction_log", "path"), &FluidSim::set_interaction_log);
    ClassDB::bind_method(D_METHOD("get_interaction_log"), &FluidSim::get_interaction_log);
    ADD_PROPERTY(PropertyInfo(Variant::STRING, "interaction_log"), "set_interaction_log", "get_interaction_log");

    ClassDB::bind_method(D_METHOD("queue_interaction", "interaction"), &FluidSim::queue_interaction);
    ClassDB::bind_method(D_METHOD("pause"), &FluidSim::pause);
    ClassDB::bind_method(D_METHOD("resume"), &FluidSim::resume);
    ClassDB::bind_method(D_METHOD("toggle_pause"), &FluidSim::toggle_pause);
    ClassDB::bind_method(D_METHOD("step", "count"), &FluidSim::step, DEFVAL(1));
    ClassDB::bind_method(D_METHOD("is_paused"), &FluidSim::is_paused);
    ClassDB::bind_method(D_METHOD("reset"), &FluidSim::reset);
    ClassDB::bind_method(D_METHOD("set_param", "key", "value"), &FluidSim::set_param);
    ClassDB::bind_method(D_METHOD("get_params_text"), &FluidSim::get_params_text);
    ClassDB::bind_method(D_METHOD("get_accuracy_report"), &FluidSim::get_accuracy_report);
    ClassDB::bind_method(D_METHOD("cycle_color_mode"), &FluidSim::cycle_color_mode);

    ClassDB::bind_method(D_METHOD("get_particle_count"), &FluidSim::get_particle_count);
    ClassDB::bind_method(D_METHOD("get_particle_position", "index"), &FluidSim::get_particle_position);
    ClassDB::bind_method(D_METHOD("get_particle_velocity", "index"), &FluidSim::get_particle_velocity);
    ClassDB::bind_method(D_METHOD("get_particle_density", "index"), &FluidSim::get_particle_density);
    ClassDB::bind_method(D_METHOD("get_particle_pressure", "index"), &FluidSim::get_particle_pressure);
    ClassDB::bind_method(D_METHOD("get_particle_neighbor_count", "index"), &FluidSim::get_particle_neighbor_count);
    ClassDB::bind_method(D_METHOD("get_selected_particle"), &FluidSim::get_selected_particle);
    ClassDB::bind_method(D_METHOD("get_positions"), &FluidSim::get_positions);
    ClassDB::bind_method(D_METHOD("get_stats"), &FluidSim::get_stats);
    ClassDB::bind_method(D_METHOD("get_smoothing_radius"), &FluidSim::get_smoothing_radius);
    ClassDB::bind_method(D_METHOD("get_target_density"), &FluidSim::get_target_density);
    ClassDB::bind_method(D_METHOD("get_density_ewma"), &FluidSim::get_density_ewma);

    ClassDB::bind_method(D_METHOD("add_probe", "spec"), &FluidSim::add_probe);
    ClassDB::bind_method(D_METHOD("add_point_probe", "name", "position", "rate_hz"), &FluidSim::add_point_probe,
                         DEFVAL(30.0));
    ClassDB::bind_method(D_METHOD("add_box_probe", "name", "min_corner", "max_corner", "rate_hz"),
                         &FluidSim::add_box_probe, DEFVAL(30.0));
    ClassDB::bind_method(D_METHOD("remove_probe", "name"), &FluidSim::remove_probe);
    ClassDB::bind_method(D_METHOD("has_probe", "name"), &FluidSim::has_probe);
    ClassDB::bind_method(D_METHOD("set_probe_position", "name", "position"), &FluidSim::set_probe_position);
    ClassDB::bind_method(D_METHOD("reset_probe_stats", "name"), &FluidSim::reset_probe_stats);
    ClassDB::bind_method(D_METHOD("get_probe_names"), &FluidSim::get_probe_names);
    ClassDB::bind_method(D_METHOD("get_bodies"), &FluidSim::get_bodies);
    ClassDB::bind_method(D_METHOD("get_thrusters"), &FluidSim::get_thrusters);
    ClassDB::bind_method(D_METHOD("set_thruster_rpm", "name", "rpm"), &FluidSim::set_thruster_rpm);
    ClassDB::bind_method(D_METHOD("set_thruster", "name", "thrust", "torque"), &FluidSim::set_thruster, DEFVAL(0.0));
    ClassDB::bind_method(D_METHOD("get_probe", "name"), &FluidSim::get_probe);

    ADD_SIGNAL(MethodInfo("selection_changed", PropertyInfo(Variant::INT, "particle_idx")));

    BIND_ENUM_CONSTANT(SELECT_AT_RAY);
    BIND_ENUM_CONSTANT(CLEAR_SELECTION);
    BIND_ENUM_CONSTANT(ATTRACT_REPULSE_START);
    BIND_ENUM_CONSTANT(ATTRACT_REPULSE_UPDATE);
    BIND_ENUM_CONSTANT(ATTRACT_REPULSE_STOP);
    BIND_ENUM_CONSTANT(COLOR_NONE);
    BIND_ENUM_CONSTANT(COLOR_SPEED);
    BIND_ENUM_CONSTANT(COLOR_PRESSURE);
    BIND_ENUM_CONSTANT(COLOR_DENSITY);
    BIND_ENUM_CONSTANT(COLOR_SURFACE);
}

}  // namespace godot

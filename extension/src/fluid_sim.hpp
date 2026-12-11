#pragma once
// FluidSim: Godot node that runs the C++ SPH core and renders it.
//
// Physics runs in _physics_process through sph::RealtimeDriver (fixed delta,
// CFL substeps, pause/step). _process only draws: one MultiMesh for every
// particle (a single draw call), with interpolation between physics ticks and
// optional colouring by speed / pressure / density.
//
// The GDScript-facing API mirrors Fluid3D.gd where scripts used it:
// queue_interaction(dict), pause/resume/toggle_pause/step, selection_changed.
//
// Spaces: the simulation runs in this node's LOCAL space, in real metres
// (double precision). Scale/move the node to change only how it is displayed
// (render scale), e.g. scale 0.001 shows a 2 km lake as 2 m. Interaction
// rays are given in GLOBAL space and converted. Every position in/out of this
// API (particles, probes) is in sim metres (local space): use to_local() /
// to_global() to convert.

#include <fstream>
#include <memory>

#include <vector>

#include <godot_cpp/classes/mesh_instance3d.hpp>
#include <godot_cpp/classes/multi_mesh.hpp>
#include <godot_cpp/classes/multi_mesh_instance3d.hpp>
#include <godot_cpp/classes/node3d.hpp>
#include <godot_cpp/classes/standard_material3d.hpp>
#include <godot_cpp/variant/dictionary.hpp>
#include <godot_cpp/variant/packed_float32_array.hpp>
#include <godot_cpp/variant/packed_string_array.hpp>
#include <godot_cpp/variant/packed_vector3_array.hpp>

#include "sph/solver.hpp"

namespace godot {

class FluidSim : public Node3D {
    GDCLASS(FluidSim, Node3D)

public:
    enum InteractionType {
        SELECT_AT_RAY = 0,
        CLEAR_SELECTION = 1,
        ATTRACT_REPULSE_START = 2,
        ATTRACT_REPULSE_UPDATE = 3,
        ATTRACT_REPULSE_STOP = 4,
    };
    enum ColorMode {
        COLOR_NONE = 0,
        COLOR_SPEED = 1,
        COLOR_PRESSURE = 2,
        COLOR_DENSITY = 3,
        COLOR_SURFACE = 4,  // free-surface detection (kernel coverage): surface white, bulk blue
    };

    FluidSim();
    ~FluidSim() override;

    void _ready() override;
    void _physics_process(double delta) override;
    void _process(double delta) override;

    // --- Properties ---
    void set_config_file(const String& path);
    String get_config_file() const { return config_file_; }
    void set_color_mode(ColorMode m) { color_mode_ = m; }
    ColorMode get_color_mode() const { return color_mode_; }
    void set_particle_visual_scale(double s);
    double get_particle_visual_scale() const { return particle_visual_scale_; }
    void set_enable_interpolation(bool on) { enable_interpolation_ = on; }
    bool get_enable_interpolation() const { return enable_interpolation_; }
    void set_show_walls(bool on);
    bool get_show_walls() const { return show_walls_; }
    void set_debug(bool on) { debug_ = on; }
    bool get_debug() const { return debug_; }
    void set_interaction_log(const String& path) { interaction_log_ = path; }
    String get_interaction_log() const { return interaction_log_; }

    // --- Control ---
    void queue_interaction(const Dictionary& interaction);
    void pause();
    void resume();
    void toggle_pause();
    void step(int count);
    bool is_paused() const;
    void reset();
    bool set_param(const String& key, const String& value);  // applied on next reset()
    String get_params_text() const;
    String get_accuracy_report() const;  // error budget of the accuracy dial (auto knobs resolved)
    void cycle_color_mode();

    // --- Probes (also usable before the sim starts; kept across reset()) ---
    // spec uses the config syntax: "name point x y z rate=30 start=2 ref=hydrostatic"
    bool add_probe(const String& spec);
    bool add_point_probe(const String& name, const Vector3& position, double rate_hz);
    bool add_box_probe(const String& name, const Vector3& min_corner, const Vector3& max_corner, double rate_hz);
    bool remove_probe(const String& name);
    bool has_probe(const String& name) const;
    void set_probe_position(const String& name, const Vector3& position);  // box: moves the centre
    void reset_probe_stats(const String& name);
    PackedStringArray get_probe_names() const;
    // Solid bodies (config "body = ..."): one dictionary each with name, shape,
    // motion, position, velocity, angular_velocity, basis (Basis), force,
    // force_pressure, force_viscous, torque, mean_force, mean_torque (sim metres, N, N m).
    Array get_bodies() const;
    // Actuator-disk thrusters (config `thruster = ...`): state, and run-time commands.
    Array get_thrusters() const;
    void set_thruster(const String& name, double thrust, double torque);
    void set_thruster_rpm(const String& name, double rpm);  // propeller thrusters
    Dictionary get_probe(const String& name) const;

    // --- Data access (SI units) ---
    int get_particle_count() const;
    Vector3 get_particle_position(int i) const;
    Vector3 get_particle_velocity(int i) const;
    double get_particle_density(int i) const;
    double get_particle_pressure(int i) const;
    int get_particle_neighbor_count(int i) const;
    int get_selected_particle() const;
    PackedVector3Array get_positions() const;
    Dictionary get_stats() const;
    double get_smoothing_radius() const;
    double get_target_density() const;
    double get_density_ewma() const;

protected:
    static void _bind_methods();

private:
    bool valid_index(int i) const;
    void build_solver();
    void build_visuals();
    void draw_walls();
    void update_particle_buffer();
    void update_interaction_marker();
    Color color_for(int i) const;
    bool add_probe_spec(const sph::ProbeSpec& spec);
    sph::ProbeSpec* find_param_probe(const std::string& name);

    String config_file_ = "../configs/default.cfg";
    ColorMode color_mode_ = COLOR_SPEED;
    double particle_visual_scale_ = 0.7;
    bool enable_interpolation_ = true;
    bool show_walls_ = true;
    bool debug_ = false;

    // Session recording for exact headless replay (bug reports): every
    // interaction command, pause/step/reset, keyed by the physics tick it was
    // issued before. Empty path = off. The resolved parameters go to <path>.cfg.
    String interaction_log_;
    std::unique_ptr<std::ofstream> log_;
    int64_t tick_ = 0;  // _physics_process calls since the session started (paused ones too)
    bool log_rotated_ = false;  // the previous session's log was kept as <name>.prev<ext> (once per node)
    void open_log();
    void log_line(const std::string& line);

    sph::SimParams params_;                    // config file + runtime probes (used by reset)
    std::vector<sph::ProbeSpec> runtime_probes_;  // added from scripts; survive config reloads
    String prepare_report_;                       // machine benchmark, time calibration, plan
    std::unique_ptr<sph::Solver> solver_;
    std::unique_ptr<sph::RealtimeDriver> driver_;
    sph::SimStats stats_;
    int last_substeps_ = 0;
    int last_selected_ = -1;

    MultiMeshInstance3D* particles_node_ = nullptr;
    Ref<MultiMesh> multimesh_;
    MultiMeshInstance3D* bodies_node_ = nullptr;  // solid bodies (base-level boundary particles)
    Ref<MultiMesh> body_multimesh_;
    PackedFloat32Array body_buffer_;
    std::vector<int> body_particles_;
    void build_body_visuals();
    void update_body_buffer();
    MeshInstance3D* walls_node_ = nullptr;
    MeshInstance3D* marker_node_ = nullptr;
    PackedFloat32Array buffer_;
};

}  // namespace godot

VARIANT_ENUM_CAST(FluidSim::InteractionType);
VARIANT_ENUM_CAST(FluidSim::ColorMode);

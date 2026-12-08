class_name FluidProbe
extends Node3D
## A sensor probe you place in the scene. It registers itself with the C++
## FluidSim, follows this node's position, and exposes the live reading.
## Best placed as a CHILD of the FluidSim node, so box_size (in sim metres) and
## the marker follow the FluidSim's render scale. Positions are converted to sim
## metres with fluid.to_local(), so it works anywhere in the scene.
##
## Point probe: SPH-interpolated density / pressure / velocity at this position.
## Box probe: averages over the fluid particles inside a box_size box centred here.
## reference: what the reading SHOULD be (theory/experiment). The probe then
## reports its error against it. HYDROSTATIC = rho0 * g * depth below the
## initial still-water surface.

enum Kind { POINT, BOX }
enum Reference { NONE, HYDROSTATIC, PRESSURE, DENSITY, SPEED }

@export var fluid: FluidSim
@export var probe_name: String = ""
@export var kind: Kind = Kind.POINT
@export var box_size: Vector3 = Vector3(0.5, 0.5, 0.5)
@export var sample_rate_hz: float = 30.0
## Samples before this sim time are not included in the statistics (let the water settle).
@export var stats_start_time: float = 0.0
@export var reference: Reference = Reference.NONE
@export var reference_value: float = 0.0
@export var show_marker: bool = true

var _registered := false
var _last_position := Vector3.INF


func _ready():
	if probe_name.is_empty():
		probe_name = name
	if fluid == null:
		fluid = get_node_or_null("%FluidSim") as FluidSim
	if fluid == null:
		push_error("FluidProbe '%s': no FluidSim assigned" % probe_name)
		return
	_registered = fluid.add_probe(_spec_text())
	_last_position = global_position
	if show_marker:
		_build_marker()


func _spec_text() -> String:
	var p := fluid.to_local(global_position)  # sim metres
	var s: String
	if kind == Kind.POINT:
		s = "%s point %f %f %f" % [probe_name, p.x, p.y, p.z]
	else:
		var a := p - box_size * 0.5
		var b := p + box_size * 0.5
		s = "%s box %f %f %f %f %f %f" % [probe_name, a.x, a.y, a.z, b.x, b.y, b.z]
	s += " rate=%f" % sample_rate_hz
	if stats_start_time > 0.0:
		s += " start=%f" % stats_start_time
	match reference:
		Reference.HYDROSTATIC: s += " ref=hydrostatic"
		Reference.PRESSURE: s += " ref_pressure=%f" % reference_value
		Reference.DENSITY: s += " ref_density=%f" % reference_value
		Reference.SPEED: s += " ref_speed=%f" % reference_value
	return s


func _process(_delta):
	if _registered and global_position != _last_position:
		_last_position = global_position
		fluid.set_probe_position(probe_name, fluid.to_local(global_position))


func _exit_tree():
	if _registered and is_instance_valid(fluid):
		fluid.remove_probe(probe_name)
		_registered = false


## Latest reading plus running statistics (see FluidSim.get_probe). Empty until the sim runs.
func reading() -> Dictionary:
	return fluid.get_probe(probe_name) if _registered else {}


func _build_marker():
	var mi := MeshInstance3D.new()
	var mat := StandardMaterial3D.new()
	mat.shading_mode = BaseMaterial3D.SHADING_MODE_UNSHADED
	mat.transparency = BaseMaterial3D.TRANSPARENCY_ALPHA
	mat.no_depth_test = kind == Kind.POINT  # keep point probes visible inside the water
	if kind == Kind.POINT:
		var m := SphereMesh.new()
		m.radius = 0.06
		m.height = 0.12
		mat.albedo_color = Color(1.0, 0.55, 0.0, 0.9)
		mi.mesh = m
	else:
		var m := BoxMesh.new()
		m.size = box_size
		mat.albedo_color = Color(1.0, 0.55, 0.0, 0.12)
		mi.mesh = m
	mi.material_override = mat
	add_child(mi)
